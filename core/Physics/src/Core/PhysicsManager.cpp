#include "Physics/include/Core/PhysicsManager.h"
#include "Physics/include/Core/PhysicsConcepts.h"
#include "Physics/include/Solvers/AndersonAccelerator.h"
#include "Utils/include/Profiling.h"

#include "Physics/include/Modules/Mechanics.h"
#include "Physics/include/Modules/Electrostatics.h"
#include "Physics/include/Modules/Fracture.h"
#include "Physics/include/Modules/Polarization.h"

PhysicsManager::PhysicsManager(const Datafile& config_in, const Mesh& mesh_in, BoundaryManager& boundary_manager_in,
                               const MaterialManager& materials_manager_in, const Polycrystal& polycrystal_in)
    : config(config_in),
      mesh(mesh_in),
      materials_manager(materials_manager_in),
      polycrystal(polycrystal_in),
      boundary_manager(boundary_manager_in),
      m_metrics_calculator(config_in, mesh_in, materials_manager_in)
{
    m_current_state.materials_manager = &materials_manager;
    m_current_state.polycrystal = &polycrystal;
    m_current_state.config = &config;
    m_energy_post.register_fields(m_current_state);
    
    // --- Utilise la deduction de types (C++17) ---
    auto register_module = [&](const std::string& name, const auto& mod_config, auto eq, auto mapper) {
        SolverConfig cfg;
        cfg.solver_type = mod_config.solver_type;
        cfg.preconditioner_type = mod_config.preconditioner_type;
        cfg.tolerance = mod_config.solver_tol;
        cfg.max_iterations = mod_config.solver_max_iter;

        // Deduction automatique des types pour forcer l'instanciation du template
        using EqType = decltype(eq);
        using MapType = decltype(mapper);

        auto mod = std::make_unique<GenericPhysicsModule<EqType, MapType>>(
            name, cfg, mesh_in, std::move(eq), std::move(mapper)
        );

        mod->get_mapper().register_fields(m_current_state);
        
        auto* raw_ptr = mod.get();
        m_active_modules.push_back(std::move(mod));
        return raw_ptr;
    };

    // --- INSTANCIATIONS DIRECTES SUR LA PILE ---
    if (config.physics_toggle.polarization) {
        register_module("Polarization", config.polarization,
                        PolarizationEquation(), // Instancie par valeur !
                        PolarizationDofMapper(mesh_in, boundary_manager, polycrystal, config_in, materials_manager_in));
    }
    
    if (config.physics_toggle.mechanics) {
        auto* mod = register_module("Mechanics", config.mechanics,
                                    MechanicsEquation(),
                                    MechanicsDofMapper(mesh_in, boundary_manager));
        mod->add_post_processor(std::make_unique<StressPostProcessor>(), m_current_state);
    }
    
    if (config.physics_toggle.electrostatics) {
        auto* mod = register_module("Electrostatics", config.electrostatics,
                                    ElectrostaticsEquation(),
                                    ElectrostaticsDofMapper(mesh_in, boundary_manager));
        mod->add_post_processor(std::make_unique<ElectrostaticsPostProcessor>(), m_current_state);
    }
    
    if (config.physics_toggle.fracture) {
        register_module("Fracture", config.fracture,
                        FractureEquation(),
                        FractureDofMapper(mesh_in, boundary_manager, config));
    }
}

void PhysicsManager::update_state_pointers(double time, double dt, double dt_load) {
    m_current_state.time = time;
    m_current_state.dt = dt;
    m_current_state.dt_load = dt_load;
}

int PhysicsManager::compute_one_step_physics(double time, double dt) {
    PROFILE_ZONE_NC("compute_one_step_physics", PROFILE_COLOR_SEQUENTIAL);
    
    boundary_manager.update_time(time);
    update_state_pointers(time, config.simulation.dt_relax, dt);
    
    for (auto& module : m_active_modules) module->save_previous_iteration();
    
    int m = 0;
    bool any_solve_failed = false;
    bool all_converged = false;

    const bool use_aa = config.simulation.use_anderson && config.simulation.anderson_depth > 0;
    AndersonAccelerator aa(AndersonConfig{
        config.simulation.anderson_depth,
        config.simulation.anderson_beta,
        config.simulation.anderson_reg,
        config.simulation.anderson_max_jump,
        5.0
    });
    auto is_primary_aa = [&](const IPhysicsModule& mod) {
        const std::string& nm = mod.get_name();
        if (nm == "Polarization") return !config.physics_toggle.freeze_polarization;
        return (nm == "Fracture");
    };
    auto is_slaved_aa = [&](const IPhysicsModule& mod) {
        const std::string& nm = mod.get_name();
        return (nm == "Mechanics" || nm == "Electrostatics");
    };

    Eigen::Index aa_dim = 0;
    Eigen::Index aa_slaved_dim = 0;
    if (use_aa) {
        for (const auto& module : m_active_modules) {
            if (is_primary_aa(*module)) aa_dim += module->state_vector_size();
            else if (is_slaved_aa(*module)) aa_slaved_dim += module->state_vector_size();
        }
    }
    Eigen::VectorXd x_in, g_out, sx_in, sg_out, s_next;
    if (use_aa && aa_dim > 0) {
        x_in.resize(aa_dim);
        g_out.resize(aa_dim);
        if (aa_slaved_dim > 0) {
            sx_in.resize(aa_slaved_dim);
            sg_out.resize(aa_slaved_dim);
        }
    }

    auto pack_active_state = [&](Eigen::VectorXd& dst_p, Eigen::VectorXd& dst_s) {
        Eigen::Index off_p = 0, off_s = 0;
        for (const auto& module : m_active_modules) {
            const Eigen::Index sz = module->state_vector_size();
            if (sz <= 0) continue;
            if (is_primary_aa(*module)) {
                module->pack_state_vector(dst_p, off_p);
                off_p += sz;
            } else if (is_slaved_aa(*module) && dst_s.size() > 0) {
                module->pack_state_vector(dst_s, off_s);
                off_s += sz;
            }
        }
    };
    auto unpack_active_state = [&](const Eigen::VectorXd& src_p, const Eigen::VectorXd& src_s) {
        Eigen::Index off_p = 0, off_s = 0;
        for (auto& module : m_active_modules) {
            const Eigen::Index sz = module->state_vector_size();
            if (sz <= 0) continue;
            if (is_primary_aa(*module)) {
                module->unpack_state_vector(src_p, off_p);
                off_p += sz;
            } else if (is_slaved_aa(*module) && src_s.size() > 0) {
                module->unpack_state_vector(src_s, off_s);
                off_s += sz;
            }
        }
    };

    do {
        PROFILE_ZONE_NC("Picard_Iteration", PROFILE_COLOR_SEQUENTIAL);
        m++;
        any_solve_failed = false;
        all_converged = true;
        bool direct_matrix_updated = false;

        if (use_aa && aa_dim > 0) {
            pack_active_state(x_in, sx_in);
        }

        Logger::debug("---- [PhysicsManager] Picard m=", m,
                       " (t=", time, ", dt_relax=", config.simulation.dt_relax,
                       ") : debut resolution des ", m_active_modules.size(), " modules ----");

        for (auto& module : m_active_modules) {
            if (config.physics_toggle.freeze_polarization && module->get_name() == "Polarization") {
                continue;
            }
            module->compute_step(m_current_state);
            bool failed = module->last_solve_failed();
            if (failed) any_solve_failed = true;
            if ((module->get_name() == "Mechanics" || module->get_name() == "Electrostatics") &&
                module->was_matrix_updated_last_step()) {
                direct_matrix_updated = true;
            }
            Logger::debug("  [PhysicsManager] m=", m, " module=", module->get_name(),
                           " solve_failed=", (failed ? "OUI" : "non"));
        }

        for (const auto& kv : m_current_state.fields) {
            if (!kv.second) continue;
            const Eigen::VectorXd& f = *kv.second;
            if (f.size() == 0) continue;
            Logger::debug("  [PhysicsManager] m=", m, " champ=", kv.first,
                           " min=", f.minCoeff(), " max=", f.maxCoeff(),
                           " norm=", f.norm());
        }

        for (auto& module : m_active_modules) {
            double err = module->calculate_error();
            bool this_module_converged = true;

            if (module->get_name() == "Polarization") {
                if (!config.physics_toggle.freeze_polarization) {
                    this_module_converged = (err <= config.simulation.tol_ferro);
                    if (!this_module_converged) all_converged = false;
                }
            } else if (module->get_name() == "Fracture") {
                this_module_converged = (err <= config.simulation.tol_vfield);
                if (!this_module_converged) all_converged = false;
            }
            Logger::debug("  [PhysicsManager] m=", m, " module=", module->get_name(),
                           " error=", err,
                           " converged=", (this_module_converged ? "oui" : "NON"));
        }

        const bool will_continue = (!all_converged || m < config.simulation.min_iter) && (m < config.simulation.max_iter);
        if (use_aa && aa_dim > 0 && will_continue && !any_solve_failed) {
            if (direct_matrix_updated) {
                aa.reset();
            } else {
                pack_active_state(g_out, sg_out);
                Eigen::VectorXd x_next = aa.compute_next_with_slaved(x_in, g_out, sx_in, sg_out, s_next);
                unpack_active_state(x_next, s_next);
            }
        }

        for (auto& module : m_active_modules) {
            module->save_previous_iteration();
        }

        // Exact convergence guard: if Picard appears converged but any module
        // deferred a matrix refactorization (lazy Modified Picard), force one
        // exact refactorization pass before accepting convergence.
        if (all_converged && m >= config.simulation.min_iter) {
            bool any_stale = false;
            for (auto& module : m_active_modules) {
                if (module->is_matrix_stale(m_current_state)) {
                    module->force_next_matrix_update();
                    any_stale = true;
                }
            }
            if (any_stale) {
                all_converged = false;
                if (use_aa) aa.reset();
            }
        }

        Logger::debug("---- [PhysicsManager] Picard m=", m,
                       " : all_converged=", (all_converged ? "oui" : "non"),
                       " (min_iter=", config.simulation.min_iter,
                       ", max_iter=", config.simulation.max_iter, ") ----");

    } while ((!all_converged || m < config.simulation.min_iter) && m < config.simulation.max_iter);
    
    // Post-traitement unique en fin de pas de temps (apres convergence Picard)
    for (auto& module : m_active_modules) {
        module->compute_post_processing(m_current_state);
    }
    
    m_last_step_had_solve_failure = any_solve_failed;
    Logger::debug("==== [PhysicsManager] fin compute_one_step_physics : m final=", m,
                   " any_solve_failed=", (any_solve_failed ? "oui" : "non"),
                   " all_converged=", (all_converged ? "oui" : "non"), " ====");

    if (m >= config.simulation.max_iter) return -1;
    if (any_solve_failed) return -2;
    
    return m;
}

void PhysicsManager::update_physics_history() {
    for (auto& module : m_active_modules) module->update_history();
}

void PhysicsManager::save_previous_state() {
    for (auto& module : m_active_modules) {
        module->save_previous_state();
    }
}

void PhysicsManager::restore_previous_state() {
    for (auto& module : m_active_modules) {
        module->restore_previous_state();
    }
    m_last_step_had_solve_failure = false;
}
