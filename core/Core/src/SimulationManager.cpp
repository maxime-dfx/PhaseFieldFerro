#include "../include/SimulationManager.h"
#include "Materials/Core/MaterialConcepts.h"
#include "Utils/include/Logger.h"
#include "Utils/include/ProgressBar.h"
#include "Utils/include/Profiling.h"
#include <algorithm> 
#include <stdexcept> 

// =========================================================================
// Constructeur : Orchestration et injection des dépendances
// =========================================================================
SimulationManager::SimulationManager(const Datafile& config_in, const Mesh& mesh_in, ResultsExporter& exporter_in,
                                      const MaterialManager& materials_manager_in, const std::string& run_output_dir_in) :
    config(config_in),
    mesh(mesh_in),
    exporter(exporter_in),
    boundary_manager(mesh_in, config_in.boundary_rules),
    materials_manager(materials_manager_in),
    chrono(),
    run_output_dir(run_output_dir_in),
    m_polycrystal(config_in.crystal, mesh_in),
    physics_manager(config_in, mesh_in, boundary_manager, materials_manager_in, m_polycrystal),
    time_manager(config_in),
    io_manager(exporter_in, run_output_dir, config_in)
{
    boundary_manager.initialize_all_boundaries();
    m_polycrystal.attach_materials(materials_manager, mesh, config.crystal);
}

void SimulationManager::initialize_mesh() {
    PROFILE_ZONE_NC("initialize_mesh", PROFILE_COLOR_SEQUENTIAL);
    if (config.chrono.mesh) { 
        chrono.start(); 
        Logger::info("Starting mesh generation..."); 
    }
    
    exporter.exportToMesh(run_output_dir + "/" + config.simulation.mesh_create_file + ".mesh");
    
    if (config.chrono.mesh) { 
        chrono.stop(); 
        Logger::time("Mesh generation completed in ", chrono.elapsed_ms()); 
    }
}

void SimulationManager::initialize_physics() {
    PROFILE_ZONE_NC("initialize_physics", PROFILE_COLOR_SEQUENTIAL);
    Logger::info("Starting multi-physics initialization...");

    if (m_polycrystal.num_grains() > 1) {
        Eigen::VectorXd grain_ids(mesh.get_num_elements());
        for (int e = 0; e < mesh.get_num_elements(); ++e) {
            grain_ids(e) = static_cast<double>(m_polycrystal.grain_id_for_element(e));
        }
        exporter.exportCellScalarVTK(run_output_dir + "/grains.vtk", "grain_id", grain_ids);
        Logger::info("Microstructure polycristalline exportée : ", run_output_dir, "/grains.vtk");
    }

    physics_manager.save_previous_state();
    io_manager.extract_and_save_results(0.0, 0, physics_manager, m_polycrystal);
    Logger::info("Initialization phase complete.");
}

// =========================================================================
// BOUCLE TEMPORELLE
// Supporte :
// 1. Mode Fixe (par defaut, compatible papier Abdollahi & Arias 2011) :
//    Delta t = cte, sans rollback ni cutback.
// 2. Mode Adaptatif avec Rollback (adaptive_dt = true) :
//    - Sauvegarde d'etat avant chaque pas.
//    - Rejet du pas et division de dt (cutback) en cas de non-convergence Picard
//      ou d'echec de resolution lineaire.
//    - Restauration fidele de l'etat (rollback) et nouvelle tentative.
//    - Croissance controlee de dt lors des convergences rapides.
// =========================================================================
void SimulationManager::run() {
    PROFILE_ZONE_NC("SimulationManager::run", PROFILE_COLOR_SEQUENTIAL);
    if (config.chrono.run) chrono.start();
    Logger::info("Starting simulation... (sortie : ", run_output_dir, ")");
    
    ProgressBar progressBar(100, "[SIMULATION]");
    
    while (!time_manager.is_finished()) {
        PROFILE_FRAME_MARK_N("TimeStep");
        PROFILE_ZONE_NC("SimulationManager::run::step", PROFILE_COLOR_SEQUENTIAL);
        
        int iters = -1;
        double dt_used = time_manager.get_dt();

        if (time_manager.is_adaptive()) {
            physics_manager.save_previous_state();
            
            bool step_converged = false;
            int cutbacks = 0;
            double dt_attempt = time_manager.get_target_dt();

            while (!step_converged) {
                double next_time = time_manager.get_time() + dt_attempt;
                Logger::debug("==== [SimulationManager] tentative etape n=", time_manager.get_step(),
                               " t=", time_manager.get_time(),
                               " -> next_time=", next_time,
                               " dt_attempt=", dt_attempt, " ====");

                iters = physics_manager.compute_one_step_physics(next_time, dt_attempt);

                if (iters >= 0) {
                    step_converged = true;
                    dt_used = dt_attempt;
                    time_manager.notify_step_success(iters);
                } else {
                    cutbacks++;
                    Logger::warning("Non-convergence Picard a t=", next_time,
                                    " (code ", iters, "). Rollback et reduction de dt (cutback ",
                                    cutbacks, "/", time_manager.get_max_cutbacks(), ").");
                    
                    physics_manager.restore_previous_state();

                    if (cutbacks >= time_manager.get_max_cutbacks() || !time_manager.can_reduce_dt(dt_attempt)) {
                        Logger::error("Echec critique de convergence a t=", time_manager.get_time(),
                                      " apres ", cutbacks, " reductions. Pas de temps minimal atteint (dt=",
                                      dt_attempt, ", dt_min=", time_manager.get_dt_min(), ").");
                        throw std::runtime_error("Echec de convergence dans le schema temporel adaptatif.");
                    }

                    dt_attempt = time_manager.compute_reduced_dt(dt_attempt);
                }
            }
        } else {
            double next_time = time_manager.get_time() + time_manager.get_dt();
            Logger::debug("==== [SimulationManager] debut etape n=", time_manager.get_step(),
                           " t=", time_manager.get_time(),
                           " -> next_time=", next_time,
                           " dt_load=", time_manager.get_dt(), " ====");
            iters = physics_manager.compute_one_step_physics(next_time, time_manager.get_dt());
            Logger::debug("==== [SimulationManager] fin etape n=", time_manager.get_step(),
                           " : compute_one_step_physics a retourne ", iters,
                           " (>=0 : converge en 'iters' iterations Picard ; -1 : max_iter atteint sans convergence ; -2 : echec de resolution lineaire) ====");

            if (iters < 0) {
                Logger::warning("Non-convergence a t=", next_time,
                                 " : etat non stabilise conserve, la charge avance quand meme.");
            }
            dt_used = time_manager.get_dt();
        }

        physics_manager.update_physics_history();
        time_manager.advance_step(dt_used);

        PROFILE_ZONE_NC("SimulationManager::run::save_results_call", PROFILE_COLOR_SEQUENTIAL);
        io_manager.extract_and_save_results(
            time_manager.get_time(), 
            time_manager.get_step(), 
            physics_manager,
            m_polycrystal
        );

        // Mise à jour de l'interface
        int progress = static_cast<int>((time_manager.get_time() / config.simulation.total_time) * 100.0);
        Logger::debug("[SimulationManager] progress = time(", time_manager.get_time(),
                       ") / total_time(", config.simulation.total_time,
                       ") * 100 = ", progress, "%");
        progressBar.update(std::min(progress, 100), 0.0); 
    }
    
    progressBar.finish();
    io_manager.finalize();
    
    if (config.chrono.run) { 
        chrono.stop(); 
        Logger::time("SimulationManager completed in ", chrono.elapsed_ms()); 
    }
}
