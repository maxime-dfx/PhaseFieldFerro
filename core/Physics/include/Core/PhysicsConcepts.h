#pragma once
//
// PhysicsConcepts.h
// ------------------
// Point d'entree UNIQUE pour toutes les interfaces (concepts) du module
// Physics : ISolver, IElementEquation, IPhysicsDofMapper, IPostProcessor,
// IPhysicsModule, ainsi que la structure transverse PhysicsState, et le
// template GenericPhysicsModule qui les assemble.
//
// Un nouveau module physique n'a besoin d'inclure QUE ce header (voir
// Modules/Mechanics.h, Modules/Electrostatics.h, Modules/Fracture.h,
// Modules/Polarization.h pour des exemples).
//
// NOTE DE LAYERING : ElementContext et FlattenedBC vivent dans
// Assembly/SystemAssembler.h (couche plus bas niveau, n'a besoin que de
// Mesh.h). ISolver vit dans Solvers/ISolver.h. GenericPhysicsModule
// orchestre Equation + Mapper + SolverFactory.

#include <Eigen/Core>
#include <Eigen/Sparse>
#include <vector>
#include <string>
#include <unordered_map>
#include <memory>
#include <cstring>

#include "Mesh/include/Mesh.h"
#include "Mesh/include/IDofMap.h"
#include "Physics/include/Assembly/SystemAssembler.h"
#include "Physics/include/Solvers/ISolver.h"
#include "Utils/include/Logger.h"
#include "Utils/include/Profiling.h"

class MaterialManager;
class Polycrystal;
class Datafile;

// =====================================================================
//  PhysicsState : le "blackboard" partage par tous les modules physiques.
// =====================================================================

// Mettre à jour le blackboard :
struct PhysicsState {
    double time = 0.0;
    double dt = 0.0;
    double dt_load = 0.0;
    std::unordered_map<std::string, const Eigen::VectorXd*> fields;

    const MaterialManager* materials_manager = nullptr;
    const Polycrystal* polycrystal = nullptr;
    const IDofMap* p_dof_map = nullptr;
    const Datafile* config = nullptr;

    const Eigen::VectorXd* get_field(const std::string& name) const {
        auto it = fields.find(name);
        return (it != fields.end()) ? it->second : nullptr;
    }
};

// =====================================================================
//  IElementEquation (ElementContext vient de Assembly/SystemAssembler.h)
// =====================================================================
class IElementEquation {
public:
    virtual ~IElementEquation() = default;
    virtual void compute_element_matrices(
        const ElementContext& ctx,
        const PhysicsState& state,
        Eigen::Ref<Eigen::MatrixXd> K_local,
        Eigen::Ref<Eigen::VectorXd> F_local,
        std::vector<int>& global_dofs) const = 0;

    // Fast path for RHS-only assembly (when K_global is frozen in Modified Picard).
    // Equations with expensive K_local (Mechanics, Electrostatics) override this to skip K_local.
    virtual void compute_element_rhs(
        const ElementContext& ctx,
        const PhysicsState& state,
        Eigen::Ref<Eigen::VectorXd> F_local,
        std::vector<int>& global_dofs) const {
        Eigen::MatrixXd K_dummy = Eigen::MatrixXd::Zero(16, 16);
        compute_element_matrices(ctx, state, K_dummy, F_local, global_dofs);
    }

    virtual bool needs_matrix_update(const PhysicsState& state) const {
        (void)state;
        return true;
    }

    virtual bool is_matrix_stale(const PhysicsState& state) const {
        (void)state;
        return false;
    }

    virtual void force_next_matrix_update() const {}

    virtual void reset_matrix_cache() const {}
};

// =====================================================================
//  IPhysicsDofMapper (FlattenedBC vient de Assembly/SystemAssembler.h)
// =====================================================================
class IPhysicsDofMapper {
public:
    virtual ~IPhysicsDofMapper() = default;
    virtual int get_system_size() const = 0;
    virtual Eigen::VectorXd build_guess_vector() const = 0;
    virtual void map_solution_to_states(const Eigen::VectorXd& solution) = 0;
    virtual std::vector<FlattenedBC> get_bcs() const = 0;
    virtual void register_fields(PhysicsState& state) = 0;
    virtual void apply_initial_conditions() = 0;
    virtual void save_previous_iteration() = 0;
    virtual void save_previous_state() = 0;
    virtual void restore_previous_state() = 0;
    virtual void update_history() = 0;
    virtual double calculate_error() const = 0;

    // Optional hooks for fixed-point accelerators (e.g. Anderson Acceleration)
    virtual Eigen::Index state_vector_size() const { return 0; }
    virtual void pack_state_vector(Eigen::VectorXd& out, Eigen::Index offset) const {
        (void)out; (void)offset;
    }
    virtual void unpack_state_vector(const Eigen::VectorXd& in, Eigen::Index offset) {
        (void)in; (void)offset;
    }
};

// =====================================================================
//  IPostProcessor
// =====================================================================
class IPostProcessor {
public:
    virtual ~IPostProcessor() = default;
    virtual void compute(const PhysicsState& state, const Mesh& mesh) = 0;
    // Optionnel : expose les champs internes du post-processeur dans le
    // blackboard (PhysicsState.fields) pour que l'export VTK (IOManager)
    // puisse les recuperer par nom, exactement comme les champs primaires
    // (Px, ux, phi...) le sont via IPhysicsDofMapper::register_fields.
    // Appele une seule fois, juste apres construction (cf. PhysicsManager).
    virtual void register_fields(PhysicsState& state) { (void)state; }
};

// =====================================================================
//  IPhysicsModule
// =====================================================================
class IPhysicsModule {
public:
    virtual ~IPhysicsModule() = default;
    virtual void compute_step(const PhysicsState& state) = 0;
    virtual void compute_post_processing(const PhysicsState& state) = 0;
    virtual double calculate_error() const = 0;
    virtual bool last_solve_failed() const = 0;
    virtual void save_previous_iteration() = 0;
    virtual void save_previous_state() = 0;
    virtual void restore_previous_state() = 0;
    virtual void update_history() = 0;
    virtual bool is_matrix_stale(const PhysicsState& state) const = 0;
    virtual void force_next_matrix_update() = 0;
    virtual bool was_matrix_updated_last_step() const = 0;

    // Fixed-point state packing/unpacking (with physical projection) for Anderson Acceleration
    virtual Eigen::Index state_vector_size() const = 0;
    virtual void pack_state_vector(Eigen::VectorXd& out, Eigen::Index offset) const = 0;
    virtual void unpack_state_vector(const Eigen::VectorXd& in, Eigen::Index offset) = 0;

    // Permet au PhysicsManager d'identifier le module.
    virtual std::string get_name() const = 0;
};


#include "Physics/include/Solvers/SolverFactory.h"

// =====================================================================
//  GenericPhysicsModule<EquationType, MapperType>
//  Orchestration generique Equation + DofMapper + Solver + PostProcessors,
//  transforme en template pour l'inlining et l'effacement de type.
// =====================================================================
template <typename EquationType, typename MapperType>
class GenericPhysicsModule : public IPhysicsModule {
private:
    std::string m_name;
    const Mesh& m_mesh;
    std::unique_ptr<ISolver> m_solver;

    // Stockage PAR VALEUR du type exact (evite les allocations dynamiques et l'indirection)
    EquationType m_equation;
    MapperType m_mapper;

    std::vector<std::unique_ptr<IPostProcessor>> m_post_processors;

    Eigen::SparseMatrix<double> m_K_global;
    Eigen::VectorXd m_F_global;
    std::vector<long> m_csr_mapping;
    std::vector<long> m_diag_csr_indices;
    bool m_is_matrix_allocated = false;
    bool m_last_solve_failed = false;
    bool m_last_step_updated_matrix = false;
    double m_cached_max_diag = 1.0;

public:
    GenericPhysicsModule(const std::string& name, const SolverConfig& solver_cfg, const Mesh& mesh,
                         EquationType eq, MapperType mapper)
        : m_name(name), m_mesh(mesh), m_equation(std::move(eq)), m_mapper(std::move(mapper))
    {
        // La Factory n'a plus besoin que de l'EquationType en tant que Tag
        m_solver = SolverFactory::create<EquationType>(solver_cfg);

        m_mapper.apply_initial_conditions();
    }

    void add_post_processor(std::unique_ptr<IPostProcessor> pp, PhysicsState& state) {
        pp->register_fields(state);
        m_post_processors.push_back(std::move(pp));
    }

    void compute_step(const PhysicsState& state) override {
        // Utilisation des variables statiques constexpr de l'equation !
        PROFILE_ZONE_NC(EquationType::ModuleName, EquationType::Color);

        int system_size = m_mapper.get_system_size();

        bool is_first = !m_is_matrix_allocated;
        if (is_first) {
            m_K_global.resize(system_size, system_size);
            m_F_global.resize(system_size);
        }

        std::vector<FlattenedBC> active_bcs = m_mapper.get_bcs();

        // 1. Preparation des champs (mise en cache des pointeurs, zero hash lookups)
        m_equation.prepare_step(state);

        bool eq_needs_update = m_equation.needs_matrix_update(state);
        bool needs_mat_update = is_first || eq_needs_update;
        m_last_step_updated_matrix = needs_mat_update;

        // Appel fortement optimise : SystemAssembler assemble K et F si needs_mat_update, sinon F uniquement
        SystemAssembler::assemble(
            m_mesh.get_num_elements(), system_size, is_first,
            m_K_global, m_F_global, m_csr_mapping,
            m_equation, active_bcs, state,
            m_mesh,
            needs_mat_update,
            &m_cached_max_diag,
            &m_diag_csr_indices
        );

        m_equation.clear_step();

        if (is_first) {
            m_solver->analyze_pattern(m_K_global);
            m_is_matrix_allocated = true;
        }

        if (needs_mat_update) {
            m_solver->factorize(m_K_global);
        }

        if (m_solver->has_failed()) {
            Logger::error("[", m_name, "] Echec de la factorisation : nnz=", m_K_global.nonZeros(),
                          ", rows=", m_K_global.rows(), ", cols=", m_K_global.cols());
            m_last_solve_failed = true;
            return;
        }

        Eigen::VectorXd guess = m_mapper.build_guess_vector();
        Eigen::VectorXd sol = m_solver->solve(m_F_global, guess);

        m_last_solve_failed = (m_solver->has_failed() || !sol.allFinite());

        if (!m_last_solve_failed) {
            Logger::debug("[", m_name, "] solve OK : ||sol||=", sol.norm(),
                           " min=", sol.minCoeff(), " max=", sol.maxCoeff(),
                           " ||F||=", m_F_global.norm());
            m_mapper.map_solution_to_states(sol);
        } else {
            Logger::error("[", m_name, "] Echec de la resolution : solver_failed=", m_solver->has_failed(),
                          ", iters=", m_solver->iterations(), ", err=", m_solver->error(),
                          ", allFinite=", sol.allFinite(), ", ||F||=", m_F_global.norm(),
                          ", ||sol||=", sol.norm());
        }
    }

    void compute_post_processing(const PhysicsState& state) override {
        PROFILE_ZONE_NC(EquationType::ZonePostProcess, EquationType::Color);
        for (auto& pp : m_post_processors) {
            pp->compute(state, m_mesh);
        }
    }

    bool last_solve_failed() const override { return m_last_solve_failed; }
    void save_previous_iteration() override { m_mapper.save_previous_iteration(); }
    void save_previous_state() override { m_mapper.save_previous_state(); }
    void restore_previous_state() override {
        m_mapper.restore_previous_state();
        m_equation.reset_matrix_cache();
    }
    void update_history() override { m_mapper.update_history(); }
    bool is_matrix_stale(const PhysicsState& state) const override { return m_equation.is_matrix_stale(state); }
    void force_next_matrix_update() override { m_equation.force_next_matrix_update(); }
    bool was_matrix_updated_last_step() const override { return m_last_step_updated_matrix; }
    Eigen::Index state_vector_size() const override { return m_mapper.state_vector_size(); }
    void pack_state_vector(Eigen::VectorXd& out, Eigen::Index offset) const override {
        m_mapper.pack_state_vector(out, offset);
    }
    void unpack_state_vector(const Eigen::VectorXd& in, Eigen::Index offset) override {
        m_mapper.unpack_state_vector(in, offset);
    }
    double calculate_error() const override { return m_mapper.calculate_error(); }
    std::string get_name() const override { return m_name; }

    MapperType& get_mapper() { return m_mapper; }
};
