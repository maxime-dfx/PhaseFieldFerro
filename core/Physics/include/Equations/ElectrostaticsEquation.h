#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Microstructure/Polycrystal.h"
#include "Mesh/include/FEM.h"
#include "Mesh/include/IDofMap.h"
#include "IO/include/Datafile.h"
#include "IO/include/ConfigTypes.h"
#include "Utils/include/Profiling.h"
#include <array>
#include <vector>

class ElectrostaticsEquation : public IElementEquation {
public:
    // --- TAGS POUR TRACY ---
    static constexpr const char* ModuleName       = "Electrostatics";
    static constexpr uint32_t    Color            = PROFILE_COLOR_ELECTROSTATICS;
    static constexpr const char* ZoneAssemblySlow = "Electrostatics::Assembly_Triplets";
    static constexpr const char* ZoneAssemblyFast = "Electrostatics::Assembly_CSR";
    static constexpr const char* ZoneSolveCompute = "Electrostatics::Solve_Compute";
    static constexpr const char* ZoneSolveApply   = "Electrostatics::Solve_Apply";
    static constexpr const char* ZonePostProcess  = "Electrostatics::PostProcessing";

private:
    mutable const Eigen::VectorXd* m_cached_Px_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_Py_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_v_prev  = nullptr;
    mutable bool m_has_cached_fields = false;

    mutable Eigen::VectorXd m_v_last;
    mutable bool m_v_last_initialized = false;
    mutable bool m_force_update = false;
    mutable bool m_updated_this_iter = false;

public:
    bool needs_matrix_update(const PhysicsState& state) const override {
        bool is_impermeable = (state.config && state.config->fracture.mode == CrackBCType::IMPERMEABLE);
        if (!is_impermeable) {
            // Mode PERMEABLE : eps0 est strictement constante.
            // La matrice K_elec ne depend d'aucune variable de champ.
            // Une seule factorisation initiale suffit pour toute la simulation !
            m_updated_this_iter = false;
            return false;
        }

        // Mode IMPERMEABLE : eps_eff depend du champ d'endommagement v
        const Eigen::VectorXd* v = state.get_field("v_prev");
        if (!v) {
            m_updated_this_iter = false;
            return false;
        }

        if (m_force_update || !m_v_last_initialized || m_v_last.size() != v->size()) {
            m_force_update = false;
            m_updated_this_iter = true;
            m_v_last = *v;
            m_v_last_initialized = true;
            return true;
        }

        const double refactor_tol = state.config ? state.config->simulation.lazy_refactor_tol : 0.05;
        double max_diff = (*v - m_v_last).cwiseAbs().maxCoeff();
        if (max_diff > refactor_tol) {
            m_updated_this_iter = true;
            m_v_last = *v;
            return true;
        }
        m_updated_this_iter = false;
        return false;
    }

    bool is_matrix_stale(const PhysicsState& state) const override {
        if (m_updated_this_iter) return false;
        bool is_impermeable = (state.config && state.config->fracture.mode == CrackBCType::IMPERMEABLE);
        if (!is_impermeable) return false;
        const Eigen::VectorXd* v = state.get_field("v_prev");
        if (!v || !m_v_last_initialized || m_v_last.size() != v->size()) return false;
        const double tol = state.config ? std::max(1e-3, state.config->simulation.tol_vfield) : 1e-3;
        return (*v - m_v_last).cwiseAbs().maxCoeff() > tol;
    }

    void force_next_matrix_update() const override {
        m_force_update = true;
    }

    void reset_matrix_cache() const override {
        m_v_last_initialized = false;
        m_force_update = false;
        m_updated_this_iter = false;
    }

public:
    void prepare_step(const PhysicsState& state) const {
        // Gauss-Seidel (Algorithm 1, Abdollahi & Arias 2011): Electrostatics uses freshly
        // updated P_m (fallback to P_prev for isolated unit tests) and v_{m-1}.
        m_cached_Px_prev = state.get_field("Px") ? state.get_field("Px") : state.get_field("Px_prev");
        m_cached_Py_prev = state.get_field("Py") ? state.get_field("Py") : state.get_field("Py_prev");
        m_cached_v_prev  = state.get_field("v_prev");
        m_has_cached_fields = true;
    }

    void clear_step() const {
        m_has_cached_fields = false;
        m_cached_Px_prev = nullptr;
        m_cached_Py_prev = nullptr;
        m_cached_v_prev  = nullptr;
    }
    
    void compute_element_matrices(const ElementContext& ctx, const PhysicsState& state, 
                                  Eigen::Ref<Eigen::MatrixXd> K_local, Eigen::Ref<Eigen::VectorXd> F_local,
                                  std::vector<int>& global_dofs) const override 
    {
        const MaterialModel& material = state.polycrystal
            ? state.polycrystal->get_material(ctx.elem_idx, ctx.material_id, *state.materials_manager)
            : state.materials_manager->get_material(ctx.material_id);

        bool is_impermeable = (state.config->fracture.mode == CrackBCType::IMPERMEABLE);
        const double eta_k = material.get_eta_k();

        const Eigen::VectorXd* Px = m_has_cached_fields ? m_cached_Px_prev : (state.get_field("Px") ? state.get_field("Px") : state.get_field("Px_prev"));
        const Eigen::VectorXd* Py = m_has_cached_fields ? m_cached_Py_prev : (state.get_field("Py") ? state.get_field("Py") : state.get_field("Py_prev"));
        const Eigen::VectorXd* v  = m_has_cached_fields ? m_cached_v_prev  : state.get_field("v_prev");
        
        int n_nodes = ctx.elem.get_num_nodes();
        global_dofs.resize(n_nodes);
        std::array<int, 8> geom_indices;
        std::array<int, 8> p_dofs;
        
        for (int i=0; i<n_nodes; ++i) { 
            int idx = ctx.mesh.get_node_index(ctx.elem_idx, i);
            geom_indices[i] = idx;
            p_dofs[i] = state.p_dof_map ? state.p_dof_map->dof_for(ctx.elem_idx, i) : idx;
            global_dofs[i] = idx; 
        }
        
        Eigen::Matrix<double, 1, 8> N_buffer;
        Eigen::Matrix<double, 2, 8> grad_N_buffer;
        
        ElementIntegrator::integrate(ctx.elem, ctx.coords, N_buffer, grad_N_buffer, [&](int num_n, double dV, const GaussPoint2D& gp) {
            (void)gp;
            Eigen::Vector2d P_gp = Eigen::Vector2d::Zero();
            double v_gp = 0.0;
            
            for (int i = 0; i < num_n; ++i) {
                int g_idx = geom_indices[i];
                int p_idx = p_dofs[i];
                double Ni = N_buffer(i);
                P_gp(0) += Ni * (Px ? (*Px)[p_idx] : 0.0);
                P_gp(1) += Ni * (Py ? (*Py)[p_idx] : 0.0);
                v_gp    += Ni * (v ? (*v)[g_idx] : 0.0);
            }
            
            const double eps_eff = material.compute_effective_permittivity(v_gp, eta_k, is_impermeable);
            const Eigen::Vector2d P_eff = material.compute_effective_polarization(P_gp, v_gp, eta_k, is_impermeable);
            
            auto grad_N = grad_N_buffer.leftCols(num_n);
            K_local.topLeftCorner(num_n, num_n).noalias() += (eps_eff * dV) * (grad_N.transpose() * grad_N);
            F_local.head(num_n).noalias() += dV * (grad_N.transpose() * P_eff);
        });
    }

    // Fast path for RHS-only assembly (skips grad_N^T * grad_N completely)
    void compute_element_rhs(const ElementContext& ctx, const PhysicsState& state,
                             Eigen::Ref<Eigen::VectorXd> F_local,
                             std::vector<int>& global_dofs) const override
    {
        const MaterialModel& material = state.polycrystal
            ? state.polycrystal->get_material(ctx.elem_idx, ctx.material_id, *state.materials_manager)
            : state.materials_manager->get_material(ctx.material_id);

        bool is_impermeable = (state.config->fracture.mode == CrackBCType::IMPERMEABLE);
        const double eta_k = material.get_eta_k();

        const Eigen::VectorXd* Px = m_has_cached_fields ? m_cached_Px_prev : (state.get_field("Px") ? state.get_field("Px") : state.get_field("Px_prev"));
        const Eigen::VectorXd* Py = m_has_cached_fields ? m_cached_Py_prev : (state.get_field("Py") ? state.get_field("Py") : state.get_field("Py_prev"));
        const Eigen::VectorXd* v  = m_has_cached_fields ? m_cached_v_prev  : state.get_field("v_prev");

        int n_nodes = ctx.elem.get_num_nodes();
        global_dofs.resize(n_nodes);
        std::array<int, 8> geom_indices;
        std::array<int, 8> p_dofs;

        for (int i = 0; i < n_nodes; ++i) {
            int idx = ctx.mesh.get_node_index(ctx.elem_idx, i);
            geom_indices[i] = idx;
            p_dofs[i] = state.p_dof_map ? state.p_dof_map->dof_for(ctx.elem_idx, i) : idx;
            global_dofs[i] = idx;
        }

        Eigen::Matrix<double, 1, 8> N_buffer;
        Eigen::Matrix<double, 2, 8> grad_N_buffer;

        ElementIntegrator::integrate(ctx.elem, ctx.coords, N_buffer, grad_N_buffer, [&](int num_n, double dV, const GaussPoint2D& gp) {
            (void)gp;
            Eigen::Vector2d P_gp = Eigen::Vector2d::Zero();
            double v_gp = 0.0;
            for (int i = 0; i < num_n; ++i) {
                const double Ni = N_buffer(i);
                P_gp(0) += Ni * (Px ? (*Px)[p_dofs[i]] : 0.0);
                P_gp(1) += Ni * (Py ? (*Py)[p_dofs[i]] : 0.0);
                v_gp    += Ni * (v  ? (*v)[geom_indices[i]] : 0.0);
            }

            const Eigen::Vector2d P_eff = material.compute_effective_polarization(P_gp, v_gp, eta_k, is_impermeable) * dV;
            for (int i = 0; i < num_n; ++i) {
                F_local(i) += grad_N_buffer(0, i) * P_eff(0) + grad_N_buffer(1, i) * P_eff(1);
            }
        });
    }
};
