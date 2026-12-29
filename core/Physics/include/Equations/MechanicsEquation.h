#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Microstructure/Polycrystal.h"
#include "Mesh/include/FEM.h"
#include "Mesh/include/IDofMap.h"
#include "IO/include/Datafile.h"
#include "Utils/include/Profiling.h"
#include <array>
#include <vector>

class MechanicsEquation : public IElementEquation {
public:
    // --- TAGS POUR TRACY ---
    static constexpr const char* ModuleName       = "Mechanics";
    static constexpr uint32_t    Color            = PROFILE_COLOR_MECHANICS;
    static constexpr const char* ZoneAssemblySlow = "Mechanics::Assembly_Triplets";
    static constexpr const char* ZoneAssemblyFast = "Mechanics::Assembly_CSR";
    static constexpr const char* ZoneSolveCompute = "Mechanics::Solve_Compute";
    static constexpr const char* ZoneSolveApply   = "Mechanics::Solve_Apply";
    static constexpr const char* ZonePostProcess  = "Mechanics::PostProcessing";

private:
    mutable const Eigen::VectorXd* m_cached_Px_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_Py_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_v_prev  = nullptr;
    mutable bool m_has_cached_fields = false;

    mutable Eigen::VectorXd m_v_last;
    mutable double m_last_factorized_time = -1.0;
    mutable bool m_force_update = false;
    mutable bool m_updated_this_iter = false;

public:
    bool needs_matrix_update(const PhysicsState& state) const override {
        // 1. Refactoriser la rigidite mecanique a chaque nouveau pas de temps ou si force
        bool is_new_step = (state.time != m_last_factorized_time);

        // 2. Refactoriser si un changement notable d'endommagement survient (> 2%)
        bool large_damage_jump = false;
        const Eigen::VectorXd* v = state.get_field("v_prev");
        if (v) {
            if (m_v_last.size() != v->size()) {
                m_v_last = *v;
                large_damage_jump = true;
            } else {
                const double refactor_tol = state.config ? state.config->simulation.lazy_refactor_tol : 0.05;
                double max_diff = (*v - m_v_last).cwiseAbs().maxCoeff();
                if (max_diff > refactor_tol) {
                    m_v_last = *v;
                    large_damage_jump = true;
                }
            }
        }

        if (m_force_update || is_new_step || large_damage_jump) {
            m_force_update = false;
            m_updated_this_iter = true;
            m_last_factorized_time = state.time;
            if (v) m_v_last = *v;
            return true;
        }

        m_updated_this_iter = false;
        // Pendant les sous-iterations de Picard du meme pas de temps :
        // matrice gelee (Modified Picard), seul F(P) est assemble et resolu en direct.
        return false;
    }

    bool is_matrix_stale(const PhysicsState& state) const override {
        // If we already factorized K_u on this iteration, it is fresh.
        if (m_updated_this_iter) return false;
        const Eigen::VectorXd* v = state.get_field("v_prev");
        if (!v || m_v_last.size() != v->size()) return false;
        const double tol = state.config ? std::max(1e-3, state.config->simulation.tol_vfield) : 1e-3;
        return (*v - m_v_last).cwiseAbs().maxCoeff() > tol;
    }

    void force_next_matrix_update() const override {
        m_force_update = true;
    }

    void reset_matrix_cache() const override {
        m_last_factorized_time = -1.0;
        m_v_last.resize(0);
        m_force_update = false;
        m_updated_this_iter = false;
    }

public:
    void prepare_step(const PhysicsState& state) const {
        // Gauss-Seidel (Algorithm 1, Abdollahi & Arias 2011): Mechanics uses freshly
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

        const Eigen::VectorXd* Px = m_has_cached_fields ? m_cached_Px_prev : (state.get_field("Px") ? state.get_field("Px") : state.get_field("Px_prev"));
        const Eigen::VectorXd* Py = m_has_cached_fields ? m_cached_Py_prev : (state.get_field("Py") ? state.get_field("Py") : state.get_field("Py_prev"));
        const Eigen::VectorXd* v  = m_has_cached_fields ? m_cached_v_prev  : state.get_field("v_prev");
        
        int n_nodes = ctx.elem.get_num_nodes();
        global_dofs.resize(2 * n_nodes);
        std::array<int, 8> geom_indices;
        std::array<int, 8> p_dofs;
        
        for (int i=0; i<n_nodes; ++i) { 
            int idx = ctx.mesh.get_node_index(ctx.elem_idx, i);
            geom_indices[i] = idx;
            p_dofs[i] = state.p_dof_map ? state.p_dof_map->dof_for(ctx.elem_idx, i) : idx;
            global_dofs[2*i]   = 2*idx;
            global_dofs[2*i+1] = 2*idx+1;
        }

        const Eigen::Matrix3d C = material.get_elastic_matrix();
        const double eta_k = material.get_eta_k();
        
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
                P_gp(0) += Ni * (Px ? (*Px)(p_idx) : 0.0);
                P_gp(1) += Ni * (Py ? (*Py)(p_idx) : 0.0);
                v_gp    += Ni * (v ? (*v)(g_idx) : 0.0);
            }
            
            int n_local_dofs = 2 * num_n;
            Eigen::Matrix<double, 3, Eigen::Dynamic, 0, 3, 16> B; B.setZero(3, n_local_dofs);
            for (int i = 0; i < num_n; ++i) {
                B(0, 2*i)   = grad_N_buffer(0, i);
                B(1, 2*i+1) = grad_N_buffer(1, i);
                B(2, 2*i)   = grad_N_buffer(1, i);
                B(2, 2*i+1) = grad_N_buffer(0, i);
            }
            
            const Eigen::Vector3d sigma_0 = material.compute_sigma_0(P_gp);
            const double degradation = (v_gp * v_gp) + eta_k;
            const double deg_dV = degradation * dV;
            
            Eigen::Matrix<double, 3, Eigen::Dynamic, 0, 3, 16> CB = (C * deg_dV) * B;
            K_local.topLeftCorner(n_local_dofs, n_local_dofs).noalias() += B.transpose() * CB;
            F_local.head(n_local_dofs).noalias() -= B.transpose() * (sigma_0 * deg_dV);
        });
    }

    // Fast path for RHS-only assembly (skips C and B^T * C * B completely)
    void compute_element_rhs(const ElementContext& ctx, const PhysicsState& state,
                             Eigen::Ref<Eigen::VectorXd> F_local,
                             std::vector<int>& global_dofs) const override
    {
        const MaterialModel& material = state.polycrystal
            ? state.polycrystal->get_material(ctx.elem_idx, ctx.material_id, *state.materials_manager)
            : state.materials_manager->get_material(ctx.material_id);

        const Eigen::VectorXd* Px = m_has_cached_fields ? m_cached_Px_prev : (state.get_field("Px") ? state.get_field("Px") : state.get_field("Px_prev"));
        const Eigen::VectorXd* Py = m_has_cached_fields ? m_cached_Py_prev : (state.get_field("Py") ? state.get_field("Py") : state.get_field("Py_prev"));
        const Eigen::VectorXd* v  = m_has_cached_fields ? m_cached_v_prev  : state.get_field("v_prev");

        int n_nodes = ctx.elem.get_num_nodes();
        global_dofs.resize(2 * n_nodes);
        std::array<int, 8> geom_indices;
        std::array<int, 8> p_dofs;

        for (int i = 0; i < n_nodes; ++i) {
            int idx = ctx.mesh.get_node_index(ctx.elem_idx, i);
            geom_indices[i] = idx;
            p_dofs[i] = state.p_dof_map ? state.p_dof_map->dof_for(ctx.elem_idx, i) : idx;
            global_dofs[2 * i]     = 2 * idx;
            global_dofs[2 * i + 1] = 2 * idx + 1;
        }

        const double eta_k = material.get_eta_k();
        Eigen::Matrix<double, 1, 8> N_buffer;
        Eigen::Matrix<double, 2, 8> grad_N_buffer;

        ElementIntegrator::integrate(ctx.elem, ctx.coords, N_buffer, grad_N_buffer, [&](int num_n, double dV, const GaussPoint2D& gp) {
            (void)gp;
            Eigen::Vector2d P_gp = Eigen::Vector2d::Zero();
            double v_gp = 0.0;
            for (int i = 0; i < num_n; ++i) {
                const double Ni = N_buffer(i);
                P_gp(0) += Ni * (Px ? (*Px)(p_dofs[i]) : 0.0);
                P_gp(1) += Ni * (Py ? (*Py)(p_dofs[i]) : 0.0);
                v_gp    += Ni * (v  ? (*v)(geom_indices[i]) : 0.0);
            }

            const Eigen::Vector3d sigma_0 = material.compute_sigma_0(P_gp);
            const double deg_dV = ((v_gp * v_gp) + eta_k) * dV;
            const double s0 = sigma_0(0) * deg_dV;
            const double s1 = sigma_0(1) * deg_dV;
            const double s2 = sigma_0(2) * deg_dV;

            for (int i = 0; i < num_n; ++i) {
                const double dNx = grad_N_buffer(0, i);
                const double dNy = grad_N_buffer(1, i);
                F_local(2 * i)     -= dNx * s0 + dNy * s2;
                F_local(2 * i + 1) -= dNy * s1 + dNx * s2;
            }
        });
    }
};
