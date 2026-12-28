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

class PolarizationEquation : public IElementEquation {
public:
    // --- TAGS POUR TRACY ---
    static constexpr const char* ModuleName       = "Polarization";
    static constexpr uint32_t    Color            = PROFILE_COLOR_POLARIZATION;
    static constexpr const char* ZoneAssemblySlow = "Polarization::Assembly_Triplets";
    static constexpr const char* ZoneAssemblyFast = "Polarization::Assembly_CSR";
    static constexpr const char* ZoneSolveCompute = "Polarization::Solve_Compute";
    static constexpr const char* ZoneSolveApply   = "Polarization::Solve_Apply";
    static constexpr const char* ZonePostProcess  = "Polarization::PostProcessing";

private:
    mutable const Eigen::VectorXd* m_cached_Px_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_Py_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_Px      = nullptr;
    mutable const Eigen::VectorXd* m_cached_Py      = nullptr;
    mutable const Eigen::VectorXd* m_cached_v_prev  = nullptr;
    mutable const Eigen::VectorXd* m_cached_ux_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_uy_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_phi_prev = nullptr;
    mutable bool m_has_cached_fields = false;

public:
    void prepare_step(const PhysicsState& state) const {
        m_cached_Px_prev  = state.get_field("Px_prev");
        m_cached_Py_prev  = state.get_field("Py_prev");
        m_cached_Px       = state.get_field("Px");
        m_cached_Py       = state.get_field("Py");
        m_cached_v_prev   = state.get_field("v_prev");
        m_cached_ux_prev  = state.get_field("ux_prev");
        m_cached_uy_prev  = state.get_field("uy_prev");
        m_cached_phi_prev = state.get_field("phi_prev");
        m_has_cached_fields = true;
    }

    void clear_step() const {
        m_has_cached_fields = false;
        m_cached_Px_prev  = nullptr;
        m_cached_Py_prev  = nullptr;
        m_cached_Px       = nullptr;
        m_cached_Py       = nullptr;
        m_cached_v_prev   = nullptr;
        m_cached_ux_prev  = nullptr;
        m_cached_uy_prev  = nullptr;
        m_cached_phi_prev = nullptr;
    }

    void compute_element_matrices(const ElementContext& ctx, const PhysicsState& state, 
                                  Eigen::Ref<Eigen::MatrixXd> K_local, Eigen::Ref<Eigen::VectorXd> F_local,
                                  std::vector<int>& global_dofs) const override 
    {
        const MaterialModel& material = state.polycrystal
            ? state.polycrystal->get_material(ctx.elem_idx, ctx.material_id, *state.materials_manager)
            : state.materials_manager->get_material(ctx.material_id);

        bool is_impermeable = (state.config->fracture.mode == CrackBCType::IMPERMEABLE);
        const double mu_p = material.get_mu_p();
        const double a0   = material.get_a0();
        const double eta_k = material.get_eta_k();
        const double dt = state.dt;
        const double inv_dt = mu_p / dt;

        const Eigen::VectorXd* Px_prev  = m_has_cached_fields ? m_cached_Px_prev  : state.get_field("Px_prev");
        const Eigen::VectorXd* Py_prev  = m_has_cached_fields ? m_cached_Py_prev  : state.get_field("Py_prev");
        const Eigen::VectorXd* Px       = m_has_cached_fields ? m_cached_Px       : state.get_field("Px");
        const Eigen::VectorXd* Py       = m_has_cached_fields ? m_cached_Py       : state.get_field("Py");
        const Eigen::VectorXd* v        = m_has_cached_fields ? m_cached_v_prev   : state.get_field("v_prev");
        const Eigen::VectorXd* ux       = m_has_cached_fields ? m_cached_ux_prev  : state.get_field("ux_prev");
        const Eigen::VectorXd* uy       = m_has_cached_fields ? m_cached_uy_prev  : state.get_field("uy_prev");
        const Eigen::VectorXd* phi      = m_has_cached_fields ? m_cached_phi_prev : state.get_field("phi_prev");

        int n_nodes = ctx.elem.get_num_nodes();
        global_dofs.resize(2 * n_nodes);
        std::array<int, 8> geom_indices;
        std::array<int, 8> p_dofs;

        for (int i=0; i<n_nodes; ++i) { 
            int idx = ctx.mesh.get_node_index(ctx.elem_idx, i);
            geom_indices[i] = idx;
            p_dofs[i] = state.p_dof_map ? state.p_dof_map->dof_for(ctx.elem_idx, i) : idx;
            global_dofs[2 * i]     = 2 * p_dofs[i]; 
            global_dofs[2 * i + 1] = 2 * p_dofs[i] + 1; 
        }

        Eigen::Matrix<double, 1, 8> N_buffer;
        Eigen::Matrix<double, 2, 8> grad_N_buffer;

        ElementIntegrator::integrate(ctx.elem, ctx.coords, N_buffer, grad_N_buffer, [&](int num_n, double dV, const GaussPoint2D& gp) {
            (void)gp;
            double v_gp = 0.0;
            double Px_prev_gp = 0.0, Py_prev_gp = 0.0;
            Eigen::Vector2d P_gp = Eigen::Vector2d::Zero();
            Eigen::Matrix2d eps_gp = Eigen::Matrix2d::Zero();
            Eigen::Vector2d E_gp = Eigen::Vector2d::Zero();

            for (int i = 0; i < num_n; ++i) {
                int g_idx = geom_indices[i]; 
                int p_idx = p_dofs[i];
                double Ni = N_buffer(i);

                P_gp(0) += Ni * (Px ? (*Px)[p_idx] : 0.0);
                P_gp(1) += Ni * (Py ? (*Py)[p_idx] : 0.0);
                
                Px_prev_gp += Ni * (Px_prev ? (*Px_prev)[p_idx] : 0.0);
                Py_prev_gp += Ni * (Py_prev ? (*Py_prev)[p_idx] : 0.0);

                v_gp += Ni * (v ? (*v)[g_idx] : 0.0);

                double ux_val = ux ? (*ux)[g_idx] : 0.0;
                double uy_val = uy ? (*uy)[g_idx] : 0.0;
                eps_gp(0,0) += grad_N_buffer(0, i) * ux_val;
                eps_gp(1,1) += grad_N_buffer(1, i) * uy_val;
                eps_gp(0,1) += 0.5 * (grad_N_buffer(1, i) * ux_val + grad_N_buffer(0, i) * uy_val);
                eps_gp(1,0) = eps_gp(0,1);

                double phi_val = phi ? (*phi)[g_idx] : 0.0;
                E_gp(0) -= grad_N_buffer(0, i) * phi_val;
                E_gp(1) -= grad_N_buffer(1, i) * phi_val;
            }

            const double penalite = (v_gp * v_gp) + eta_k;
            const GinzburgLandauTerms GL = material.compute_GL_terms(P_gp, eps_gp, E_gp, penalite, is_impermeable);
            const double a0_pen_dV = a0 * penalite * dV;
            const double inv_dt_dV = inv_dt * dV;

            for (int i = 0; i < num_n; ++i) {
                double Ni = N_buffer(i);
                double Ni_dV = Ni * dV;
                double Fx_val = Ni_dV * (inv_dt * Px_prev_gp + GL.J_11 * P_gp(0) + GL.J_12 * P_gp(1) - GL.force_px);
                double Fy_val = Ni_dV * (inv_dt * Py_prev_gp + GL.J_12 * P_gp(0) + GL.J_22 * P_gp(1) - GL.force_py);
                
                F_local(2 * i)     += Fx_val;
                F_local(2 * i + 1) += Fy_val;

                for (int j = 0; j < num_n; ++j) {
                    double Nj = N_buffer(j);
                    double mass_term = inv_dt_dV * Ni * Nj;
                    double grad_term = a0_pen_dV * (grad_N_buffer(0, i) * grad_N_buffer(0, j) + grad_N_buffer(1, i) * grad_N_buffer(1, j));
                    double common_ij = mass_term + grad_term;
                    double Nij_dV = Ni * Nj * dV;

                    K_local(2 * i,     2 * j)     += common_ij + GL.J_11 * Nij_dV;
                    K_local(2 * i,     2 * j + 1) += GL.J_12 * Nij_dV;
                    K_local(2 * i + 1, 2 * j)     += GL.J_12 * Nij_dV;
                    K_local(2 * i + 1, 2 * j + 1) += common_ij + GL.J_22 * Nij_dV;
                }
            }
        });
    }
};
