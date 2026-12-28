#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Microstructure/Polycrystal.h"
#include "Mesh/include/FEM.h"
#include "Mesh/include/IDofMap.h"
#include "IO/include/Datafile.h"
#include "IO/include/ConfigTypes.h"
#include "Utils/include/Profiling.h"
#include "Utils/include/Logger.h"
#include <array>
#include <vector>
#include <algorithm>

class FractureEquation : public IElementEquation {
public:
    // --- TAGS POUR TRACY ---
    static constexpr const char* ModuleName       = "Fracture";
    static constexpr uint32_t    Color            = PROFILE_COLOR_FRACTURE;
    static constexpr const char* ZoneAssemblySlow = "Fracture::Assembly_Triplets";
    static constexpr const char* ZoneAssemblyFast = "Fracture::Assembly_CSR";
    static constexpr const char* ZoneSolveCompute = "Fracture::Solve_Compute";
    static constexpr const char* ZoneSolveApply   = "Fracture::Solve_Apply";
    static constexpr const char* ZonePostProcess  = "Fracture::PostProcessing";

private:
    mutable const Eigen::VectorXd* m_cached_Px_prev  = nullptr;
    mutable const Eigen::VectorXd* m_cached_Py_prev  = nullptr;
    mutable const Eigen::VectorXd* m_cached_ux_prev  = nullptr;
    mutable const Eigen::VectorXd* m_cached_uy_prev  = nullptr;
    mutable const Eigen::VectorXd* m_cached_phi_prev = nullptr;
    mutable const Eigen::VectorXd* m_cached_v_prev   = nullptr;
    mutable bool m_has_cached_fields = false;

    mutable double m_last_factorized_time = -1.0;

public:
    bool needs_matrix_update(const PhysicsState& state) const override {
        // K_dam contains 2*H_drive(u_m, p_m, phi_m), which evolves at every Picard
        // iteration, and active irreversibility BCs can also change. Always update.
        (void)state;
        return true;
    }

    void reset_matrix_cache() const override {
        m_last_factorized_time = -1.0;
    }

public:
    void prepare_step(const PhysicsState& state) const {
        // Gauss-Seidel (Algorithm 1, Abdollahi & Arias 2011): Fracture uses freshly
        // updated P_m, u_m, phi_m (with *_prev fallback for isolated unit tests) and v_{m-1}.
        m_cached_Px_prev  = state.get_field("Px")  ? state.get_field("Px")  : state.get_field("Px_prev");
        m_cached_Py_prev  = state.get_field("Py")  ? state.get_field("Py")  : state.get_field("Py_prev");
        m_cached_ux_prev  = state.get_field("ux")  ? state.get_field("ux")  : state.get_field("ux_prev");
        m_cached_uy_prev  = state.get_field("uy")  ? state.get_field("uy")  : state.get_field("uy_prev");
        m_cached_phi_prev = state.get_field("phi") ? state.get_field("phi") : state.get_field("phi_prev");
        m_cached_v_prev   = state.get_field("v_prev");
        m_has_cached_fields = true;
    }

    void clear_step() const {
        m_has_cached_fields = false;
        m_cached_Px_prev  = nullptr;
        m_cached_Py_prev  = nullptr;
        m_cached_ux_prev  = nullptr;
        m_cached_uy_prev  = nullptr;
        m_cached_phi_prev = nullptr;
        m_cached_v_prev   = nullptr;
    }
    
    void compute_element_matrices(const ElementContext& ctx, const PhysicsState& state, 
                                  Eigen::Ref<Eigen::MatrixXd> K_local, Eigen::Ref<Eigen::VectorXd> F_local,
                                  std::vector<int>& global_dofs) const override 
    {
        const MaterialModel& material = state.polycrystal
            ? state.polycrystal->get_material(ctx.elem_idx, ctx.material_id, *state.materials_manager)
            : state.materials_manager->get_material(ctx.material_id);
        bool is_impermeable = (state.config->fracture.mode == CrackBCType::IMPERMEABLE);
    
        double mu_v = material.get_mu_v();
        double kappa = material.get_kappa();
        const double dt = state.dt;
        double Gc_elem = material.get_Gc();
        if (state.polycrystal && state.polycrystal->is_fracture_band_element(ctx.elem_idx)) {
            int gb_id = state.config->crystal.grain_boundary_material_id;
            if (gb_id != -1) {
                const auto& gb_mat = state.materials_manager->get_material(gb_id);
                Gc_elem = gb_mat.get_Gc();
                mu_v = gb_mat.get_mu_v();   
                kappa = gb_mat.get_kappa(); 
            }
        }

        const double mu_v_dt = mu_v / dt;
        const double Gc_2kappa = Gc_elem / (2.0 * kappa);
        const double diff_coeff = 2.0 * Gc_elem * kappa;
        const double mass_coeff_floor = 1e-6 * mu_v_dt;
        const double base_mass_coeff = mu_v_dt + Gc_2kappa;

        const Eigen::VectorXd* Px_prev  = m_has_cached_fields ? m_cached_Px_prev  : (state.get_field("Px")  ? state.get_field("Px")  : state.get_field("Px_prev"));
        const Eigen::VectorXd* Py_prev  = m_has_cached_fields ? m_cached_Py_prev  : (state.get_field("Py")  ? state.get_field("Py")  : state.get_field("Py_prev"));
        const Eigen::VectorXd* ux_prev  = m_has_cached_fields ? m_cached_ux_prev  : (state.get_field("ux")  ? state.get_field("ux")  : state.get_field("ux_prev"));
        const Eigen::VectorXd* uy_prev  = m_has_cached_fields ? m_cached_uy_prev  : (state.get_field("uy")  ? state.get_field("uy")  : state.get_field("uy_prev"));
        const Eigen::VectorXd* phi_prev = m_has_cached_fields ? m_cached_phi_prev : (state.get_field("phi") ? state.get_field("phi") : state.get_field("phi_prev"));
        const Eigen::VectorXd* v_prev   = m_has_cached_fields ? m_cached_v_prev   : state.get_field("v_prev");
        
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
            Eigen::Matrix2d grad_P_gp = Eigen::Matrix2d::Zero();
            Eigen::Matrix2d eps_gp = Eigen::Matrix2d::Zero();
            Eigen::Vector2d E_gp = Eigen::Vector2d::Zero();
            double v_n_gp = 0.0;
            
            for (int i = 0; i < num_n; ++i) {
                int g_idx = geom_indices[i];
                int p_idx = p_dofs[i];
                
                double px_val = Px_prev ? (*Px_prev)[p_idx] : 0.0;
                double py_val = Py_prev ? (*Py_prev)[p_idx] : 0.0;
                double Ni = N_buffer(i);
                
                P_gp(0) += Ni * px_val; 
                P_gp(1) += Ni * py_val;
                
                grad_P_gp(0, 0) += grad_N_buffer(0,i) * px_val; grad_P_gp(0, 1) += grad_N_buffer(1,i) * px_val;
                grad_P_gp(1, 0) += grad_N_buffer(0,i) * py_val; grad_P_gp(1, 1) += grad_N_buffer(1,i) * py_val;
                
                v_n_gp += Ni * (v_prev ? (*v_prev)[g_idx] : 0.0);
                
                double ux_val = ux_prev ? (*ux_prev)[g_idx] : 0.0;
                double uy_val = uy_prev ? (*uy_prev)[g_idx] : 0.0;
                eps_gp(0,0) += grad_N_buffer(0, i) * ux_val;
                eps_gp(1,1) += grad_N_buffer(1, i) * uy_val;
                eps_gp(0,1) += 0.5 * (grad_N_buffer(1, i) * ux_val + grad_N_buffer(0, i) * uy_val);
                eps_gp(1,0) = eps_gp(0,1);
                
                double phi_val = phi_prev ? (*phi_prev)[g_idx] : 0.0;
                E_gp(0) -= grad_N_buffer(0, i) * phi_val;
                E_gp(1) -= grad_N_buffer(1, i) * phi_val;
            }
            
            if (!is_impermeable) E_gp.setZero();
            const double H_drive = material.compute_H_drive(grad_P_gp, P_gp, eps_gp, E_gp, is_impermeable);
            
            double mass_coeff = base_mass_coeff + 2.0 * H_drive;
            if (mass_coeff < mass_coeff_floor) {
                Logger::debug("[FractureEquation] mass_coeff_floor active : mass_coeff=",
                               mass_coeff, " < floor=", mass_coeff_floor,
                               " (H_drive=", H_drive, ", elem=", ctx.elem_idx, ")");
            }
            mass_coeff = std::max(mass_coeff, mass_coeff_floor);
            const double rhs_coeff = mu_v_dt * v_n_gp + Gc_2kappa;
            
            auto N = N_buffer.head(num_n);
            auto grad_N = grad_N_buffer.leftCols(num_n);
            K_local.topLeftCorner(num_n, num_n).noalias() += (mass_coeff * dV) * (N.transpose() * N);
            K_local.topLeftCorner(num_n, num_n).noalias() += (diff_coeff * dV) * (grad_N.transpose() * grad_N);
            F_local.head(num_n).noalias() += (rhs_coeff * dV) * N.transpose();
        });
    }
};
