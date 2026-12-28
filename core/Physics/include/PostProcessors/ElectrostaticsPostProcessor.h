#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Physics/include/State/FieldState.h"
#include "Mesh/include/Mesh.h"
#include "Mesh/include/FEM.h"
#include "Mesh/include/IDofMap.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Microstructure/Polycrystal.h"
#include "IO/include/Datafile.h"
#include "IO/include/ConfigTypes.h"

#ifdef _OPENMP
#include <omp.h>
#endif

class ElectrostaticsPostProcessor : public IPostProcessor {
public:
    FieldState Ex, Ey, Dx, Dy;

private:
    Eigen::VectorXd m_num_Ex;
    Eigen::VectorXd m_num_Ey;
    Eigen::VectorXd m_num_Dx;
    Eigen::VectorXd m_num_Dy;
    Eigen::VectorXd m_weight;

public:
    void register_fields(PhysicsState& state) override {
        state.fields["Ex"] = &Ex.current;
        state.fields["Ey"] = &Ey.current;
        state.fields["Dx"] = &Dx.current;
        state.fields["Dy"] = &Dy.current;
    }

    void compute(const PhysicsState& state, const Mesh& mesh) override {
        const int n_nodes = mesh.get_num_nodes();
        if (Ex.current.size() != n_nodes) {
            Ex.resize_and_reset(n_nodes);
            Ey.resize_and_reset(n_nodes);
            Dx.resize_and_reset(n_nodes);
            Dy.resize_and_reset(n_nodes);
        }

        const Eigen::VectorXd* Px = state.get_field("Px");
        const Eigen::VectorXd* Py = state.get_field("Py");
        const Eigen::VectorXd* phi = state.get_field("phi");
        const Eigen::VectorXd* v = state.get_field("v");
        const IDofMap* p_dof_map = state.p_dof_map;

        if (!phi || !state.materials_manager) {
            Ex.current.setZero();
            Ey.current.setZero();
            Dx.current.setZero();
            Dy.current.setZero();
            return;
        }

        const bool is_impermeable = state.config && (state.config->fracture.mode == CrackBCType::IMPERMEABLE);

        if (m_num_Ex.size() != n_nodes) {
            m_num_Ex.resize(n_nodes);
            m_num_Ey.resize(n_nodes);
            m_num_Dx.resize(n_nodes);
            m_num_Dy.resize(n_nodes);
            m_weight.resize(n_nodes);
        }

        #pragma omp parallel for schedule(static)
        for (int n = 0; n < n_nodes; ++n) {
            m_num_Ex(n) = 0.0; m_num_Ey(n) = 0.0; m_num_Dx(n) = 0.0; m_num_Dy(n) = 0.0; m_weight(n) = 0.0;
        }

        const auto& color_groups = mesh.get_color_groups();

        #pragma omp parallel
        {
            Eigen::Matrix<double, 1, 8> N;
            Eigen::Matrix<double, 2, 8> grad_N;

            for (size_t c = 0; c < color_groups.size(); ++c) {
                const auto& group = color_groups[c];

                #pragma omp for schedule(static)
                for (size_t idx = 0; idx < group.size(); ++idx) {
                    int e = group[idx];
                    
                    const Element& elem = mesh.get_elements()[e];
                    auto coords = mesh.get_element_coords(e);
                    const int mat_id = elem.ref_tag;
                    const MaterialModel& material = state.polycrystal
                        ? state.polycrystal->get_material(e, mat_id, *state.materials_manager)
                        : state.materials_manager->get_material(mat_id);

                    const double eta_k = material.get_eta_k();

                    ElementIntegrator::integrate(elem, coords, N, grad_N, [&](int n_local, double dV, const GaussPoint2D& gp) {
                        (void)gp;
                        Eigen::Vector2d P_gp = Eigen::Vector2d::Zero();
                        Eigen::Vector2d E_gp = Eigen::Vector2d::Zero();
                        double v_gp = 0.0;

                        for (int i = 0; i < n_local; ++i) {
                            const int g_idx = mesh.get_node_index(e, i);
                            const int p_idx = p_dof_map ? p_dof_map->dof_for(e, i) : g_idx;
                            const double phi_val = (*phi)[g_idx];

                            P_gp(0) += N(i) * (Px ? (*Px)[p_idx] : 0.0);
                            P_gp(1) += N(i) * (Py ? (*Py)[p_idx] : 0.0);
                            v_gp    += N(i) * (v  ? (*v)[g_idx]  : 0.0);

                            E_gp(0) -= grad_N(0, i) * phi_val;
                            E_gp(1) -= grad_N(1, i) * phi_val;
                        }

                        const double eps_eff = material.compute_effective_permittivity(v_gp, eta_k, is_impermeable);
                        const Eigen::Vector2d P_eff = material.compute_effective_polarization(P_gp, v_gp, eta_k, is_impermeable);
                        const Eigen::Vector2d D_gp = eps_eff * E_gp + P_eff;

                        for (int i = 0; i < n_local; ++i) {
                            const int g_idx = mesh.get_node_index(e, i);
                            const double w = N(i) * dV;
                            m_num_Ex(g_idx) += E_gp(0) * w;
                            m_num_Ey(g_idx) += E_gp(1) * w;
                            m_num_Dx(g_idx) += D_gp(0) * w;
                            m_num_Dy(g_idx) += D_gp(1) * w;
                            m_weight(g_idx) += w;
                        }
                    });
                }
            }
        }

        #pragma omp parallel for schedule(static)
        for (int n = 0; n < n_nodes; ++n) {
            const double w = m_weight(n);
            Ex.current(n) = (w > 1e-14) ? m_num_Ex(n) / w : 0.0;
            Ey.current(n) = (w > 1e-14) ? m_num_Ey(n) / w : 0.0;
            Dx.current(n) = (w > 1e-14) ? m_num_Dx(n) / w : 0.0;
            Dy.current(n) = (w > 1e-14) ? m_num_Dy(n) / w : 0.0;
        }
    }
};
