#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Physics/include/State/FieldState.h"
#include "Mesh/include/Mesh.h"
#include "Mesh/include/FEM.h"
#include "Mesh/include/IDofMap.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Microstructure/Polycrystal.h"
#include <cmath>
#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

class StressPostProcessor : public IPostProcessor {
public:
    FieldState sigma_xx, sigma_yy, sigma_xy, von_mises;

private:
    Eigen::VectorXd m_num_xx;
    Eigen::VectorXd m_num_yy;
    Eigen::VectorXd m_num_xy;
    Eigen::VectorXd m_weight;

public:
    void register_fields(PhysicsState& state) override {
        state.fields["sigma_xx"] = &sigma_xx.current;
        state.fields["sigma_yy"] = &sigma_yy.current;
        state.fields["sigma_xy"] = &sigma_xy.current;
        state.fields["von_mises"] = &von_mises.current;
    }

    void compute(const PhysicsState& state, const Mesh& mesh) override {
        const int n_nodes = mesh.get_num_nodes();
        if (sigma_xx.current.size() != n_nodes) {
            sigma_xx.resize_and_reset(n_nodes);
            sigma_yy.resize_and_reset(n_nodes);
            sigma_xy.resize_and_reset(n_nodes);
            von_mises.resize_and_reset(n_nodes);
        }

        const Eigen::VectorXd* Px = state.get_field("Px");
        const Eigen::VectorXd* Py = state.get_field("Py");
        const Eigen::VectorXd* ux = state.get_field("ux");
        const Eigen::VectorXd* uy = state.get_field("uy");
        const Eigen::VectorXd* v  = state.get_field("v");
        const IDofMap* p_dof_map = state.p_dof_map;

        if (!ux || !uy || !state.materials_manager) {
            sigma_xx.current.setZero();
            sigma_yy.current.setZero();
            sigma_xy.current.setZero();
            von_mises.current.setZero();
            return;
        }

        if (m_num_xx.size() != n_nodes) {
            m_num_xx.resize(n_nodes);
            m_num_yy.resize(n_nodes);
            m_num_xy.resize(n_nodes);
            m_weight.resize(n_nodes);
        }

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < n_nodes; ++i) {
            m_num_xx(i) = 0.0; m_num_yy(i) = 0.0; m_num_xy(i) = 0.0; m_weight(i) = 0.0;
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

                    const Eigen::Matrix3d C = material.get_elastic_matrix();
                    const double eta_k = material.get_eta_k();

                    ElementIntegrator::integrate(elem, coords, N, grad_N, [&](int n_local, double dV, const GaussPoint2D& gp) {
                        (void)gp;
                        Eigen::Vector2d P_gp = Eigen::Vector2d::Zero();
                        double v_gp = 0.0;
                        Eigen::Matrix2d eps_gp = Eigen::Matrix2d::Zero();

                        for (int i = 0; i < n_local; ++i) {
                            const int g_idx = mesh.get_node_index(e, i);
                            const int p_idx = p_dof_map ? p_dof_map->dof_for(e, i) : g_idx;
                            const double ux_val = (*ux)[g_idx];
                            const double uy_val = (*uy)[g_idx];

                            P_gp(0) += N(i) * (Px ? (*Px)[p_idx] : 0.0);
                            P_gp(1) += N(i) * (Py ? (*Py)[p_idx] : 0.0);
                            v_gp    += N(i) * (v  ? (*v)[g_idx]  : 0.0);

                            eps_gp(0,0) += grad_N(0,i) * ux_val;
                            eps_gp(1,1) += grad_N(1,i) * uy_val;
                            eps_gp(0,1) += 0.5 * (grad_N(1,i) * ux_val + grad_N(0,i) * uy_val);
                            eps_gp(1,0) = eps_gp(0,1);
                        }

                        const Eigen::Vector3d eps_voigt(eps_gp(0,0), eps_gp(1,1), 2.0 * eps_gp(0,1));
                        const Eigen::Vector3d sigma_0 = material.compute_sigma_0(P_gp);
                        const double degradation = (v_gp * v_gp) + eta_k;
                        // compute_sigma_0 returns dW_mec/deps (already negative for b1 > 0),
                        // so total stress sigma = dW/deps = (v^2 + eta_k) * (C * eps + sigma_0).
                        const Eigen::Vector3d sigma = degradation * (C * eps_voigt + sigma_0);

                        for (int i = 0; i < n_local; ++i) {
                            const int g_idx = mesh.get_node_index(e, i);
                            const double w = N(i) * dV;
                            m_num_xx(g_idx) += sigma(0) * w;
                            m_num_yy(g_idx) += sigma(1) * w;
                            m_num_xy(g_idx) += sigma(2) * w;
                            m_weight(g_idx) += w;
                        }
                    });
                }
            }
        }

        #pragma omp parallel for schedule(static)
        for (int n = 0; n < n_nodes; ++n) {
            const double w = m_weight(n);
            sigma_xx.current(n) = (w > 1e-14) ? m_num_xx(n) / w : 0.0;
            sigma_yy.current(n) = (w > 1e-14) ? m_num_yy(n) / w : 0.0;
            sigma_xy.current(n) = (w > 1e-14) ? m_num_xy(n) / w : 0.0;

            const double sxx = sigma_xx.current(n);
            const double syy = sigma_yy.current(n);
            const double sxy = sigma_xy.current(n);
            von_mises.current(n) = std::sqrt(std::max(0.0,
                sxx * sxx - sxx * syy + syy * syy + 3.0 * sxy * sxy));
        }
    }
};
