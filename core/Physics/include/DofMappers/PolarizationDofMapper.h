#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Physics/include/State/FieldState.h"
#include "Physics/include/DofMappers/PolarizationDofMap.h"
#include "Mesh/include/Mesh.h"
#include "Physics/include/Core/BoundaryManager.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Microstructure/Polycrystal.h"
#include "IO/include/Datafile.h"
#include <random>
#include <vector>
#include <algorithm>

class PolarizationDofMapper : public IPhysicsDofMapper {
private:
    const Mesh& m_mesh;
    const BoundaryManager& m_bc;
    const Polycrystal& m_polycrystal;
    const MaterialManager& m_materials;
    const Datafile& m_config; 
    int m_gb_material_id;
    PolarizationDofMap m_dof_map;
    FieldState m_px, m_py;
    double m_P0;
    double m_noise_fraction = 0.01;
    std::vector<bool> m_cached_is_matrix;
    std::vector<FlattenedBC> m_cached_bcs;

    bool element_is_ferroelectric(int e) const {
        if (m_gb_material_id != -1 && m_polycrystal.is_polarization_lock_element(e)) {
            return m_materials.get_material(m_gb_material_id).is_ferroelectric();
        }
        const Element& elem = m_mesh.get_elements()[static_cast<std::size_t>(e)];
        return m_materials.get_material(elem.ref_tag).is_ferroelectric();
    }

    std::vector<bool> compute_node_is_matrix() const {
        int n = m_dof_map.num_p_dofs();
        std::vector<bool> is_matrix(n, false);
        const int num_elements = m_mesh.get_num_elements();
        for (int e = 0; e < num_elements; ++e) {
            if (element_is_ferroelectric(e)) continue;
            const Element& elem = m_mesh.get_elements()[static_cast<std::size_t>(e)];
            for (int i = 0; i < elem.get_num_nodes(); ++i) {
                int p_idx = m_dof_map.dof_for(e, i);
                is_matrix[p_idx] = true;
            }
        }
        return is_matrix;
    }

public:
    PolarizationDofMapper(const Mesh& mesh, const BoundaryManager& bc, const Polycrystal& pc,
                          const Datafile& config, const MaterialManager& materials)
        : m_mesh(mesh), m_bc(bc), m_polycrystal(pc), m_materials(materials),
          m_config(config), m_gb_material_id(config.crystal.grain_boundary_material_id),
          m_dof_map(mesh, pc), m_P0(config.material.P0) {
        int n = m_dof_map.num_p_dofs();
        m_px.resize_and_reset(n); m_py.resize_and_reset(n);
        m_cached_is_matrix = compute_node_is_matrix();
        for (int i = 0; i < n; ++i) {
            if (!m_cached_is_matrix[i]) continue;
            m_cached_bcs.push_back(FlattenedBC{2 * i, 0.0, true});
            m_cached_bcs.push_back(FlattenedBC{2 * i + 1, 0.0, true});
        }
    }

    void register_fields(PhysicsState& state) override {
        state.fields["Px"] = &m_px.current; state.fields["Py"] = &m_py.current;
        state.fields["Px_n"] = &m_px.n; state.fields["Py_n"] = &m_py.n;
        state.fields["Px_prev"] = &m_px.prev_iter; state.fields["Py_prev"] = &m_py.prev_iter;
        state.p_dof_map = &m_dof_map;
    }

    int get_system_size() const override { return m_dof_map.num_p_dofs() * 2; }

    std::vector<FlattenedBC> get_bcs() const override {
        return m_cached_bcs;
    }

    Eigen::VectorXd build_guess_vector() const override {
        Eigen::VectorXd g(get_system_size());
        for (int i=0; i<m_dof_map.num_p_dofs(); ++i) { g(2*i) = m_px.current(i); g(2*i+1) = m_py.current(i); }
        return g;
    }

    void map_solution_to_states(const Eigen::VectorXd& sol) override {
        const double omega = m_config.simulation.omega_polarization;
        if (omega <= 0.0 || omega >= 1.0) {
            for (int i=0; i<m_dof_map.num_p_dofs(); ++i) { 
                m_px.current(i) = sol(2*i); 
                m_py.current(i) = sol(2*i+1); 
            }
        } else {
            for (int i=0; i<m_dof_map.num_p_dofs(); ++i) { 
                m_px.current(i) = omega * sol(2*i) + (1.0 - omega) * m_px.prev_iter(i); 
                m_py.current(i) = omega * sol(2*i+1) + (1.0 - omega) * m_py.prev_iter(i); 
            }
        }
    }

    void apply_initial_conditions() override {
        int n = m_dof_map.num_p_dofs();
        std::vector<bool> is_matrix = compute_node_is_matrix();
        
        // On lit les valeurs du TOML !
        double px_val = m_config.polarization.val_x_0; 
        double py_val = m_config.polarization.val_y_0;
        
        std::mt19937 rng(m_polycrystal.get_seed());
        std::uniform_real_distribution<double> noise(-m_noise_fraction * m_P0, m_noise_fraction * m_P0);
        
        Eigen::VectorXd px0(n), py0(n);
        for (int i = 0; i < n; ++i) {
            if (is_matrix[i]) {
                px0(i) = 0.0;
                py0(i) = 0.0;
            } else {
                px0(i) = px_val;
                py0(i) = py_val;
                // On ajoute du bruit uniquement si RANDOM est demande
                if (m_config.polarization.type == InitializationType::RANDOM) {
                    px0(i) += noise(rng);
                    py0(i) += noise(rng);
                }
            }
        }
        m_px.set(px0);
        m_py.set(py0);
    }

    void save_previous_iteration() override { m_px.save_iteration(); m_py.save_iteration(); }
    void save_previous_state() override { m_px.save_state(); m_py.save_state(); }
    void restore_previous_state() override { m_px.restore_state(); m_py.restore_state(); }
    void update_history() override { m_px.update_history(); m_py.update_history(); }
    double calculate_error() const override {
        return std::max((m_px.current - m_px.prev_iter).cwiseAbs().maxCoeff(), (m_py.current - m_py.prev_iter).cwiseAbs().maxCoeff());
    }

    Eigen::Index state_vector_size() const override {
        return static_cast<Eigen::Index>(m_dof_map.num_p_dofs()) * 2;
    }

    void pack_state_vector(Eigen::VectorXd& out, Eigen::Index offset) const override {
        const Eigen::Index n = m_px.current.size();
        out.segment(offset, n) = m_px.current;
        out.segment(offset + n, n) = m_py.current;
    }

    void unpack_state_vector(const Eigen::VectorXd& in, Eigen::Index offset) override {
        const Eigen::Index n = m_px.current.size();
        const double max_p = std::max(2.5, 2.5 * m_P0);
        for (Eigen::Index i = 0; i < n; ++i) {
            if (m_cached_is_matrix[static_cast<std::size_t>(i)]) {
                m_px.current(i) = 0.0;
                m_py.current(i) = 0.0;
            } else {
                m_px.current(i) = std::clamp(in(offset + i), -max_p, max_p);
                m_py.current(i) = std::clamp(in(offset + n + i), -max_p, max_p);
            }
        }
    }
};
