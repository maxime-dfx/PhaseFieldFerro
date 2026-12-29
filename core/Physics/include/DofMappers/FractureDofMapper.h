#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Physics/include/State/FieldState.h"
#include "Mesh/include/Mesh.h"
#include "Physics/include/Core/BoundaryManager.h"
#include "IO/include/Datafile.h"
#include <vector>
#include <cmath>
#include <algorithm>

class FractureDofMapper : public IPhysicsDofMapper {
private:
    const Mesh& m_mesh;
    const BoundaryManager& m_bc;
    const Datafile& m_config; 
    FieldState m_v;
    double m_alpha;

public:
    FractureDofMapper(const Mesh& mesh, const BoundaryManager& bc, const Datafile& config)
        : m_mesh(mesh), m_bc(bc), m_config(config), m_alpha(config.fracture.alpha_irreversibility) {
        m_v.resize_and_reset(mesh.get_num_nodes());
    }

    void register_fields(PhysicsState& state) override {
        state.fields["v"] = &m_v.current;
        state.fields["v_n"] = &m_v.n;
        state.fields["v_prev"] = &m_v.prev_iter;
    }

    int get_system_size() const override { return m_mesh.get_num_nodes(); }

    std::vector<FlattenedBC> get_bcs() const override {
        std::vector<FlattenedBC> flat;
        const int n = m_mesh.get_num_nodes();
        flat.reserve(static_cast<size_t>(n) / 8);
        for (int i = 0; i < n; ++i) {
            if (m_v.n(i) <= m_alpha) {
                flat.push_back({i, 0.0, true});
            }
        }
        return flat;
    }

    Eigen::VectorXd build_guess_vector() const override { return m_v.current; }

    void map_solution_to_states(const Eigen::VectorXd& sol) override {
        for (int i=0; i<sol.size(); ++i) m_v.current(i) = std::max(0.0, std::min(sol(i), m_v.n(i)));
    }

    void apply_initial_conditions() override { 
        m_v.current.setOnes(); 
        m_v.n.setOnes(); 

        // Application de la pre-fissure spatiale demandee par le TOML !
        if (m_config.fracture.enable_precrack) {
            const auto& pc = m_config.fracture.precrack;
            for (int i = 0; i < m_mesh.get_num_nodes(); ++i) {
                auto coords = m_mesh.get_node_coords(i);
                double x = coords[0], y = coords[1];
                
                double d = 1e9;
                if (pc.shape == PrecrackShape::SEGMENT) {
                    if (x < pc.x0) d = std::sqrt((x-pc.x0)*(x-pc.x0) + (y-pc.y0)*(y-pc.y0));
                    else if (x > pc.x0 + pc.length) d = std::sqrt((x-pc.x0-pc.length)*(x-pc.x0-pc.length) + (y-pc.y0)*(y-pc.y0));
                    else d = std::abs(y - pc.y0);
                }
                
                if (d < 1e8) {
                    if (pc.smooth) {
                        double v_val = 1.0 - std::exp(-d / pc.smoothing_length);
                        m_v.current(i) = std::min(m_v.current(i), v_val);
                        m_v.n(i) = std::min(m_v.n(i), v_val);
                    } else if (d <= pc.half_width) {
                        m_v.current(i) = 0.0;
                        m_v.n(i) = 0.0;
                    }
                }
            }
        }
        m_v.save_state();
        m_v.save_iteration();
    }

    void save_previous_iteration() override { m_v.save_iteration(); }
    void save_previous_state() override { m_v.save_state(); }
    void restore_previous_state() override { m_v.restore_state(); }
    void update_history() override { m_v.update_history(); }
    double calculate_error() const override { return (m_v.current - m_v.prev_iter).cwiseAbs().maxCoeff(); }

    Eigen::Index state_vector_size() const override {
        return m_v.current.size();
    }

    void pack_state_vector(Eigen::VectorXd& out, Eigen::Index offset) const override {
        out.segment(offset, m_v.current.size()) = m_v.current;
    }

    void unpack_state_vector(const Eigen::VectorXd& in, Eigen::Index offset) override {
        const Eigen::Index n = m_v.current.size();
        for (Eigen::Index i = 0; i < n; ++i) {
            if (m_v.n(i) <= m_alpha) {
                m_v.current(i) = 0.0;
            } else {
                m_v.current(i) = std::clamp(in(offset + i), 0.0, m_v.n(i));
            }
        }
    }
};
