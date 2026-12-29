#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Physics/include/State/FieldState.h"
#include "Mesh/include/Mesh.h"
#include "Physics/include/Core/BoundaryManager.h"
#include <vector>

class MechanicsDofMapper : public IPhysicsDofMapper {
private:
    const Mesh& m_mesh;
    const BoundaryManager& m_bc;
    FieldState m_ux, m_uy;
public:
    MechanicsDofMapper(const Mesh& mesh, const BoundaryManager& bc) : m_mesh(mesh), m_bc(bc) {
        int n = m_mesh.get_num_nodes();
        m_ux.resize_and_reset(n); m_uy.resize_and_reset(n);
    }
    void register_fields(PhysicsState& state) override {
        state.fields["ux"] = &m_ux.current; state.fields["uy"] = &m_uy.current;
        state.fields["ux_prev"] = &m_ux.prev_iter; state.fields["uy_prev"] = &m_uy.prev_iter;
    }
    int get_system_size() const override { return m_mesh.get_num_nodes() * 2; }
    std::vector<FlattenedBC> get_bcs() const override {
        std::vector<FlattenedBC> flat;
        const auto& ux_bcs = m_bc.get_bcs("ux");
        const auto& uy_bcs = m_bc.get_bcs("uy");
        for (size_t i = 0; i < ux_bcs.size(); ++i) {
            if (ux_bcs[i].type == BCType::DIRICHLET) flat.push_back({(int)(2*i), ux_bcs[i].value, true});
            if (uy_bcs[i].type == BCType::DIRICHLET) flat.push_back({(int)(2*i+1), uy_bcs[i].value, true});
        }
        return flat;
    }
    Eigen::VectorXd build_guess_vector() const override {
        Eigen::VectorXd g(get_system_size());
        for (int i=0; i<m_mesh.get_num_nodes(); ++i) { g(2*i) = m_ux.current(i); g(2*i+1) = m_uy.current(i); }
        return g;
    }
    void map_solution_to_states(const Eigen::VectorXd& sol) override {
        for (int i=0; i<m_mesh.get_num_nodes(); ++i) { m_ux.current(i) = sol(2*i); m_uy.current(i) = sol(2*i+1); }
    }
    void apply_initial_conditions() override { }
    void save_previous_iteration() override { m_ux.save_iteration(); m_uy.save_iteration(); }
    void save_previous_state() override { m_ux.save_state(); m_uy.save_state(); }
    void restore_previous_state() override { m_ux.restore_state(); m_uy.restore_state(); }
    void update_history() override { m_ux.update_history(); m_uy.update_history(); }
    double calculate_error() const override { return 0.0; }

    Eigen::Index state_vector_size() const override {
        return m_ux.current.size() + m_uy.current.size();
    }
    void pack_state_vector(Eigen::VectorXd& out, Eigen::Index offset) const override {
        const Eigen::Index n = m_ux.current.size();
        out.segment(offset, n) = m_ux.current;
        out.segment(offset + n, n) = m_uy.current;
    }
    void unpack_state_vector(const Eigen::VectorXd& in, Eigen::Index offset) override {
        const Eigen::Index n = m_ux.current.size();
        m_ux.current = in.segment(offset, n);
        m_uy.current = in.segment(offset + n, n);
    }
};
