#pragma once

#include "Physics/include/Core/PhysicsConcepts.h"
#include "Physics/include/State/FieldState.h"
#include "Mesh/include/Mesh.h"
#include "Physics/include/Core/BoundaryManager.h"
#include <vector>

class ElectrostaticsDofMapper : public IPhysicsDofMapper {
private:
    const Mesh& m_mesh;
    const BoundaryManager& m_bc;
    FieldState m_phi;
public:
    ElectrostaticsDofMapper(const Mesh& mesh, const BoundaryManager& bc) : m_mesh(mesh), m_bc(bc) {
        m_phi.resize_and_reset(mesh.get_num_nodes());
    }
    void register_fields(PhysicsState& state) override {
        state.fields["phi"] = &m_phi.current;
        state.fields["phi_prev"] = &m_phi.prev_iter;
    }
    int get_system_size() const override { return m_mesh.get_num_nodes(); }
    std::vector<FlattenedBC> get_bcs() const override {
        std::vector<FlattenedBC> flat;
        const auto& bcs = m_bc.get_bcs("phi");
        for (size_t i = 0; i < bcs.size(); ++i) {
            if (bcs[i].type == BCType::DIRICHLET) flat.push_back({(int)i, bcs[i].value, true});
        }
        return flat;
    }
    Eigen::VectorXd build_guess_vector() const override { return m_phi.current; }
    void map_solution_to_states(const Eigen::VectorXd& sol) override { m_phi.current = sol; }
    void apply_initial_conditions() override { }
    void save_previous_iteration() override { m_phi.save_iteration(); }
    void save_previous_state() override { m_phi.save_state(); }
    void restore_previous_state() override { m_phi.restore_state(); }
    void update_history() override { m_phi.update_history(); }
    double calculate_error() const override { return 0.0; }

    Eigen::Index state_vector_size() const override {
        return m_phi.current.size();
    }
    void pack_state_vector(Eigen::VectorXd& out, Eigen::Index offset) const override {
        out.segment(offset, m_phi.current.size()) = m_phi.current;
    }
    void unpack_state_vector(const Eigen::VectorXd& in, Eigen::Index offset) override {
        m_phi.current = in.segment(offset, m_phi.current.size());
    }
};
