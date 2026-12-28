#pragma once

#include "Mesh/include/IDofMap.h"
#include "Mesh/include/Mesh.h"
#include "Materials/Microstructure/Polycrystal.h"
#include <vector>

class PolarizationDofMap : public IDofMap {
private:
    const Mesh& m_mesh;
    int m_num_p_dofs = 0;
    std::vector<int> m_dof_to_node;
public:
    PolarizationDofMap(const Mesh& mesh, const Polycrystal& polycrystal) : m_mesh(mesh) {
        (void)polycrystal; // non utilise par ce fallback continu
        m_num_p_dofs = mesh.get_num_nodes();
        m_dof_to_node.resize(m_num_p_dofs);
        for (int n = 0; n < m_num_p_dofs; ++n) m_dof_to_node[n] = n;
    }
    int dof_for(int element_id, int local_node) const override {
        return m_mesh.get_node_index(element_id, local_node);
    }
    int node_for(int dof_id) const override {
        return m_dof_to_node[dof_id];
    }
    int num_dofs() const override { return m_num_p_dofs; }
    int num_p_dofs() const { return m_num_p_dofs; }
};
