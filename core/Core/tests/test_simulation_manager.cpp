#include "Tests/include/TestFramework.h"
#include "Core/include/SimulationManager.h"
#include "IO/include/Datafile.h"
#include "Mesh/include/Mesh.h"
#include "Mesh/include/MeshGenerators.h"
#include "IO/include/ResultsExporter.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Models/Ferroelectric.h"
#include <fstream>
#include <cstdio>
#include <memory>

// =========================================================================
// Tests SimulationManager : instanciation de bout en bout (equivalent de
// ce que fait Core/src/main.cpp), sans executer la boucle temporelle
// complete (couverte plus tard par les tests globaux dans Tests/, avec
// donnees experimentales/reference).
// =========================================================================

TEST_CASE("SimulationManager : instanciation + initialize_physics() ne crashe pas") {
    std::string path = "test_simulation_manager_minimal.toml";
    std::ofstream out(path);
    out << "[simulation]\noutput_dir = \".\"\ntotal_time = 1\ndt = 0.1\n"
        << "[mesh]\nLx=1.0\nLy=1.0\nnx=2\nny=2\nelement_type=\"Q4\"\n"
        << "[material]\n[crystal]\nnum_grains=1\n";
    out.close();

    Datafile config(path);
    std::remove(path.c_str());

    Mesh mesh = MeshGenerators::generate_structured(config.mesh);
    ResultsExporter exporter(mesh);

    MaterialManager materials;
    materials.register_material(0, std::make_unique<SingleCrystalMaterial>(config.material));

    SimulationManager sim(config, mesh, exporter, materials, config.simulation.output_dir);
    sim.initialize_physics();

    std::remove((config.simulation.output_dir + "/energies.csv").c_str());
    CHECK_TRUE(true);
}

TEST_CASE("SimulationManager : freeze_polarization garde P=p_init intact tout en couplant Mecanique/Fracture") {
    std::string path = "test_simulation_manager_freeze_p.toml";
    std::ofstream out(path);
    out << "[physics]\nenable_polarization = true\nfreeze_polarization = true\n"
        << "enable_mecanics = true\nenable_electrostatics = true\nenable_fracture = true\n"
        << "[simulation]\noutput_dir = \".\"\ntotal_time = 0.03\ndt = 0.03\ndt_relax = 0.1\n"
        << "min_iter = 2\nmax_iter = 50\nsave_frequency = 100\n"
        << "[mesh]\nL_x=4.0\nL_y=4.0\nn_x=2\nn_y=2\nelement_type=\"TRIANGLE\"\n"
        << "[polarization]\nPx_0 = 1.0\nPy_0 = 0.0\nsolver_type = \"CG\"\n"
        << "[mechanics]\nsolver_type = \"DIRECT\"\n"
        << "[electrostatics]\nsolver_type = \"DIRECT\"\n"
        << "[fracture]\nmode = \"PERMEABLE\"\nsolver_type = \"CG\"\n"
        << "[material]\na0=0.1\nb1=1.4282\nb2=-0.185\nb3=0.8066\nc1=185.0\nc2=111.0\nc3=74.0\n"
        << "eps0=0.131\nGc=4.0\nkappa=2.0\nmu_p=1.0\nmu_v=15.0\neta_k=1e-6\n"
        << "alpha_1=-0.0023\nalpha_11=-0.0029\nalpha_111=0.003\nalpha_1111=0.001\n"
        << "alpha_12=-0.0011\nalpha_112=-0.00068\nalpha_1112=0.0093\nalpha_1122=1.24\n"
        << "[crystal]\nnum_grains=1\n"
        << "[[boundary_rule]]\nfield=\"phi\"\nshape=\"edge\"\nedge_name=\"left\"\nbc_type=\"DIRICHLET\"\nprofile=\"constant\"\nval=0.0\n"
        << "[[boundary_rule]]\nfield=\"phi\"\nshape=\"edge\"\nedge_name=\"right\"\nbc_type=\"DIRICHLET\"\nprofile=\"constant\"\nval=0.0\n"
        << "[[boundary_rule]]\nfield=\"ux\"\nshape=\"edge\"\nedge_name=\"bottom\"\nbc_type=\"DIRICHLET\"\nprofile=\"constant\"\nval=0.0\n"
        << "[[boundary_rule]]\nfield=\"uy\"\nshape=\"edge\"\nedge_name=\"bottom\"\nbc_type=\"DIRICHLET\"\nprofile=\"constant\"\nval=0.0\n"
        << "[[boundary_rule]]\nfield=\"uy\"\nshape=\"edge\"\nedge_name=\"top\"\nbc_type=\"DIRICHLET\"\nprofile=\"constant\"\nval=0.05\n";
    out.close();

    Datafile config(path);
    std::remove(path.c_str());

    Mesh mesh = MeshGenerators::generate_structured(config.mesh);
    mesh.compute_coloring();
    BoundaryManager bm(mesh, config.boundary_rules);
    bm.initialize_all_boundaries();

    MaterialManager materials;
    materials.register_material(0, std::make_unique<SingleCrystalMaterial>(config.material));
    Polycrystal pc(config.crystal, mesh);
    pc.attach_materials(materials, mesh, config.crystal);
    PhysicsManager pm(config, mesh, bm, materials, pc);
    pm.save_previous_state();

    int iters = pm.compute_one_step_physics(0.03, 0.03);
    CHECK_TRUE(iters >= 2);
    const auto* Px = pm.get_current_state().get_field("Px");
    const auto* Py = pm.get_current_state().get_field("Py");
    const auto* uy = pm.get_current_state().get_field("uy");
    CHECK_TRUE(Px != nullptr && Py != nullptr && uy != nullptr);
    CHECK_TRUE((Px->array() - 1.0).abs().maxCoeff() < 1e-12);
    CHECK_TRUE(Py->cwiseAbs().maxCoeff() < 1e-12);
    CHECK_TRUE(uy->cwiseAbs().maxCoeff() > 1e-3);
}
