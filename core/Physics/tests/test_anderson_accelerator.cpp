#include "Tests/include/TestFramework.h"
#include "Physics/include/Solvers/AndersonAccelerator.h"
#include "Physics/include/Solvers/internal/CGSolver.h"
#include "Physics/include/Equations/MechanicsEquation.h"
#include "Physics/include/Equations/ElectrostaticsEquation.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Models/Ferroelectric.h"
#include "Mesh/include/MeshGenerators.h"
#include "IO/include/Datafile.h"
#include <Eigen/SparseCholesky>
#include <cmath>
#include <cstdio>
#include <fstream>

namespace {
struct DummySolverTag {
    static constexpr uint32_t Color = 0xFFFFFF;
    static constexpr const char* ZoneSolveCompute = "Test::Compute";
    static constexpr const char* ZoneSolveApply   = "Test::Apply";
};
} // namespace

TEST_CASE("v1.6 AndersonAccelerator : accelere fortement un point fixe lent") {
    // Slow contractive map G(x) = A*x + b with spectral radius ~ 0.96
    const int n = 8;
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n, n);
    for (int i = 0; i < n; ++i) {
        A(i, i) = 0.90 + 0.008 * i; // 0.90 .. 0.956
        if (i + 1 < n) A(i, i + 1) = 0.02;
    }
    Eigen::VectorXd x_star = Eigen::VectorXd::LinSpaced(n, 0.5, 2.0);
    Eigen::VectorXd b = (Eigen::MatrixXd::Identity(n, n) - A) * x_star;

    auto G = [&](const Eigen::VectorXd& x) -> Eigen::VectorXd {
        return A * x + b;
    };

    // 1. Plain Picard
    Eigen::VectorXd xp = Eigen::VectorXd::Zero(n);
    int picard_iters = 0;
    for (int k = 1; k <= 500; ++k) {
        Eigen::VectorXd g = G(xp);
        picard_iters = k;
        if ((g - xp).cwiseAbs().maxCoeff() < 1e-9) { xp = g; break; }
        xp = g;
    }

    // 2. Anderson Acceleration (m = 5)
    AndersonAccelerator aa(AndersonConfig{5, 1.0, 1e-12, 10.0, 5.0});
    Eigen::VectorXd xa = Eigen::VectorXd::Zero(n);
    int aa_iters = 0;
    for (int k = 1; k <= 500; ++k) {
        Eigen::VectorXd g = G(xa);
        aa_iters = k;
        if ((g - xa).cwiseAbs().maxCoeff() < 1e-9) { xa = g; break; }
        xa = aa.compute_next(xa, g);
    }

    CHECK_TRUE((xa - x_star).cwiseAbs().maxCoeff() < 1e-7);
    CHECK_TRUE(aa_iters * 5 < picard_iters);
    CHECK_TRUE(aa.accepted_steps() > 0);
}

TEST_CASE("v1.6 AndersonAccelerator : garde trust-region et reset securises") {
    AndersonAccelerator aa(AndersonConfig{4, 1.0, 1e-10, 0.05, 3.0});
    Eigen::VectorXd x0(2); x0 << 0.0, 0.0;
    Eigen::VectorXd g0(2); g0 << 0.01, 0.01;
    Eigen::VectorXd out0 = aa.compute_next(x0, g0);
    CHECK_NEAR((out0 - g0).norm(), 0.0, 1e-14); // First step always pure Picard

    // Simulate sudden residual blowup -> must flush history & return pure Picard
    Eigen::VectorXd x1(2); x1 << 0.01, 0.01;
    Eigen::VectorXd g1(2); g1 << 1.0, 1.0; // |f1| >> 3 * |f0|
    Eigen::VectorXd out1 = aa.compute_next(x1, g1);
    CHECK_NEAR((out1 - g1).norm(), 0.0, 1e-14);
    CHECK_TRUE(aa.history_size() == 0);
    CHECK_TRUE(aa.resets() >= 1);
}

TEST_CASE("v1.6 OpenMPDiagonalCGSolver : correspond exactement a SimplicialLDLT sur SPD") {
    // 2D 15x15 Laplacian SPD matrix (225 DOFs, stored symmetrically with both triangles)
    const int m = 15;
    const int N = m * m;
    std::vector<Eigen::Triplet<double>> trips;
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < m; ++i) {
            int id = j * m + i;
            trips.emplace_back(id, id, 4.2);
            if (i > 0)     trips.emplace_back(id, id - 1, -1.0);
            if (i + 1 < m) trips.emplace_back(id, id + 1, -1.0);
            if (j > 0)     trips.emplace_back(id, id - m, -1.0);
            if (j + 1 < m) trips.emplace_back(id, id + m, -1.0);
        }
    }
    Eigen::SparseMatrix<double> A(N, N);
    A.setFromTriplets(trips.begin(), trips.end());
    A.makeCompressed();

    Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(N, -1.0, 2.0);
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ref(A);
    Eigen::VectorXd x_ref = ref.solve(rhs);

    OpenMPDiagonalCGSolver<DummySolverTag> cg(1e-11, 1000);
    cg.analyze_pattern(A);
    cg.factorize(A);
    Eigen::VectorXd x_cg = cg.solve(rhs, Eigen::VectorXd::Zero(N));

    CHECK_FALSE(cg.has_failed());
    CHECK_TRUE(cg.iterations() > 0 && cg.iterations() < 200);
    CHECK_TRUE((x_cg - x_ref).cwiseAbs().maxCoeff() < 1e-8);

    // Zero RHS edge case
    Eigen::VectorXd x_zero = cg.solve(Eigen::VectorXd::Zero(N), x_cg);
    CHECK_FALSE(cg.has_failed());
    CHECK_NEAR(x_zero.norm(), 0.0, 1e-14);
}

TEST_CASE("v1.6 compute_element_rhs : identique a compute_element_matrices pour Mechanics et Electrostatics") {
    std::string path = "test_v16_rhs_equiv.toml";
    std::ofstream out(path);
    out << "[simulation]\noutput_dir = \".\"\ntotal_time = 1.0\ndt = 0.03\n"
        << "lazy_refactor_tol = 0.06\nuse_anderson = true\nanderson_depth = 7\n"
        << "anderson_beta = 0.9\nanderson_reg = 1e-9\nanderson_max_jump = 0.3\n"
        << "[mesh]\nL_x=2.0\nL_y=2.0\nn_x=2\nn_y=2\nelement_type=\"TRIANGLE\"\n"
        << "[fracture]\nmode = \"IMPERMEABLE\"\n"
        << "[material]\nb1=1.4282\nb2=-0.185\nb3=0.8066\nc1=185.0\nc2=111.0\nc3=74.0\neps0=0.131\neta_k=1e-6\n"
        << "[crystal]\nnum_grains=1\n";
    out.close();

    Datafile cfg(path);
    std::remove(path.c_str());

    // Also verify TOML parsing of v1.6 parameters
    CHECK_NEAR(cfg.simulation.lazy_refactor_tol, 0.06, 1e-12);
    CHECK_TRUE(cfg.simulation.use_anderson);
    CHECK_TRUE(cfg.simulation.anderson_depth == 7);
    CHECK_NEAR(cfg.simulation.anderson_beta, 0.9, 1e-12);
    CHECK_NEAR(cfg.simulation.anderson_reg, 1e-9, 1e-15);
    CHECK_NEAR(cfg.simulation.anderson_max_jump, 0.3, 1e-12);

    Mesh mesh = MeshGenerators::generate_structured(cfg.mesh);
    MaterialManager mats;
    mats.register_material(0, std::make_unique<SingleCrystalMaterial>(cfg.material));

    int n_nodes = mesh.get_num_nodes();
    Eigen::VectorXd Px = Eigen::VectorXd::LinSpaced(n_nodes, 0.2, 0.9);
    Eigen::VectorXd Py = Eigen::VectorXd::LinSpaced(n_nodes, -0.4, 0.6);
    Eigen::VectorXd v  = Eigen::VectorXd::LinSpaced(n_nodes, 0.3, 1.0);

    PhysicsState st;
    st.config = &cfg;
    st.materials_manager = &mats;
    st.fields["Px"] = &Px;
    st.fields["Py"] = &Py;
    st.fields["v_prev"] = &v;

    MechanicsEquation mech;
    ElectrostaticsEquation elec;
    for (int e = 0; e < mesh.get_num_elements(); ++e) {
        auto coords = mesh.get_element_coords(e);
        ElementContext ctx{mesh.get_elements()[e], coords, e, 0, mesh};

        Eigen::MatrixXd Km = Eigen::MatrixXd::Zero(16, 16);
        Eigen::VectorXd Fm_full = Eigen::VectorXd::Zero(16);
        Eigen::VectorXd Fm_rhs  = Eigen::VectorXd::Zero(16);
        std::vector<int> d1, d2;
        mech.compute_element_matrices(ctx, st, Km, Fm_full, d1);
        mech.compute_element_rhs(ctx, st, Fm_rhs, d2);
        CHECK_TRUE(d1 == d2);
        CHECK_NEAR((Fm_full - Fm_rhs).norm(), 0.0, 1e-12);

        Eigen::MatrixXd Ke = Eigen::MatrixXd::Zero(16, 16);
        Eigen::VectorXd Fe_full = Eigen::VectorXd::Zero(16);
        Eigen::VectorXd Fe_rhs  = Eigen::VectorXd::Zero(16);
        std::vector<int> e1, e2;
        elec.compute_element_matrices(ctx, st, Ke, Fe_full, e1);
        elec.compute_element_rhs(ctx, st, Fe_rhs, e2);
        CHECK_TRUE(e1 == e2);
        CHECK_NEAR((Fe_full - Fe_rhs).norm(), 0.0, 1e-12);
    }
}
