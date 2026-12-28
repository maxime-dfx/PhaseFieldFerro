#include "Tests/include/TestFramework.h"
#include "Core/include/TimeManager.h"
#include "IO/include/Datafile.h"
#include "Physics/include/State/FieldState.h"
#include "Physics/include/Core/PhysicsManager.h"
#include "Mesh/include/MeshGenerators.h"
#include "Materials/Core/MaterialManager.h"
#include "Materials/Models/Ferroelectric.h"
#include <fstream>
#include <cstdio>
#include <memory>
#include <cmath>

static Datafile make_test_config(bool adaptive, double dt, double total_time,
                                double dt_min = 1e-4, double dt_max = 0.1,
                                double cutback = 0.5, double growth = 1.2,
                                int max_cutbacks = 4, int threshold_iters = 3) {
    std::string path = "test_time_manager_tmp.toml";
    std::ofstream out(path);
    out << "[simulation]\n"
        << "output_dir = \".\"\n"
        << "total_time = " << total_time << "\n"
        << "dt = " << dt << "\n"
        << "adaptive_dt = " << (adaptive ? "true" : "false") << "\n"
        << "dt_min = " << dt_min << "\n"
        << "dt_max = " << dt_max << "\n"
        << "dt_cutback_factor = " << cutback << "\n"
        << "dt_growth_factor = " << growth << "\n"
        << "max_cutbacks_per_step = " << max_cutbacks << "\n"
        << "growth_threshold_iters = " << threshold_iters << "\n"
        << "[mesh]\nLx=1.0\nLy=1.0\nnx=2\nny=2\nelement_type=\"Q4\"\n"
        << "[material]\n[crystal]\nnum_grains=1\n";
    out.close();

    Datafile config(path);
    std::remove(path.c_str());
    return config;
}

TEST_CASE("TimeManager : Mode Fixe nominal (Abdollahi & Arias 2011)") {
    Datafile cfg = make_test_config(false, 0.05, 0.20);
    TimeManager tm(cfg);

    CHECK_FALSE(tm.is_adaptive());
    CHECK_NEAR(tm.get_time(), 0.0, 1e-12);
    CHECK_NEAR(tm.get_dt(), 0.05, 1e-12);
    CHECK_EQUAL(tm.get_step(), 0);
    CHECK_FALSE(tm.is_finished());

    // 4 pas de 0.05
    for (int i = 0; i < 4; ++i) {
        CHECK_FALSE(tm.is_finished());
        tm.advance_step();
    }

    CHECK_EQUAL(tm.get_step(), 4);
    CHECK_NEAR(tm.get_time(), 0.20, 1e-12);
    CHECK_TRUE(tm.is_finished());
}

TEST_CASE("TimeManager : Mode Adaptatif - Cutback et borne minimale dt_min") {
    Datafile cfg = make_test_config(true, 0.04, 1.0, 0.01, 0.10, 0.5, 1.2, 5, 3);
    TimeManager tm(cfg);

    CHECK_TRUE(tm.is_adaptive());
    CHECK_NEAR(tm.get_dt(), 0.04, 1e-12);
    CHECK_EQUAL(tm.get_max_cutbacks(), 5);

    // 1er cutback : 0.04 -> 0.02
    CHECK_TRUE(tm.can_reduce_dt(tm.get_dt()));
    double dt1 = tm.compute_reduced_dt(tm.get_dt());
    CHECK_NEAR(dt1, 0.02, 1e-12);
    CHECK_NEAR(tm.get_dt(), 0.02, 1e-12);

    // 2e cutback : 0.02 -> 0.01 (dt_min atteint)
    CHECK_TRUE(tm.can_reduce_dt(tm.get_dt()));
    double dt2 = tm.compute_reduced_dt(tm.get_dt());
    CHECK_NEAR(dt2, 0.01, 1e-12);

    // Tentative supplémentaire : ne peut plus réduire en dessous de dt_min
    CHECK_FALSE(tm.can_reduce_dt(tm.get_dt()));
    double dt3 = tm.compute_reduced_dt(tm.get_dt());
    CHECK_NEAR(dt3, 0.01, 1e-12); // Reste borné à dt_min
}

TEST_CASE("TimeManager : Mode Adaptatif - Croissance et borne maximale dt_max") {
    Datafile cfg = make_test_config(true, 0.05, 1.0, 0.01, 0.10, 0.5, 1.5, 5, 3);
    TimeManager tm(cfg);

    // Succès avec convergence rapide (2 iters <= 3)
    tm.notify_step_success(2);
    CHECK_NEAR(tm.get_dt(), 0.075, 1e-12); // 0.05 * 1.5

    // Succès avec convergence rapide supplémentaire
    tm.notify_step_success(1);
    CHECK_NEAR(tm.get_dt(), 0.10, 1e-12); // 0.075 * 1.5 = 0.1125, borné à dt_max = 0.10

    // Succès avec convergence lente (5 iters > 3) : pas d'augmentation
    tm.notify_step_success(5);
    CHECK_NEAR(tm.get_dt(), 0.10, 1e-12);
}

TEST_CASE("TimeManager : Mode Adaptatif - Cadrage exact sur end_time") {
    Datafile cfg = make_test_config(true, 0.06, 0.10);
    TimeManager tm(cfg);

    // Étape 1 : dt_attempt = 0.06
    double dt1 = tm.get_target_dt();
    CHECK_NEAR(dt1, 0.06, 1e-12);
    tm.advance_step(dt1);
    CHECK_NEAR(tm.get_time(), 0.06, 1e-12);
    CHECK_FALSE(tm.is_finished());

    // Étape 2 : current_dt = 0.06, mais temps restant = 0.10 - 0.06 = 0.04
    double dt2 = tm.get_target_dt();
    CHECK_NEAR(dt2, 0.04, 1e-12); // Automatiquement ajusté pour ne pas dépasser total_time
    tm.advance_step(dt2);
    CHECK_NEAR(tm.get_time(), 0.10, 1e-12);
    CHECK_TRUE(tm.is_finished());
}

TEST_CASE("FieldState : Intégrité du cycle de Rollback (save_state / restore_state)") {
    FieldState fs;
    fs.resize_and_reset(4);

    Eigen::VectorXd initial(4);
    initial << 1.0, 2.0, 3.0, 4.0;
    fs.set(initial);

    CHECK_NEAR((fs.current - initial).norm(), 0.0, 1e-14);
    CHECK_NEAR((fs.backup - initial).norm(), 0.0, 1e-14);
    CHECK_NEAR((fs.n - initial).norm(), 0.0, 1e-14);

    // Sauvegarde avant pas n+1
    fs.save_state();

    // Simulation de sous-itérations Picard qui modifient 'current'
    fs.current(0) = 99.0;
    fs.current(1) = -42.0;
    fs.save_iteration(); // prev_iter prend ces valeurs corrompues

    CHECK_TRUE(fs.current(0) > 50.0);

    // Rollback
    fs.restore_state();

    // Après rollback, current et prev_iter doivent être revenus à l'état sauvegardé !
    CHECK_NEAR((fs.current - initial).norm(), 0.0, 1e-14);
    CHECK_NEAR((fs.prev_iter - initial).norm(), 0.0, 1e-14);

    // Validation du pas (update_history)
    Eigen::VectorXd converged(4);
    converged << 1.1, 2.1, 3.1, 4.1;
    fs.current = converged;
    fs.update_history();

    CHECK_NEAR((fs.n - converged).norm(), 0.0, 1e-14);
    CHECK_NEAR((fs.backup - converged).norm(), 0.0, 1e-14);
}

TEST_CASE("PhysicsManager : Rollback multi-modules complet") {
    Datafile cfg = make_test_config(true, 0.05, 0.5);
    Mesh mesh = MeshGenerators::generate_structured(cfg.mesh);
    BoundaryManager bc(mesh, cfg.boundary_rules);
    MaterialManager registry;
    registry.register_material(0, std::make_unique<SingleCrystalMaterial>(cfg.material));
    Polycrystal poly;

    PhysicsManager pm(cfg, mesh, bc, registry, poly);

    // État initial sauvegardé
    pm.save_previous_state();
    const PhysicsState& state = pm.get_current_state();

    const Eigen::VectorXd* v_ptr = state.get_field("v");
    if (v_ptr) {
        Eigen::VectorXd v_initial = *v_ptr;
        CHECK_TRUE(v_initial.size() > 0);

        // Simulation d'une étape ou altération
        pm.save_previous_state();
        
        // Exécute 1 pas
        pm.compute_one_step_physics(0.05, 0.05);

        // Rollback
        pm.restore_previous_state();

        // Vérification de la restauration
        CHECK_NEAR((*v_ptr - v_initial).norm(), 0.0, 1e-10);
    }
}
