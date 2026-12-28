#pragma once
#include "IO/include/Datafile.h"

// =========================================================================
// TimeManager - Gestionnaire de pas de temps
//
// Deux modes de fonctionnement :
// 1. Mode Fixe (par defaut, compatible papier Abdollahi & Arias 2011) :
//    dt = cte, sans rejet ni adaptation.
// 2. Mode Adaptatif avec Rollback (adaptive_dt = true dans TOML) :
//    - Rejet du pas et division de dt (cutback) en cas de divergence Picard ou
//      echec lineaire.
//    - Augmentation progressive de dt (growth) lorsque la convergence est rapide.
//    - Bornage strict entre dt_min et dt_max.
// =========================================================================
class TimeManager {
private:
    double current_time;
    double current_dt;
    const double initial_dt;
    double end_time;
    int current_step;

    bool adaptive;
    double dt_min;
    double dt_max;
    double dt_cutback_factor;
    double dt_growth_factor;
    int growth_threshold_iters;
    int max_cutbacks_per_step;

public:
    explicit TimeManager(const Datafile& config);

    bool is_finished() const;
    void advance_step();
    void advance_step(double dt_used);

    double get_time() const { return current_time; }
    double get_dt() const { return current_dt; }
    double get_end_time() const { return end_time; }
    int get_step() const { return current_step; }

    bool is_adaptive() const { return adaptive; }
    int get_max_cutbacks() const { return max_cutbacks_per_step; }
    double get_dt_min() const { return dt_min; }
    double get_dt_max() const { return dt_max; }

    // Helpers pour l'algorithme adaptatif avec Rollback
    double get_target_dt() const;
    bool can_reduce_dt(double dt_attempt) const;
    double compute_reduced_dt(double dt_attempt);
    void notify_step_success(int iters);
};
