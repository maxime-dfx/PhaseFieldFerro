#include "../include/TimeManager.h"
#include "Utils/include/Logger.h"
#include <algorithm>
#include <cmath>

TimeManager::TimeManager(const Datafile& config)
    : current_time(0.0),
      current_dt(config.simulation.dt),
      initial_dt(config.simulation.dt),
      end_time(config.simulation.total_time),
      current_step(0),
      adaptive(config.simulation.adaptive_dt),
      dt_min(config.simulation.dt_min),
      dt_max(config.simulation.dt_max),
      dt_cutback_factor(config.simulation.dt_cutback_factor),
      dt_growth_factor(config.simulation.dt_growth_factor),
      growth_threshold_iters(config.simulation.growth_threshold_iters),
      max_cutbacks_per_step(config.simulation.max_cutbacks_per_step)
{
    if (adaptive) {
        Logger::info("[TimeManager] Initialisation en mode ADAPTATIF : dt_init=", current_dt,
                     ", dt_min=", dt_min, ", dt_max=", dt_max,
                     ", cutback_factor=", dt_cutback_factor, ", growth_factor=", dt_growth_factor);
    } else {
        Logger::info("[TimeManager] Initialisation en mode FIXE : dt=", current_dt,
                     ", total_time=", end_time);
    }
}

bool TimeManager::is_finished() const {
    return current_time >= (end_time - 1e-12);
}

void TimeManager::advance_step() {
    advance_step(current_dt);
}

void TimeManager::advance_step(double dt_used) {
    current_time += dt_used;
    current_step++;
}

double TimeManager::get_target_dt() const {
    double dt_attempt = current_dt;
    if (current_time + dt_attempt > end_time) {
        dt_attempt = end_time - current_time;
    }
    return dt_attempt;
}

bool TimeManager::can_reduce_dt(double dt_attempt) const {
    if (!adaptive) return false;
    return (dt_attempt * dt_cutback_factor >= dt_min * 0.999);
}

double TimeManager::compute_reduced_dt(double dt_attempt) {
    if (!adaptive) return dt_attempt;
    double new_dt = std::max(dt_attempt * dt_cutback_factor, dt_min);
    current_dt = new_dt;
    Logger::info("[TimeManager] Cutback dt : ", dt_attempt, " -> ", new_dt,
                 " (dt_min=", dt_min, ")");
    return new_dt;
}

void TimeManager::notify_step_success(int iters) {
    if (!adaptive) return;
    if (iters <= growth_threshold_iters && current_dt < dt_max) {
        double new_dt = std::min(current_dt * dt_growth_factor, dt_max);
        Logger::debug("[TimeManager] Convergence rapide (", iters, " iters <= ",
                     growth_threshold_iters, ") : croissance dt ", current_dt,
                     " -> ", new_dt, " (dt_max=", dt_max, ")");
        current_dt = new_dt;
    }
}

