#pragma once
//
// AndersonAccelerator.h
// -----------------------
// Safeguarded Type-II Anderson Acceleration (Pulay mixing) for accelerating
// fixed-point iterations x_{k+1} = G(x_k) in strongly coupled multiphysics
// staggered loops (Polarization + Mechanics + Electrostatics + Fracture).
//
// Supports optional slaved fields (ux, uy, phi) that are extrapolated using the
// EXACT same least-squares weights gamma* computed from the primary fixed-point
// residual (Px, Py, v), preserving phase consistency across staggered modules.

#include <Eigen/Core>
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <deque>

struct AndersonConfig {
    int depth = 6;              // History window m_max (<= 0 disables AA)
    double beta = 1.0;          // Mixing/damping factor in (0, 1]
    double reg = 1e-10;         // Relative Tikhonov regularization on Gram matrix
    double max_jump = 0.25;     // Trust-region max |x_aa - g_k|_inf before fallback
    double blowup_ratio = 5.0;  // Residual blow-up ratio triggering history reset
};

class AndersonAccelerator {
private:
    AndersonConfig m_cfg;

    bool m_has_prev = false;
    Eigen::VectorXd m_x_prev;
    Eigen::VectorXd m_f_prev;
    Eigen::VectorXd m_sx_prev;
    Eigen::VectorXd m_sf_prev;
    double m_prev_f_norm = 0.0;

    std::deque<Eigen::VectorXd> m_dX;
    std::deque<Eigen::VectorXd> m_dF;
    std::deque<Eigen::VectorXd> m_dSX;
    std::deque<Eigen::VectorXd> m_dSF;

    int m_accepted_steps = 0;
    int m_rejected_steps = 0;
    int m_resets = 0;

public:
    explicit AndersonAccelerator(AndersonConfig cfg = {}) : m_cfg(cfg) {}

    void reset() {
        m_has_prev = false;
        m_prev_f_norm = 0.0;
        m_dX.clear();
        m_dF.clear();
        m_dSX.clear();
        m_dSF.clear();
        m_resets++;
    }

    int accepted_steps() const { return m_accepted_steps; }
    int rejected_steps() const { return m_rejected_steps; }
    int resets() const { return m_resets; }
    int history_size() const { return static_cast<int>(m_dF.size()); }

    // Primary-only overload
    Eigen::VectorXd compute_next(const Eigen::VectorXd& x_k, const Eigen::VectorXd& g_k) {
        Eigen::VectorXd empty_s, dummy_out;
        return compute_next_with_slaved(x_k, g_k, empty_s, empty_s, dummy_out);
    }

    // Coupled primary + slaved fields overload:
    // gamma* is determined strictly from primary residual f_k = g_k - x_k,
    // and applied consistently to both primary (x, g) and slaved (sx, sg) fields.
    Eigen::VectorXd compute_next_with_slaved(const Eigen::VectorXd& x_k, const Eigen::VectorXd& g_k,
                                             const Eigen::VectorXd& sx_k, const Eigen::VectorXd& sg_k,
                                             Eigen::VectorXd& s_out) {
        const bool has_slaved = (sx_k.size() > 0 && sx_k.size() == sg_k.size());
        if (has_slaved) s_out = sg_k;

        if (m_cfg.depth <= 0 || x_k.size() == 0 || x_k.size() != g_k.size()) {
            return g_k;
        }

        const Eigen::VectorXd f_k = g_k - x_k;
        const double f_norm = f_k.norm();
        if (!std::isfinite(f_norm) || f_norm == 0.0) {
            return g_k;
        }

        Eigen::VectorXd sf_k;
        if (has_slaved) sf_k = sg_k - sx_k;

        // First call after reset: store (x_0, f_0) and take a pure Picard step.
        if (!m_has_prev || m_x_prev.size() != x_k.size() || (has_slaved && m_sx_prev.size() != sx_k.size())) {
            m_x_prev = x_k;
            m_f_prev = f_k;
            if (has_slaved) { m_sx_prev = sx_k; m_sf_prev = sf_k; }
            m_prev_f_norm = f_norm;
            m_has_prev = true;
            m_dX.clear(); m_dF.clear();
            m_dSX.clear(); m_dSF.clear();
            return g_k;
        }

        // Safeguard 1: residual blow-up -> flush history and take pure Picard step.
        if (m_prev_f_norm > 0.0 && f_norm > m_cfg.blowup_ratio * m_prev_f_norm) {
            m_dX.clear(); m_dF.clear();
            m_dSX.clear(); m_dSF.clear();
            m_x_prev = x_k; m_f_prev = f_k;
            if (has_slaved) { m_sx_prev = sx_k; m_sf_prev = sf_k; }
            m_prev_f_norm = f_norm;
            m_rejected_steps++;
            m_resets++;
            return g_k;
        }

        // Append new difference pair
        Eigen::VectorXd dx = x_k - m_x_prev;
        Eigen::VectorXd df = f_k - m_f_prev;
        Eigen::VectorXd dsx, dsf;
        if (has_slaved) {
            dsx = sx_k - m_sx_prev;
            dsf = sf_k - m_sf_prev;
        }
        const double df_norm = df.norm();

        m_x_prev = x_k; m_f_prev = f_k;
        if (has_slaved) { m_sx_prev = sx_k; m_sf_prev = sf_k; }
        m_prev_f_norm = f_norm;

        if (df_norm > 1e-15 && std::isfinite(df_norm)) {
            if (static_cast<int>(m_dF.size()) >= m_cfg.depth) {
                m_dX.pop_front(); m_dF.pop_front();
                if (has_slaved && !m_dSX.empty()) { m_dSX.pop_front(); m_dSF.pop_front(); }
            }
            m_dX.push_back(std::move(dx));
            m_dF.push_back(std::move(df));
            if (has_slaved) {
                m_dSX.push_back(std::move(dsx));
                m_dSF.push_back(std::move(dsf));
            }
        }

        const int m = static_cast<int>(m_dF.size());
        if (m == 0) {
            return g_k;
        }

        // Assemble tiny symmetric m x m Gram matrix A = dF^T dF and rhs b = dF^T f_k
        Eigen::MatrixXd A(m, m);
        Eigen::VectorXd b(m);
        double trace_A = 0.0;
        for (int i = 0; i < m; ++i) {
            b(i) = m_dF[i].dot(f_k);
            for (int j = i; j < m; ++j) {
                const double val = m_dF[i].dot(m_dF[j]);
                A(i, j) = val;
                A(j, i) = val;
            }
            trace_A += A(i, i);
        }

        if (trace_A <= 1e-30 || !std::isfinite(trace_A)) {
            m_rejected_steps++;
            return g_k;
        }

        const double reg_val = std::max(m_cfg.reg, 1e-14) * (trace_A / static_cast<double>(m));
        for (int i = 0; i < m; ++i) {
            A(i, i) += reg_val;
        }

        Eigen::VectorXd gamma = A.ldlt().solve(b);
        if (!gamma.allFinite()) {
            gamma = A.colPivHouseholderQr().solve(b);
        }
        if (!gamma.allFinite()) {
            m_rejected_steps++;
            return g_k;
        }

        const double beta = std::clamp(m_cfg.beta, 1e-3, 1.0);
        Eigen::VectorXd x_aa = (beta == 1.0) ? g_k : ((1.0 - beta) * x_k + beta * g_k);
        for (int i = 0; i < m; ++i) {
            const double gi = gamma(i);
            x_aa.noalias() -= gi * m_dX[i];
            x_aa.noalias() -= (gi * beta) * m_dF[i];
        }

        // Safeguard 2: trust-region jump bound & finiteness check
        if (!x_aa.allFinite()) {
            m_rejected_steps++;
            return g_k;
        }
        const double jump = (x_aa - g_k).cwiseAbs().maxCoeff();
        if (m_cfg.max_jump > 0.0 && jump > m_cfg.max_jump) {
            m_rejected_steps++;
            return g_k;
        }

        // Extrapolate slaved fields consistently with identical gamma* weights
        if (has_slaved && static_cast<int>(m_dSX.size()) == m) {
            Eigen::VectorXd s_aa = (beta == 1.0) ? sg_k : ((1.0 - beta) * sx_k + beta * sg_k);
            for (int i = 0; i < m; ++i) {
                const double gi = gamma(i);
                s_aa.noalias() -= gi * m_dSX[i];
                s_aa.noalias() -= (gi * beta) * m_dSF[i];
            }
            if (s_aa.allFinite()) {
                s_out = std::move(s_aa);
            }
        }

        m_accepted_steps++;
        return x_aa;
    }
};
