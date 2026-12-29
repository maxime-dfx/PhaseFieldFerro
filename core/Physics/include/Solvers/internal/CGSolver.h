#pragma once
//
// CGSolver.h
// ------------
// Implementations ISolver de la famille des solveurs iteratifs :
// - OpenMPDiagonalCGSolver : CG preconditionne diagonal zero-copie parallelise
//   OpenMP (exploite la symetrie K = K^T du stockage CSC/CSR complet d'Eigen).
// - CGSolver / BiCGSTABSolver : solveurs iteratifs Eigen (pour ICHOL, ILUT, BiCGSTAB).

#include "Physics/include/Solvers/ISolver.h"
#include "Utils/include/Profiling.h"
#include <Eigen/IterativeLinearSolvers>
#include <algorithm>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

template <typename ModuleTag>
class OpenMPDiagonalCGSolver : public ISolver {
private:
    double m_tol;
    int m_max_iter;
    bool m_failed = false;
    int m_iters = 0;
    double m_error = 0.0;

    const Eigen::SparseMatrix<double>* m_mat = nullptr;
    std::vector<long> m_diag_idx;
    Eigen::VectorXd m_inv_diag;

    // Pre-allocated scratch buffers (zero heap allocations per solve)
    Eigen::VectorXd m_x;
    Eigen::VectorXd m_r;
    Eigen::VectorXd m_z;
    Eigen::VectorXd m_p;
    Eigen::VectorXd m_Ap;

public:
    OpenMPDiagonalCGSolver(double tol, int max_iter)
        : m_tol(tol), m_max_iter(max_iter) {}

    void analyze_pattern(Eigen::SparseMatrix<double>& mat) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveCompute, ModuleTag::Color);
        m_mat = &mat;
        const int n = static_cast<int>(mat.rows());
        m_diag_idx.assign(n, -1);
        const int* outer = mat.outerIndexPtr();
        const int* inner = mat.innerIndexPtr();

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            const int start = outer[i];
            const int end = outer[i + 1];
            const int* it = std::lower_bound(inner + start, inner + end, i);
            if (it != inner + end && *it == i) {
                m_diag_idx[i] = static_cast<long>(it - inner);
            }
        }

        m_inv_diag.resize(n);
        m_x.resize(n);
        m_r.resize(n);
        m_z.resize(n);
        m_p.resize(n);
        m_Ap.resize(n);
        m_failed = false;
    }

    void factorize(Eigen::SparseMatrix<double>& mat) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveCompute, ModuleTag::Color);
        m_mat = &mat;
        const int n = static_cast<int>(mat.rows());
        if (static_cast<int>(m_diag_idx.size()) != n) {
            analyze_pattern(mat);
        }

        const double* vals = mat.valuePtr();
        double* inv_d = m_inv_diag.data();

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            const long idx = m_diag_idx[i];
            const double d = (idx >= 0) ? vals[idx] : 1.0;
            inv_d[i] = (std::abs(d) > 1e-30) ? (1.0 / d) : 1.0;
        }
        m_failed = false;
    }

    Eigen::VectorXd solve(const Eigen::VectorXd& rhs, const Eigen::VectorXd& guess) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveApply, ModuleTag::Color);
        if (!m_mat || m_mat->rows() != rhs.size()) {
            m_failed = true;
            return Eigen::VectorXd::Zero(rhs.size());
        }

        const int n = static_cast<int>(rhs.size());
        const int* outer = m_mat->outerIndexPtr();
        const int* inner = m_mat->innerIndexPtr();
        const double* vals = m_mat->valuePtr();
        const double* b = rhs.data();
        const double* inv_d = m_inv_diag.data();

        double* x = m_x.data();
        double* r = m_r.data();
        double* z = m_z.data();
        double* p = m_p.data();
        double* Ap = m_Ap.data();

        const double* g = (guess.size() == n) ? guess.data() : nullptr;

        double b_norm2 = 0.0;
        double r_norm2 = 0.0;
        double rz_old = 0.0;
        double pAp = 0.0;
        double rz_new = 0.0;
        double alpha = 0.0;
        double beta = 0.0;
        double tol2 = 0.0;
        bool done = false;
        int it_done = 0;

        // Single OpenMP parallel region across all CG iterations to eliminate
        // repeated thread-team fork/join overhead on 40k-80k DOF systems.
        #pragma omp parallel
        {
            // 1. Copy initial guess and compute ||b||^2
            #pragma omp for schedule(static) reduction(+:b_norm2)
            for (int i = 0; i < n; ++i) {
                x[i] = g ? g[i] : 0.0;
                b_norm2 += b[i] * b[i];
            }

            #pragma omp single
            {
                if (b_norm2 == 0.0) {
                    done = true;
                    it_done = 0;
                    m_error = 0.0;
                } else {
                    tol2 = m_tol * m_tol * b_norm2;
                }
            }

            if (done) {
                #pragma omp for schedule(static)
                for (int i = 0; i < n; ++i) x[i] = 0.0;
            } else {
                // 2. Initial residual r = b - A*x (symmetric K => ColMajor = RowMajor CSR),
                //    preconditioned z = M^{-1} r, p = z, and initial norms.
                #pragma omp for schedule(static) reduction(+:r_norm2, rz_old)
                for (int i = 0; i < n; ++i) {
                    double sum = 0.0;
                    const int start = outer[i];
                    const int end = outer[i + 1];
                    for (int k = start; k < end; ++k) {
                        sum += vals[k] * x[inner[k]];
                    }
                    const double ri = b[i] - sum;
                    const double zi = inv_d[i] * ri;
                    r[i] = ri;
                    z[i] = zi;
                    p[i] = zi;
                    r_norm2 += ri * ri;
                    rz_old += ri * zi;
                }

                #pragma omp single
                {
                    if (r_norm2 <= tol2) {
                        done = true;
                        it_done = 0;
                        m_error = std::sqrt(r_norm2 / b_norm2);
                    }
                }

                for (int iter = 0; iter < m_max_iter; ++iter) {
                    if (done) break;

                    #pragma omp single
                    {
                        pAp = 0.0;
                        r_norm2 = 0.0;
                        rz_new = 0.0;
                    }

                    // Ap = A * p and pAp = p . Ap
                    #pragma omp for schedule(static) reduction(+:pAp)
                    for (int i = 0; i < n; ++i) {
                        double sum = 0.0;
                        const int start = outer[i];
                        const int end = outer[i + 1];
                        for (int k = start; k < end; ++k) {
                            sum += vals[k] * p[inner[k]];
                        }
                        Ap[i] = sum;
                        pAp += p[i] * sum;
                    }

                    #pragma omp single
                    {
                        if (pAp <= 1e-30 || !std::isfinite(pAp)) {
                            done = true;
                            it_done = iter + 1;
                        } else {
                            alpha = rz_old / pAp;
                        }
                    }
                    if (done) break;

                    // x += alpha*p, r -= alpha*Ap, z = M^{-1}*r, norms
                    #pragma omp for schedule(static) reduction(+:r_norm2, rz_new)
                    for (int i = 0; i < n; ++i) {
                        x[i] += alpha * p[i];
                        const double ri = r[i] - alpha * Ap[i];
                        const double zi = inv_d[i] * ri;
                        r[i] = ri;
                        z[i] = zi;
                        r_norm2 += ri * ri;
                        rz_new += ri * zi;
                    }

                    #pragma omp single
                    {
                        it_done = iter + 1;
                        if (r_norm2 <= tol2 || !std::isfinite(r_norm2)) {
                            done = true;
                            m_error = std::sqrt(r_norm2 / b_norm2);
                        } else {
                            beta = (std::abs(rz_old) > 1e-30) ? (rz_new / rz_old) : 0.0;
                            rz_old = rz_new;
                        }
                    }
                    if (done) break;

                    // p = z + beta * p
                    #pragma omp for schedule(static)
                    for (int i = 0; i < n; ++i) {
                        p[i] = z[i] + beta * p[i];
                    }
                }
            }
        }

        m_iters = it_done;
        if (!done) {
            m_error = (b_norm2 > 0.0) ? std::sqrt(r_norm2 / b_norm2) : 0.0;
        }
        m_failed = (!std::isfinite(m_error) || (m_error > m_tol && m_iters >= m_max_iter));
        return m_x;
    }

    bool has_failed() const override { return m_failed; }
    int iterations() const override { return m_iters; }
    double error() const override { return m_error; }
};

template <typename PreconditionerType, typename ModuleTag>
class CGSolver : public ISolver {
private:
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower|Eigen::Upper, PreconditionerType> m_cg;
    bool m_failed = false;

public:
    CGSolver(double tol, int max_iter) {
        m_cg.setTolerance(tol);
        m_cg.setMaxIterations(max_iter);
    }

    void analyze_pattern(Eigen::SparseMatrix<double>& mat) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveCompute, ModuleTag::Color);
        m_cg.analyzePattern(mat);
        m_failed = (m_cg.info() != Eigen::Success);
    }

    void factorize(Eigen::SparseMatrix<double>& mat) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveCompute, ModuleTag::Color);
        m_cg.factorize(mat);
        m_failed = (m_cg.info() != Eigen::Success);
    }

    Eigen::VectorXd solve(const Eigen::VectorXd& rhs, const Eigen::VectorXd& guess) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveApply, ModuleTag::Color);
        Eigen::VectorXd res = m_cg.solveWithGuess(rhs, guess);
        m_failed = (m_cg.info() != Eigen::Success);
        return res;
    }

    bool has_failed() const override { return m_failed; }
    int iterations() const override { return m_cg.iterations(); }
    double error() const override { return m_cg.error(); }
};

template <typename PreconditionerType, typename ModuleTag>
class BiCGSTABSolver : public ISolver {
private:
    Eigen::BiCGSTAB<Eigen::SparseMatrix<double>, PreconditionerType> m_bicgstab;
    bool m_failed = false;
public:
    BiCGSTABSolver(double tol, int max_iter) {
        m_bicgstab.setTolerance(tol);
        m_bicgstab.setMaxIterations(max_iter);
    }
    void analyze_pattern(Eigen::SparseMatrix<double>& mat) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveCompute, ModuleTag::Color);
        m_bicgstab.analyzePattern(mat);
        m_failed = (m_bicgstab.info() != Eigen::Success);
    }

    void factorize(Eigen::SparseMatrix<double>& mat) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveCompute, ModuleTag::Color);
        m_bicgstab.factorize(mat);
        m_failed = (m_bicgstab.info() != Eigen::Success);
    }
    Eigen::VectorXd solve(const Eigen::VectorXd& rhs, const Eigen::VectorXd& guess) override {
        PROFILE_ZONE_NC(ModuleTag::ZoneSolveApply, ModuleTag::Color);
        Eigen::VectorXd res = m_bicgstab.solveWithGuess(rhs, guess);
        m_failed = (m_bicgstab.info() != Eigen::Success);
        return res;
    }
    bool has_failed() const override { return m_failed; }
    int iterations() const override { return m_bicgstab.iterations(); }
    double error() const override { return m_bicgstab.error(); }
};
