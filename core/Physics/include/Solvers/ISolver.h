#pragma once

#include <Eigen/Core>
#include <Eigen/Sparse>

// =====================================================================
//  ISolver : Interface abstraite pour les solveurs lineaires
// =====================================================================
class ISolver {
public:
    virtual ~ISolver() = default;
    virtual void analyze_pattern(Eigen::SparseMatrix<double>& mat) = 0;
    virtual void factorize(Eigen::SparseMatrix<double>& mat) = 0;
    virtual Eigen::VectorXd solve(const Eigen::VectorXd& rhs, const Eigen::VectorXd& guess) = 0;
    virtual bool has_failed() const = 0;
    virtual int iterations() const = 0;
    virtual double error() const = 0;
};
