#pragma once

#include "cfd/linear_algebra/LinearSolveResult.hpp"
#include "cfd/mesh/Types.hpp"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCore>

#include <memory>
#include <span>

namespace cfd
{

class ScalarLinearSystem;
class EigenSparseMatrixPattern;

/// Runtime controls for the Eigen conjugate-gradient backend.
struct ConjugateGradientOptions
{
    double relative_tolerance{1.0e-10};
    Index maximum_iterations{1000};
};

/// Eigen conjugate-gradient solver for symmetric positive-definite systems.
///
/// `compute_matrix()` copies the finite-volume coefficients into Eigen sparse
/// storage and prepares a diagonal preconditioner. Repeated `solve()` calls
/// reuse both objects and use the supplied solution as the initial guess.
///
/// @note The Mesh associated with the cached pattern is not owned and must
///       remain alive, unmoved and unreplaced until that pattern is released.
class EigenConjugateGradientSolver
{
  public:
    explicit EigenConjugateGradientSolver(ConjugateGradientOptions options = {});

    /// Shares an immutable pattern; numerical storage and preconditioner remain private.
    /// @throws std::invalid_argument If the pattern is null or options are invalid.
    EigenConjugateGradientSolver(std::shared_ptr<const EigenSparseMatrixPattern> pattern,
                                 ConjugateGradientOptions options);

    EigenConjugateGradientSolver(const EigenConjugateGradientSolver &) = delete;
    EigenConjugateGradientSolver &operator=(const EigenConjugateGradientSolver &) = delete;
    EigenConjugateGradientSolver(EigenConjugateGradientSolver &&) = delete;
    EigenConjugateGradientSolver &operator=(EigenConjugateGradientSolver &&) = delete;

    ~EigenConjugateGradientSolver() = default;

    /// Updates coefficients and prepares a matrix for subsequent solves.
    ///
    /// Reuses compressed storage for an unchanged Mesh, retaining explicit zeros.
    /// A failed preparation invalidates the previous preparation.
    /// Without an explicit shared pattern, another Mesh rebuilds the pattern.
    ///
    /// Directed off-diagonal coefficients are copied without symmetrization.
    /// The caller is responsible for satisfying the symmetric
    /// positive-definite precondition of conjugate gradient.
    ///
    /// @throws std::invalid_argument If a matrix coefficient is non-finite or
    ///         the matrix cardinality is unsupported by Eigen, or the system
    ///         does not match an explicitly shared pattern.
    /// @throws std::runtime_error If Eigen cannot prepare the matrix.
    void compute_matrix(const ScalarLinearSystem &system);

    /// Solves the prepared system using `solution` as the initial guess.
    ///
    /// Non-convergence within the configured iteration limit is reported by a
    /// result with `converged == false`. Success also requires a finite solution
    /// whose explicit relative L2 residual does not exceed `relative_tolerance`.
    /// Eigen targets a tighter internal tolerance where representable, leaving
    /// roundoff headroom. The explicit check uses the requested public tolerance.
    /// An exactly zero RHS returns the zero solution with zero iterations.
    ///
    /// On numerical failure after Eigen starts, solution can contain a trial.
    /// Only a returned success certifies its explicit residual.
    /// @throws std::logic_error If `compute_matrix()` has not succeeded.
    /// @throws std::invalid_argument If cardinalities differ, spans overlap,
    ///         or an input value is non-finite.
    /// @throws std::runtime_error If Eigen reports a numerical or input error,
    ///         or the solution or explicit residual is non-finite/unrepresentable.
    [[nodiscard]]
    LinearSolveResult solve(std::span<const double> rhs, std::span<double> solution);

  private:
    using SparseMatrix = Eigen::SparseMatrix<double>;
    using Solver =
        Eigen::ConjugateGradient<SparseMatrix, Eigen::Lower | Eigen::Upper, Eigen::DiagonalPreconditioner<double>>;

    ConjugateGradientOptions options_;
    std::shared_ptr<const EigenSparseMatrixPattern> pattern_;
    bool fixed_pattern_{};
    SparseMatrix matrix_;
    Eigen::VectorXd residual_workspace_;
    Solver solver_;
    Index matrix_size_{};
    bool matrix_is_prepared_{};
};

} // namespace cfd
