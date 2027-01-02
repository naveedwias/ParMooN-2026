// =============================================================================
// Solvers for the slab systems of cGP(k) / dG(k) (TimeConvectionDiffusion_VariationalSUPG):
// the q x q block system restricted to the free dofs,
//   block (i, j) = sum of terms c * C (C a free x free sparse matrix),
// e.g. alpha_ij M + delta_ij tau/2 A for time-independent coefficients.
//
//   Direct     the assembled block matrix, UMFPACK (SpaceTimeAFC::SparseLU);
//   BlockGMRES right-preconditioned restarted GMRES on the block operator (matrix free: the
//              terms are applied one by one, no block matrix is stored) with a block
//              Gauss-Seidel preconditioner, the diagonal blocks approximated by ILU(0)
//              (lower block triangle, forward substitution). For 3D Q2 meshes, where the
//              sparse LU of the block matrix does not fit into memory.
// =============================================================================
#ifndef VARIATIONALSLABSOLVER_H
#define VARIATIONALSLABSOLVER_H

#include "SpaceTimeAFC.h"

#include <memory>
#include <vector>

namespace VariationalSlab
{
class Solver
{
  public:
    virtual ~Solver() = default;
    /// x = B^{-1} b (x: initial guess for iterative solvers); false if the solve failed
    virtual bool solve(const double* b, double* x) = 0;
    /// iterations of the last solve (0 for the direct solver)
    int last_iterations = 0;
    /// final relative residual of the last solve (0 for the direct solver)
    double last_residual = 0.0;
};

class Direct : public Solver
{
  public:
    explicit Direct(const SpaceTimeAFC::Csr& B) : lu(B) {}
    bool ok() const { return lu.ok(); }
    bool solve(const double* b, double* x) override { return lu.solve(b, x); }
  private:
    SpaceTimeAFC::SparseLU lu;
};

/// incomplete LU factorisation without fill-in (columns of each row sorted)
class ILU0
{
  public:
    explicit ILU0(const SpaceTimeAFC::Csr& A);
    /// z = (LU)^{-1} r
    void apply(const double* r, double* z) const;
  private:
    SpaceTimeAFC::Csr LU;
    std::vector<int> dpos;   ///< position of the diagonal entry of each row
};

class BlockGMRES : public Solver
{
  public:
    struct Term
    {
      int i, j;                                   ///< block row, block column (0-based)
      std::shared_ptr<const SpaceTimeAFC::Csr> C;  ///< n x n
      double c;
    };
    /// q blocks of size n; diag_blocks[i] the assembled diagonal block (i, i) for ILU(0)
    BlockGMRES(int q, int n, std::vector<Term> terms,
               const std::vector<SpaceTimeAFC::Csr>& diag_blocks, double rel_tol,
               int restart, int max_iter);
    bool solve(const double* b, double* x) override;
  private:
    int q, n;
    std::vector<Term> terms;
    std::vector<ILU0> ilu;
    double tol;
    int restart, max_iter;
    void apply(const double* x, double* y) const;           ///< y = B x
    void precondition(const double* r, double* z) const;    ///< z ~ B^{-1} r
};
} // namespace VariationalSlab

#endif // VARIATIONALSLABSOLVER_H
