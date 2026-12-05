// =============================================================================
// Krylov solver with block preconditioners for the coupled slab systems of the variational
// time discretisations cGP(k) / dG(k) (q levels per slab), used by
// TimeNavierStokes_Variational (vtnse_slab_solver fgmres).
//
// Slab system (q blocks of size Nn, one per level i = 1..q):
//   sum_j [alpha_ij M(U^.) ](velocity columns) + tau/2 [S(U^i) incl. the cGP term of the
//   node t_n with the extrapolated pressure] ...
// With M and S frozen (M_bar, S_bar: one node, one Picard iterate) the slab matrix is
//   A_bar = D (x) M_bar' + h I (x) S_bar_u + h E (x) S_bar_p,
// D = alpha[1..q][1..q] (q x q), h = tau/2, M_bar' the mass matrix with its velocity
// columns only, S_bar_u / S_bar_p the velocity / pressure columns of S_bar, and
// E = I (dG) resp. E_ij = delta_ij + betaF_i psi_j(-1) (cGP: the pressure of the node t_n
// extrapolated from P_{k-1}). With the pressure variables P~ = (E (x) I) P,
//   A_bar = (D (x) M_bar' + I (x) h S_bar) in (U, P~),
// and with D = V Lambda V^{-1} this decouples into q single-level problems
//   (lambda_l M_bar' + h S_bar) y_l = sum_i (V^{-1})_li r_i,   Y_i = sum_l V_il y_l
// (Butcher 1976 for implicit Runge-Kutta methods; for dG in time: Richter, Springer,
// Vexler 2013). The eigenvalues of D come in complex pairs (lambda = a +- ib, a > 0). A pair
// is solved
//   - presb: by the PRESB preconditioner of the real form [[A, -B], [B, A]] (A = a M' + h S,
//     B = b M', b > 0): P = [[A, -B], [B, A + 2B]], two solves with the real single-level
//     matrix A + B = (a + b) M' + h S per application (Axelsson, Neytcheva and co-authors);
//     exact only for B = 0, the spectrum of P^{-1}[[A,-B],[B,A]] lies in [1/2, 1] for
//     symmetric positive semi-definite A, B (not the case here: convection, saddle point),
//   - complex: by a complex LU (UMFPACK, exact for the frozen matrices).
// Unit rows (Dirichlet, fixed pressure) stay unit rows in every single-level matrix.
// Alternative 'lu': the LU of the whole slab matrix of one Picard iteration, frozen.
//
// The preconditioner is built from the matrices of one Picard iteration and reused over the
// following iterations and slabs (the caller decides when to rebuild); the outer FGMRES
// (right preconditioning) solves the current slab matrix.
// =============================================================================
#ifndef SLABKRYLOV_H
#define SLABKRYLOV_H

#include "SpaceTimeAFC.h"

#include <complex>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace SlabKrylov
{
using Csr = SpaceTimeAFC::Csr;
using cplx = std::complex<double>;

/// complex sparse LU (UMFPACK, zi interface) of Ar + i Ai (same sparsity pattern)
class ComplexSparseLU
{
  public:
    ComplexSparseLU(const Csr& Ar, const std::vector<double>& ai);
    ~ComplexSparseLU();
    ComplexSparseLU(const ComplexSparseLU&) = delete;
    ComplexSparseLU& operator=(const ComplexSparseLU&) = delete;
    bool ok() const { return status_ok; }
    bool solve(const double* br, const double* bi, double* xr, double* xi) const;
  private:
    Csr At;
    std::vector<double> Az;
    void* symbolic = nullptr;
    void* numeric = nullptr;
    bool status_ok = false;
};

/// eigenvalues and eigenvectors of a small real matrix (n <= 6) with distinct eigenvalues;
/// V(:, l) the eigenvector of lam[l]; complex pairs adjacent with V(:, l+1) = conj(V(:, l)),
/// the member with positive imaginary part first. Returns false if the eigenvalues are not
/// well separated or V is ill conditioned.
bool eigen(int n, const std::vector<double>& D, std::vector<cplx>& lam,
           std::vector<cplx>& V, std::vector<cplx>& Vinv);

/// restarted FGMRES (right preconditioning) for A x = b, x the start value on entry.
/// Stops when ||b - A x|| <= abs_tol; returns the iterations, *res the final residual norm,
/// *converged.
/// y = A x (A given as an operator, e.g. matrix-free)
using Operator = std::function<void(const double*, double*)>;
int fgmres(const Operator& A, const std::vector<double>& b, std::vector<double>& x,
           const Operator& prec, double abs_tol, int restart, int maxit, double* res,
           bool* converged);

/// the preconditioner of the slab system
class Preconditioner
{
  public:
    virtual ~Preconditioner() = default;
    /// z = P^{-1} r (vectors of length q Nn)
    virtual void apply(const double* r, double* z) const = 0;
    /// number of sparse factorisations and their sizes (rows), for the statistics
    virtual std::string describe() const = 0;
};

/// LU of the whole slab matrix
std::unique_ptr<Preconditioner> make_lu(const Csr& A);

/// the decoupled (Kronecker) preconditioner described above
/// q, Nn, n_vel (velocity unknowns 2 n_u: columns < n_vel are velocity columns),
/// D (q x q, row major), E (q x q), h, M (frozen mass matrix, Nn x Nn), S (frozen steady
/// matrix, Nn x Nn), unit[r] (row r is a unit row in every level), complex_pairs "presb"
/// or "complex"
std::unique_ptr<Preconditioner> make_kron(int q, size_t Nn, size_t n_vel,
                                          const std::vector<double>& D,
                                          const std::vector<double>& E, double h,
                                          const Csr& M, const Csr& S,
                                          const std::vector<char>& unit,
                                          const std::string& complex_pairs);
} // namespace SlabKrylov

#endif // SLABKRYLOV_H
