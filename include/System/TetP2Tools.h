// =============================================================================
// Tools for P1 / P2 finite element functions on tetrahedral meshes (3D only), used by the
// space-time adaptive loop in 3D (VariationalAdaptiveTimeLoop with adaptive_mesh: true):
//
//   TetP2::Mesh       geometry of the cells (vertex coordinates, diameter, volume), the global
//                     dofs of each cell at the 4 vertices and (P2) the 6 edge midpoints, matched by
//                     position (independent of the local numbering of the FE space), and the
//                     face neighbours; evaluation of u_h, grad u_h and (P2: constant per cell)
//                     Laplace u_h from the barycentric coordinates;
//   TetP2::Locator    point location by a bucket grid (for the transfer of u_h to a new mesh and
//                     for sampling u_h on a regular grid);
//   TetSUPGEstimator  residual a posteriori estimator in the SUPG norm of John & Novo (as
//                     CDErrorEstimator<2>, estimator_type 5) for the steady problem
//                     -eps Lap u + b.grad u + c u = f - d_h solved by u_h(t) (d_h the discrete time
//                     derivative, de Frutos, Garcia-Archilla, John, Novo, CMAME 273 (2014)):
//                       eta_K^2 = w_K ||R_K||_K^2 + sum_F w_F ||[eps grad u_h . n]||_F^2 / 2
//                               + sum_{F Neumann} w_F ||eps grad u_h . n||_F^2,
//                       w_K = min{h_K^2 / eps (or 1 / mu_0), 24 delta_K} + 24 delta_K,
//                       w_F = min{h_F / eps (or 1 / sqrt(mu_0 eps)), 24 / ||b||_inf},
//                     R_K = f - d_h + eps Lap u_h - b.grad u_h - c u_h (cell integrals with the
//                     centroids of 64 congruent subtetrahedra, the face jumps with the 3-point
//                     edge-midpoint rule, exact for P1 gradients).
// =============================================================================
#ifndef TETP2TOOLS_H
#define TETP2TOOLS_H

#ifdef __3D__

#include "Constants.h"
#include "ErrorEstimator.h"
#include "FESpace3D.h"

#include <array>
#include <functional>
#include <vector>

namespace TetP2
{
struct Mesh
{
  int order = 2;      ///< 1 or 2
  int n_cells = 0;
  std::vector<std::array<double, 12>> X;   ///< vertex coordinates (x0 y0 z0 x1 ...)
  std::vector<std::array<double, 9>> G;    ///< gradients of lambda_1..3 (rows)
  std::vector<std::array<int, 10>> dof;    ///< global dofs: vertices 0-3, edges 01 02 03 12 13 23
  std::vector<std::array<int, 4>> nb;      ///< neighbour across the face opposite vertex f, -1
  std::vector<double> h, vol, edge_mean;   ///< diameter, volume, mean edge length
  /// from a P1 or P2 space on a tetrahedral collection (throws otherwise)
  void build(const TFESpace3D& space);
  /// barycentric coordinates of x in cell c
  void lambda(int c, const double* x, double* l) const;
  /// u_h(x), grad u_h(x) (g may be null) at the barycentric coordinates l
  double eval(int c, const double* l, const double* u, double* g = nullptr) const;
  /// Laplace u_h in cell c (P2: constant; P1: 0)
  double laplace(int c, const double* u) const;
  /// gradient of lambda_k (k = 0..3)
  void grad_lambda(int c, int k, double* g) const;
};

class Locator
{
  public:
    explicit Locator(const Mesh& m);
    /// cell containing x (barycentric coordinates in l), -1 if none within a tolerance; points
    /// slightly outside (rounding) are assigned to the cell with the largest min lambda
    int find(const double* x, double* l) const;
  private:
    const Mesh& mesh;
    int nb = 1;
    double lo[3], hi[3];
    std::vector<std::vector<int>> bucket;
    int index(const double* x, int* ijk) const;
};
/// errors of u_h against exact (values u, u_x, u_y, u_z) at the current time:
/// {L2, |.|_1 (gradient of exact away from its jumps), SUPG norm
///  (eps |e|_1^2 + c ||e||^2 + sum_K delta_K ||b . grad e||_K^2)^(1/2), streamline part
///  (sum_K delta_K ||b . grad e||_K^2)^(1/2)}; 64 points per cell, 512 on cells where the exact
/// solution is not constant at the 64 points and jumps (cut cells)
std::array<double, 4> error_norms(const Mesh& m, const std::vector<double>& u,
                                  DoubleFunct3D* exact, const CoeffFct3D& coeffs);
} // namespace TetP2

class TetSUPGEstimator : public ErrorEstimator<3>
{
  public:
    explicit TetSUPGEstimator(const ParameterDatabase& db) : ErrorEstimator<3>(db) {}
    void info() override;
    /// eta_K for u_h with the discrete time derivative d at the current time (coefficients of
    /// the example at TDatabase::TimeDB->CURRENTTIME); neumann(x) true on Neumann faces
    void estimate(const TetP2::Mesh& m, const std::vector<double>& u,
                  const std::vector<double>& d, const CoeffFct3D& coeffs,
                  const std::function<bool(const double*)>& neumann);
};

#endif // __3D__
#endif // TETP2TOOLS_H
