// =============================================================================
// Numerical check of the assumptions on the auxiliary problem behind the error
// estimator of the adaptive SUPG/PSPG/grad-div method for the time-dependent
// Navier-Stokes equations (TimeNavierStokesSPG).
//
// The fully discrete solution (U, P) at t^{n+1} is the stabilized solution of
// the steady Oseen problem
//   -nu Lap ut + (U.grad) ut + grad pt = f - Ud,   div ut = 0,   ut = g on the boundary,
// with the discrete time derivative Ud. Its solution (ut, pt) is not known. It is
// approximated by (ur, pr), the stabilized solution of the same problem in the
// Taylor-Hood pair P_{k+m}/P_{k+m-1}, on the same mesh or on a mesh with r
// additional uniform refinements (uniform meshes only). U, P and Ud belong to
// these spaces (m >= 1, for equal order pairs too), so the data of the problem
// are not perturbed. With e = (ur - U, pr - P) and d = (u - ur, p - pr) and the
// norm ||.||_spg of the estimator (delta_K, mu_K of the computation), it writes
//   aux        ||e||_spg                         error which the estimator bounds
//   aux_grad, aux_div, aux_supg                  its parts
//   conv       ((div U) e_u, e_u)
//   H0         2 conv/||e||^2_spg                condition (H0): |H0| <= 1; the proof
//                                                of the coercivity uses only H0 <= 1
//   kappa      ||div U||/(4 pi nu)               condition (H0') on the unit square
//   neglected  ||d||_spg                         only with a known solution (else -1)
//   error      ||(u - U, p - P)||_spg            only with a known solution (else -1)
//   eta        the estimator
//
// The hypotheses (H1)-(H5) of the upper bound are checked with eta_u = ur - I ur,
// eta_p = pr - I pr for two operators I into the spaces of the computation:
//   qi_   quasi-interpolant: L2 projection onto P_k(K) on every cell, averaged at
//         the nodes, Dirichlet nodes from U. It reproduces discrete functions
//         and is H1-stable, as the proof requires.
//   ni_   nodal interpolation, for comparison (not H1-stable).
// With E = ||e||_spg, h, gamma_h, alpha as in the estimator, the columns are
//   H1  sum delta_K^-1 ||eta_u||_K^2/E^2                               <= 2
//   H2  sum delta_K^alpha ||grad eta_u||_K^2/E^2                       <= 2
//   H3  sum_F ||U||^2_{L^inf(F)} ||eta_u||_F^2/E^2                     <= 2
//   H4  sum delta_K ||(U.grad) eta_u + grad eta_p||_K^2/E^2            <= 2
//   H5  ||eta_p||/(gamma_h^1/2 ||eta_u||)                              <= 2
//   H15 ||eta_p||^2/(gamma_h max delta_K E^2), the only way in which (H5)
//       enters the proof (with (H1))                                  <= 8
//   Th1 16 sum delta_K nu^2 h_K^-2 ||grad eta_u||_K^2/E^2   Theta_h^2/E^2 is
//   Th2 16 sum delta_K nu^2 ||Lap eta_u||_K^2/E^2           C_inv^2 Th1 + Th2
// (Lap eta_u cell by cell of the reference mesh),
//   H2d sum mu_K ||div eta_u||_K^2/E^2, weaker than (H2) and sufficient if the
//       weight mu_K^2/delta_K^alpha of eta_mu is replaced by mu_K
//   T1 ... T5   the terms of the residual identity divided by E^2. T3 contains
//       the interior facets and the Neumann facets, there with the residual
//       r_F = g - (nu grad U - P I) n and the weight one as in the estimator.
//   M1 ... M5   |T_i|/(W_i + E^2/40), W_i with the weights of the estimator
//       (C = 1). M_i <= 1 is all that the proof needs of (H1)-(H5) for lambda = 1.
// and at the end
//   repro  ||U - I U||/||U|| for qi, must be round-off
//   Aee    A(e, e)/E^2, equal to T1 + ... + T5 for the exact auxiliary solution
//          if the Dirichlet data belong to the velocity space (e_u = 0 on this
//          part of the boundary). Then the difference measures the error of the
//          reference solution. For other data, T1 + ... + T5 - Aee contains also
//          -int_{Dirichlet facets} ((nu grad e_u - e_p I) n).e_u / E^2.
//
// Self-test: with tnse_aux_check_order_increment 0, no additional refinement and
// the parameters of the computation, (ur, pr) = (U, P) up to the tolerance of
// the Picard iteration, i.e. aux ~ 0.
// =============================================================================
#ifndef AUXILIARYPROBLEMCHECK_H
#define AUXILIARYPROBLEMCHECK_H

#include "BlockVector.h"
#include "Domain.h"
#include "Example_NSE2D.h"
#include "FEVectFunct2D.h"
#include "NavierStokes.h"
#include "ParameterDatabase.h"
#include <functional>
#include <string>
#include <vector>

class AuxiliaryProblemCheck
{
  public:
    static ParameterDatabase default_aux_check_database();

    /// @brief assembles the SUPG/PSPG mass matrix for the current velocity of a
    /// system (TimeNavierStokesSPG::assemble_mass)
    using MassAssembler = std::function<void(NavierStokes<2>&, BlockFEMatrix&,
                                             const ParameterDatabase&)>;

    AuxiliaryProblemCheck(const TDomain& domain, const ParameterDatabase& db,
                          MassAssembler assemble_mass);

    /// @brief true if the check is switched on and due (every n-th call)
    bool is_due();

    /// @brief solve the reference problem and write one line
    void check(double t, const Example_NSE2D& example, const TFEVectFunct2D& u,
               const TFEFunction2D& p, const TFEVectFunct2D& ud, double eta);

  protected:
    const TDomain& domain;
    ParameterDatabase db, fine_db; // reference problem, its mesh
    MassAssembler assemble_mass;
    size_t every;
    int order_increment, n_refinements;
    double param_delta0;

    /// @brief the quasi-interpolant into the space of 'coarse' of the function
    /// 'f' on the reference mesh. Dirichlet entries of 'coarse' are kept.
    static void quasi_interpolate(const TFEFunction2D& f, TFEFunction2D& coarse,
                                  const std::vector<int>& parent);
    std::string file_name;
};

#endif // AUXILIARYPROBLEMCHECK_H
