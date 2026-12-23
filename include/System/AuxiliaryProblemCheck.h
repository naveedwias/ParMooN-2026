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
    std::string file_name;
};

#endif // AUXILIARYPROBLEMCHECK_H
