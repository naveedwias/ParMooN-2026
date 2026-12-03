// =============================================================================
// SUPG in space with the variational time discretisations cGP(k) / dG(k)
// (Ahmed & Matthies, J. Sci. Comput. 67 (2016)) for the time-dependent
// convection-diffusion-reaction equation, 2D, on the finest grid of a domain:
//
//   M_s u' + A_s u = f_s,   M_s = (u, v) + (u, delta b.grad v)_h,
//   A_s = a_SUPG, f_s = (f, v) + (f, delta b.grad v)_h,
//
// assembled as in TimeConvectionDiffusionTR (time-independent delta_K). On a slab
// (t, t + tau] the q nodal vectors U^1..U^q solve
//   sum_j alpha_ij M_s U^j + tau/2 A_s U^i = tau/2 F_i + tau/2 betaF_i (F_0 - A_s U^0)
// (one linear block system, UMFPACK; the matrix is factorised once per step
// length and mesh). This is the (k+1)-point Gauss-Lobatto (cGP) / right Radau (dG)
// quadrature of the variational form; the term -tau/2 betaF_i A_s U^0 is missing in
// eq. (8) of Ahmed & John, CMAME 285 (2015), which without it is inconsistent
// (sum_j alpha_ij = 0, so a steady state solves it only if betaF_i = 0; cGP(1) would not
// be Crank-Nicolson). M_s, A_s are assembled once at time_start: the convection field
// and delta_K must not depend on t (the right-hand side may). For b = b(t) the quadrature
// gives sum_j [phi_j'(s_i) C(t_i) + beta_i phi_j'(-1) C(t_0)] U^j for the SUPG mass part
// (cGP; dG: beta_i phi_j(-1) C(t_n) in place of beta_i phi_j'(-1) C(t_0)), not alpha_ij C(t_j)
// as written in that paper.
//
// Time error indicator (post-processing, Ahmed & Matthies, Sect. 5, Theorem 5):
//   Pi u = u_h + a zeta,  zeta(t) = tau/2 zhat(s),
//   cGP: a = M_s^{-1} (F(t+tau) - A_s U^q - M_s u_h'(t+tau)) (residual at the
//        end of the slab), dG: a = (U^0 - u_h(t^+)) / (tau/2 zhat(-1)) (the jump);
//   eta_t = || Pi u - u_h ||_{L2(Omega)}, root mean square over the slab
//         = tau/2 ||a||_{L2(Omega)} rms(zhat).
// Pi u converges one order faster than u_h (Theorem 5), so eta_t is an
// asymptotically exact estimate of the root-mean-square error in time of u_h
// for smooth solutions (to be checked numerically, see the test program).
//
// Space: the discrete time derivative d = M_s^{-1} (F_s(t) - A_s u_h(t)) (equal
// to (Pi u)'(t) at the end of a cGP slab), with which u_h(t) is the SUPG
// solution of the steady problem with the right-hand side f - d, so that the
// estimator of John & Novo (CDErrorEstimator type 5) applies as in de Frutos,
// Garcia-Archilla, John, Novo, CMAME 273 (2014).
// =============================================================================
#ifndef TIMECONVECTIONDIFFUSION_VARIATIONALSUPG_H
#define TIMECONVECTIONDIFFUSION_VARIATIONALSUPG_H

#include "AdaptiveVariationalSystem.h"
#include "Domain.h"
#include "ErrorEstimator.h"
#include "Example_CD2D.h"
#include "Example_TimeCD2D.h"
#include "FEFunction2D.h"
#include "ParameterDatabase.h"
#include "SolutionTransfer.h"
#include "SpaceTimeAFC.h"
#include "VariationalTimeScheme.h"

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

class TimeConvectionDiffusion_VariationalSUPG : public AdaptiveVariationalSystem
{
  public:
    static ParameterDatabase default_database();
    TimeConvectionDiffusion_VariationalSUPG(const TDomain& domain,
                                            const ParameterDatabase& db,
                                            const Example_TimeCD2D& example,
                                            const VariationalTimeScheme& scheme);
    /// interpolated initial condition, Dirichlet values g(t)
    void initialize(double t) override;
    /// solve the slab (t, t + tau] from the current solution (not accepted yet)
    void solve_slab(double t, double tau) override;
    /// the time indicator eta_t of the last slab
    double time_indicator() const override { return eta_t; }
    /// accept the last slab: u = U^q, time t + tau
    void accept() override;
    /// d = M_s^{-1} (F_s - A_s u) at the current time (Dirichlet rows: g'(t))
    void compute_time_derivative();
    /// John-Novo estimator with u_h and d (calls compute_time_derivative)
    void estimate(ErrorEstimator<2>& estimator) override;

    const TCollection* get_collection() const override;
    int get_n_dofs() const override { return N; }
    double get_time() const override { return t; }
    std::vector<SolutionTransfer::Snapshot> record_state() const override;
    /// u from the old mesh, Dirichlet values re-imposed
    void apply_state(const std::vector<SolutionTransfer::Snapshot>& maps, double time) override;

    /// errors at the current time: L2, H1-semi, SUPG norm (quadrature of ParMooN);
    /// min, max of u_h and the integral of u_h (P1: exact)
    std::array<double, 6> errors() const override;
    /// x y u m per vertex (P1; m = lumped mass weight, area of the patch / 3)
    void write_nodal(const std::string& file) const override;
    void copy_from(const AdaptiveVariationalSystem& old) override
    {
      if(auto* o = dynamic_cast<const TimeConvectionDiffusion_VariationalSUPG*>(&old))
        n_solves = o->n_solves;
    }
    const std::vector<double>& solution() const override { return u; }
    const int* cell_dofs(int c, int& n_local) const override
    {
      n_local = space->get_n_local_dof(c);
      return space->GetGlobalDOF(c);
    }
    const TFEFunction2D& get_function() const { return *u_fct; }

  private:
    std::shared_ptr<const TFESpace2D> space;
    const Example_TimeCD2D& example;
    Example_CD2D steady_example;
    ParameterDatabase db;
    const VariationalTimeScheme& sch;
    int N;                                      ///< dofs
    std::vector<char> isfree;
    std::unique_ptr<SpaceTimeAFC::FreeIndex> fi;
    SpaceTimeAFC::Csr M, A;                     ///< SUPG mass and stiffness (natural rows)
    std::vector<double> F_static;               ///< f_s at the start (f = 0: zero)
    bool static_rhs;
    std::vector<double> u, d;                   ///< current solution, time derivative
    std::vector<std::vector<double>> U;         ///< levels of the last slab (0..q)
    double t = 0.0, tau_last = 0.0, eta_t = 0.0;
    int n_solves = 0;   ///< slabs solved (for vtsupg_check_every), carried over by copy_from
    std::unique_ptr<TFEFunction2D> u_fct, d_fct;
    std::map<long long, std::shared_ptr<SpaceTimeAFC::SparseLU>> slab_lu;
    std::shared_ptr<SpaceTimeAFC::SparseLU> mass_lu;

    void assemble(double time, bool matrices, std::vector<double>* F);
    std::vector<double> load(double time);
    void dirichlet_values(double time, std::vector<double>& v) const;
    void dirichlet_time_derivative(double time, std::vector<double>& v) const;
    /// x = M_s^{-1} r on the free dofs (Dirichlet entries of x unchanged)
    void mass_solve(const std::vector<double>& r, std::vector<double>& x);
    double l2_norm(const std::vector<double>& v) const;
    /// verification: nsub slabs of the scheme sc over (t0, t0 + length] from w
    std::vector<double> levels_with(const VariationalTimeScheme& sc, double t0, double length,
                                    int nsub, std::vector<double> w);
};

#endif // TIMECONVECTIONDIFFUSION_VARIATIONALSUPG_H
