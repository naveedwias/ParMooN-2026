// =============================================================================
// Time-dependent incompressible Navier-Stokes equations, 2D, with the variational
// time discretisations cGP(k) / dG(k) (Ahmed & Matthies, J. Sci. Comput. 67 (2016);
// Matthies & Schieweck 2011) and the SUPG/PSPG/grad-div method in space (Afzal, Ahmed,
// John 2026; the semidiscretisation of TimeNavierStokesSPG), for the space-time adaptive
// loop VariationalAdaptiveTimeLoop (the loop of the convection-diffusion-reaction
// programs tcd2d_vtsupg / tcd2d_vtafc).
//
// Semidiscrete problem (X = (U, P), b = U the convection field):
//   M(U) U' + S(U) X = L(U, t),
// M(U) the SUPG/PSPG mass matrix (velocity rows: (u', v) + sum_K delta_K (u', (U.grad)v)_K,
// pressure rows: sum_K delta_K (u', grad q)_K), S(U) the steady SUPG/PSPG/grad-div matrix
// and L(U, t) the load of NavierStokes<2> (NSTYPE 14).
//
// Slab (t_n, t_n + tau], reference interval [-1, 1], nodes s_j and data of
// VariationalTimeScheme; D1_ij = phi_j'(s_i), D0 = alpha - D1 (the cGP term of the node
// t_n resp. the dG jump). For i = 1..q the slab equations are the quadrature of the
// variational form (cf. TimeConvectionDiffusion_VariationalSUPG, time-dependent
// coefficients):
//   sum_j [D1_ij M(U^i) + D0_ij M(U^0)] U^j + tau/2 [S(U^i) X^i - L(U^i, t_i)]
//      + tau/2 betaF_i [S(U^0) X^0_* - L(U^0, t_n)] = 0.
//  - dG(k): velocity and pressure in P_k (discontinuous in time), values at the right
//    Radau points; betaF = 0. The pressure at t_{n+1} is P^q.
//  - cGP(k): velocity in P_k (continuous), pressure in P_{k-1} (discontinuous in time,
//    the Galerkin choice for the multiplier of the constraint); the k unknown pressures
//    are its values P^1..P^k at the Lobatto points s_1..s_k, and in the term of the node
//    t_n the pressure is the value of that polynomial at s_0 = -1,
//    X^0_* = (U^0, sum_l psi_l(-1) P^l), psi_l the Lagrange basis of P_{k-1} on s_1..s_k.
//    (cGP(1): Crank-Nicolson for the velocity with one pressure per slab, the midpoint
//    pressure; no pressure value is carried over from the previous slab.) The pressure
//    rows (constraint and PSPG) are tested with P_{k-1} as well (vtnse_cgp_pressure_rows
//    galerkin, default: with the term of the node t_n), which propagates a defect of the
//    constraint at t_n with the factor -betaF_i (-1 for cGP(1), as the trapezoidal
//    rule); therefore the first slab after the initialisation and after every change of
//    the mesh is a dG(k) slab (vtnse_cgp_restart dg). The alternative collocation
//    (constraint and PSPG residual at the nodes s_1..s_k) is consistent only without
//    PSPG: the PSPG residual then contains the pressure at t_i while the velocity rows
//    use the polynomial in P_{k-1} (first order on example 28 for every k).
//
// Nonlinear solver: Picard iteration on the whole slab (the convection field and the
// SUPG weights of node i are the iterate U^i), all q levels coupled in one sparse system,
// solved by FGMRES (vtnse_slab_solver fgmres, default) or UMFPACK (direct), FGMRES
// with a block preconditioner of SlabKrylov (vtnse_slab_preconditioner kron: the slab
// matrix with frozen M, S decoupled into q single-level problems by the eigenvectors of
// the time matrix; lu: the LU of a whole slab matrix), built from the matrices of one Picard
// iteration and reused over iterations and slabs until the step changes by more than
// vtnse_refactor_tau_ratio, FGMRES needs more than vtnse_refactor_iterations, or the
// mesh or the scheme of the slab changes.
// Node matrices: the values of S(U^i), M(U^i) are scattered into a pattern built once per
// mesh from the block structures (no combined matrix per assembly; M keeps its velocity
// columns only); the first and the last node of a slab are kept (get_node) and reused for
// the node t_n of the next slab, the time derivative and the estimator when the velocity
// agrees bitwise. The slab product, the right-hand side and the defect are matrix-free
// (slab_apply); the slab matrix is assembled only for vtnse_slab_solver direct and for the
// preconditioner lu. The discrete time derivative uses the node matrices as well (FGMRES
// with a frozen LU, vtnse_derivative_reltol; all three variants of
// TimeNavierStokesSPG::initial_time_derivative, the Galerkin divergence matrix built once
// per mesh). Start: U^j = U^0 + tau (s_j + 1)/2 d(t_n) with the discrete time derivative d
// of the last estimate (U^0 if none). Stopping: Euclidean norm of the slab defect (all
// non-Dirichlet rows, scaled as above) below vtnse_nonlin_tol, or vtnse_nonlin_maxit;
// with vtnse_nonlin_criterion balanced (default) also when the L2 norm of the velocity
// update (max over the levels) times rho/(1-rho) is below vtnse_nonlin_kappa * TOLT
// (adaptive steps; Banach's a posteriori bound for the nonlinear error, rho estimated by the
// ratio of the last two updates, the update alone after the first solve),
// which balances the nonlinear error against the time error (cf. the a posteriori stopping
// criteria of inexact Newton methods, Ern & Vohralik 2013).
//
// Time error indicator (post-processing of Ahmed & Matthies, Sect. 5), velocity only:
//   eta_t = tau/2 rms(zhat) ||a||_{L2(Omega)},
//   dG: a = (U^0 - u_h(t_n^+)) / (tau/2 zhat(-1)) (jump),
//   cGP: a = d(t_{n+1}) - u_h'(t_{n+1}), d the discrete time derivative at the end of the
//        slab: the solution of the semidiscrete problem M(U^q) d + S(U^q)(.., pi) = L
//        (TimeNavierStokesSPG::initial_time_derivative), which is the derivative of the
//        post-processed solution at t_{n+1}.
//
// Space: the estimator of Afzal, Ahmed, John (NSE_SPG_ErrorEstimator) in transient mode
// at t_{n+1} with u_h = U^q, the discrete time derivative d and its pressure pi (with
// these u_h solves the steady SUPG/PSPG/grad-div problem with right-hand side f - d, as
// in de Frutos, Garcia-Archilla, John, Novo, CMAME 273 (2014)).
//
// Requires NSTYPE 14, space_discretization_type supg_pspg_graddiv, problem_type 5, 2D,
// conforming triangular meshes (conforming_closure: true).
// =============================================================================
#ifndef TIMENAVIERSTOKES_VARIATIONAL_H
#define TIMENAVIERSTOKES_VARIATIONAL_H

#ifdef __2D__

#include "AdaptiveVariationalSystem.h"
#include "ParameterDatabase.h"
#include "SpaceTimeAFC.h"
#include "TimeNavierStokesSPG.h"
#include "VariationalTimeScheme.h"

#include <array>
#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace SlabKrylov
{
class Preconditioner;
}

class TimeNavierStokes_Variational : public AdaptiveVariationalSystem
{
  public:
    static ParameterDatabase default_database();
    /// table of the accepted steps with all columns of TimeNavierStokesSPG (errors,
    /// estimator parts, flow quantities); shared by the systems on the successive meshes
    struct Table
    {
      std::ofstream os;
      bool header_written = false;
    };
    TimeNavierStokes_Variational(const TDomain& domain, const ParameterDatabase& db,
                                 const Example_TimeNSE2D& example,
                                 const VariationalTimeScheme& scheme,
                                 std::shared_ptr<Table> table = nullptr);
    ~TimeNavierStokes_Variational() override;

    void initialize(double t) override;
    void solve_slab(double t, double tau) override;
    double time_indicator() const override { return eta_t; }
    void accept() override;
    void estimate(ErrorEstimator<VT_DIM>& estimator) override;
    const TCollection* get_collection() const override;
    int get_n_dofs() const override { return (int) Nn; }
    double get_time() const override { return t; }
    std::vector<SolutionTransfer::Snapshot> record_state() const override;
    void apply_state(const std::vector<SolutionTransfer::Snapshot>& maps, double t) override;
    void copy_from(const AdaptiveVariationalSystem& old) override;
    /// L2(u), H1-semi(u), L2(p) of the scheme's pressure P(t), L2(div u_h), the error in
    /// the norm of the estimator (last estimate, -1 if none or no exact solution), E_kin
    std::array<double, 6> errors() const override;
    std::string table_columns() const override
    { return "L2(u)  H1(u)  L2(p)  L2(div_u)  err_spg  E_kin"; }
    /// x y u1 u2 0 per velocity dof
    void write_nodal(const std::string& file) const override;
    void print_statistics() const override;
    int slab_iterations() const override { return last_iterations; }
    /// max over the velocity dofs of |u_h|
    double convection_max(double) const override;
    /// (nu |u_h|_1^2 + sum_K mu_K ||div u_h||_K^2 + sum_K delta_K ||(u_h.grad)u_h
    ///  + grad p_h||_K^2)^(1/2), the norm of the estimator applied to (u_h, p_h)
    double estimator_norm() const override;
    const std::vector<double>& solution() const override;
    const int* cell_dofs(int c, int& n_local) const override;
    /// VTK output of NavierStokes<2> (velocity, pressure, time derivative)
    void write_snapshot(int index) override;
    /// alpha min_K delta_K (tnse_dt_alpha), lower bound of the step for PSPG
    double minimal_step() const override;
    bool initial_trial_step() const override { return trial_step; }

    /// L2 norm of the velocity part of a vector of length 2 n_u (+ n_p)
    double l2_velocity(const double* v) const;
    /// L2 error of the velocity part of v at the given time (exact solution of the example)
    double l2_velocity_error(const double* v, double time) const;
    /// current X = (U, P)
    const std::vector<double>& state() const { return X; }

  private:
    class Core;
    std::unique_ptr<Core> core;
    ParameterDatabase db;
    const VariationalTimeScheme& sch;
    std::shared_ptr<Table> table;
    size_t n_u, n_p, n_active_u, Nn;
    bool enclosed = false;          ///< pressure only up to a constant (first row fixed)
    bool cgp_collocate_p = true;    ///< vtnse_cgp_pressure_rows collocation
    bool trial_step = true;         ///< vtnse_initial_trial_step
    bool cgp_p_semidiscrete = true; ///< vtnse_cgp_pressure_output semidiscrete
    /// the state written to tables, results and snapshots: X, for cGP with the pressure of the
    /// semidiscrete problem at t (vtnse_cgp_pressure_output) when it is available
    std::vector<double> output_state() const;
    double nonlin_tol;
    int nonlin_maxit;
    std::vector<double> X;                    ///< (U, P) at time t
    std::vector<std::vector<double>> XS;      ///< levels of the last slab, 0..q
    double t = 0.0, tau_last = 0.0, eta_t = 0.0;
    /// discrete time derivative (velocity, 2 n_u) and its pressure pi at time d_time
    std::vector<double> d, pi;
    double d_time = -1e300;
    bool d_valid(double time) const { return std::abs(d_time - time) < 1e-13 * (1. + std::abs(time)); }
    double last_err_spg = -1.0;
    int last_iterations = 0;
    long n_slabs = 0, n_picard = 0, n_solves = 0, n_unconverged = 0;
    /// balanced stopping (vtnse_nonlin_criterion): kappa TOL for the velocity update, 0: off
    double update_tol = 0.0;
    long n_stop_update = 0, n_stop_defect = 0;
    /// linear solver of the slab systems (vtnse_slab_solver, vtnse_slab_preconditioner, ...)
    bool krylov = false;
    std::string slab_prec, kron_pairs;
    double krylov_reltol = 1e-3, refactor_tau_ratio = 1.5;
    int krylov_restart = 40, krylov_maxit = 200, refactor_its = 25;
    std::unique_ptr<SlabKrylov::Preconditioner> prec;
    const VariationalTimeScheme* prec_scheme = nullptr;
    double prec_tau = 0.0;
    int last_krylov = 0;
    long n_krylov = 0, n_factor = 0, n_krylov_fail = 0;
    /// wall times (s): assembly of the node matrices, slab matrix, factorisations, solves
    /// (tm_build: right-hand side, defect, and the slab CSR where it is needed)
    double tm_assemble = 0, tm_build = 0, tm_factor = 0, tm_solve = 0;
    mutable std::vector<double> u1_copy;
    /// vtnse_cgp_restart dg: the next slab is a dG(k) slab (after initialize / apply_state)
    bool restart_dg = false, restart_pending = false;
    int restart_slabs = 1;          ///< vtnse_cgp_restart_slabs
    int restart_left = 0;           ///< dG slabs still to take in the current restart
    /// vtnse_cgp_restart_rule indicator: end the restart when the cGP-type time indicator of
    /// the last dG slab, extrapolated to the largest step, eta_c = tau_max/2 rms(zhat_cGP)
    /// |d(t_{n+1}) - u_h'(t_{n+1})|, is at most restart_theta * TOLT (at least one, at most
    /// restart_max dG slabs)
    bool restart_adaptive = false;
    double restart_theta = 0.1, restart_tol = 0.0, eta_c = -1.0, restart_tau_max = 0.0;
    int restart_max = 10, restart_done = 0;
    long n_restarts = 0, n_restart_slabs = 0, n_restart_capped = 0;
    int restart_most = 0;
    long n_restart_interrupted = 0;
    bool last_slab_restart = false;  ///< the last solved slab was a dG restart slab
    /// vtnse_start_projection divfree: the start value after initialize / apply_state is
    /// replaced by its discrete Leray projection (L2-closest velocity with B_gal U = 0 and the
    /// Dirichlet data at the time)
    bool start_projection = false;
    void project_divergence_free(double time);
    double last_projection_change = 0.0;  ///< |U - U_projected|_L2 of the last projection
    long n_projections = 0;
    std::unique_ptr<VariationalTimeScheme> dg_scheme;
    /// vtnse_check_global: sums / maxima over the Gauss points of the slabs
    bool check_global = false;
    double gl_uh2 = 0.0, gl_pu2 = 0.0, gl_uh_max = 0.0, gl_pu_max = 0.0;

    /// write X into the solution vector of NavierStokes<2>
    void to_ns(const std::vector<double>& x) const;
    void from_ns(std::vector<double>& x) const;
    /// d, pi at time 'time' for the velocity of x (semidiscrete problem). Enclosed flow
    /// with PSPG: from the matrices of the node (x, time) (cache), FGMRES with a frozen LU
    /// of [M_uu B^T; M_pu C] (vtnse_slab_solver fgmres); otherwise
    /// TimeNavierStokesSPG::initial_time_derivative
    void time_derivative(const std::vector<double>& x, double time);
    /// matrices of one node: M(U), S(U) (the values of the combined matrices on the rows that
    /// are not unit rows; unit rows are handled by the slab system) and L(U, t)
    struct Node
    {
      SpaceTimeAFC::Csr M, S;
      std::vector<double> L, g;   ///< load, Dirichlet values (velocity) at the node time
      std::vector<double> u;      ///< the velocity (with Dirichlet values g) of the node
      double time = 0.0;
    };
    /// the node at (x with the Dirichlet values of 'time', time): from the cache of the
    /// first and last node of the last slab if the velocity agrees bitwise, else assembled
    std::shared_ptr<const Node> get_node(const std::vector<double>& x, double time);
    std::shared_ptr<const Node> cache_start, cache_end, cache_last;
    long n_nodes_assembled = 0, n_nodes_reused = 0;
    /// block -> CSR position maps of the combined matrices of S (NavierStokes<2>) and M
    struct Scatter
    {
      SpaceTimeAFC::Csr pattern;          ///< the combined matrix (structure)
      std::vector<std::vector<int>> map;  ///< per cell of the block matrix: entry -> position
      bool built = false;
    };
    Scatter scatter_S, scatter_M;
    /// matrix-free slab product and the slab right-hand side (see solve_slab)
    struct SlabData;
    void slab_apply(const SlabData& sd, const double* x, double* y) const;
    mutable std::array<std::vector<double>, 4> work;
    std::vector<size_t> unit_rows;   ///< Dirichlet rows and the fixed pressure row
    /// time derivative: frozen preconditioner and its statistics
    std::unique_ptr<SlabKrylov::Preconditioner> dprec;
    int last_dkrylov = 0;
    long n_derivative = 0, n_dkrylov = 0, n_dfactor = 0;
    double tm_derivative = 0;
    double derivative_reltol = 1e-10;
    /// divergence matrix of the Galerkin method (time derivative with PSPG and an outflow)
    SpaceTimeAFC::Csr bgal;
    bool have_bgal = false;
    bool is_dirichlet(size_t r) const
    { return r < 2 * n_u && (r % n_u) >= n_active_u; }
    bool is_fixed(size_t r) const { return enclosed && r == 2 * n_u; }
    void project_pressure(std::vector<double>& x) const;
    std::vector<std::pair<std::string, double>> columns() const;
};

#endif // __2D__
#endif // TIMENAVIERSTOKES_VARIATIONAL_H
