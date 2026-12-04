// =============================================================================
// Space-time adaptive loop for discretisations with cGP(k) / dG(k) in time
// (AdaptiveVariationalSystem: SUPG or algebraic stabilisation):
//
//   (1) solve the slab (t, t + tau] on the current mesh;
//   (2) time: r = eta_t (post-processing indicator) > TOLT: reject, otherwise accept;
//       the next step from the controller vtsupg_controller, with p = k + 1,
//       theta = vtsupg_theta, r_n, r_{n-1} and tau_{n-1} of the previous accepted steps:
//       - pc11 (default; Ahmed & John, CMAME 285 (2015), eq. (11)):
//           tau* = theta (TOLT r_n / r^2)^{1/p} tau^2 / tau_{n-1},
//       - pid (eq. (12)): tau* = theta (TOLT / r)^{0.525/p} (r_n / r)^{0.225/p}
//                                (r_n^2 / (r r_{n-1}))^{0.03/p} tau,
//       - elementary: tau* = theta (TOLT / r)^{1/p} tau,
//       then tau <- min{s_max tau, max{s_min tau, tau*}} (vtsupg_smin, vtsupg_smax) and
//       between tau_min and tau_max. PC11 and PID fall back to the elementary controller
//       while the history is missing (first steps) and after a rejection (the rejected
//       step is repeated with the elementary proposal, as in Gustafsson, ACM TOMS 20 (1994));
//   (3) space: John-Novo estimator with the discrete time derivative; cells
//       with eta_K > TOL1 are refined, cells with eta_K < TOL2 coarsened
//       (TDomain::RefineAndCoarsen), the solution is transferred
//       (SolutionTransfer), as in AdaptiveTimeLoop (parameters adaptive_*); with
//       adaptive_tol_speed_exponent p > 0, TOL1 and TOL2 are multiplied by
//       (max|b(t)| / max|b(t_0)|)^p: for eps -> 0 the SUPG norm that the estimator bounds,
//       sum_K delta_K ||b . grad e||^2 with delta_K ~ h_K / |b|, grows like |b| for the same
//       error, so p = 1/2 makes the marking independent of the speed of transport;
//       adaptive_marking bulk instead: Doerfler marking (refine the fewest cells with the
//       share adaptive_bulk_theta of sum eta_K^2) while eta > adaptive_bulk_tol |||u_h|||
//       (relative, so independent of any scaling of the norm), coarsening of the cells with
//       the smallest eta_K up to the share adaptive_bulk_coarsen_theta in every step
//       (Doerfler marking fixes where the mesh is refined but not how fine it is: on
//       example 20 the number of cells grows by about 10% per revolution, 3% with
//       adaptive_bulk_tol 0.62; adaptive_bulk_coarsen_gated, coarsening only while
//       eta < adaptive_bulk_tol |||u_h|||, makes it swing and is not recommended);
//   (4) the initial mesh is adapted to u_0 with the same criterion.
// Output (vtadapt_vtk: true): legacy VTK files <dir>/<name>_NNNN.vtk with the mesh,
// u_h at the vertices (P1) and eta_K, the refinement level per cell, at
// vtadapt_vtk_snapshots + 1 equally spaced times (the first accepted step at or after
// each, the time is in the file), and the ParaView collection <dir>/<name>.pvd.
// The exponent 1/(k+1): eta_t = O(tau^(k+1)) (root-mean-square error of
// cGP(k) / dG(k) on a slab).
// =============================================================================
#ifndef VARIATIONALADAPTIVETIMELOOP_H
#define VARIATIONALADAPTIVETIMELOOP_H

#include "Domain.h"
#include "ErrorEstimator.h"
#include "ParameterDatabase.h"
#include "AdaptiveVariationalSystem.h"
#include "VariationalTimeScheme.h"

#include <array>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <string>

class VariationalAdaptiveTimeLoop
{
  public:
    static ParameterDatabase default_database();
    typedef std::function<std::unique_ptr<AdaptiveVariationalSystem>()> Factory;
    VariationalAdaptiveTimeLoop(TDomain& domain, const ParameterDatabase& db,
                                ErrorEstimator<VT_DIM>& estimator, Factory factory,
                                const VariationalTimeScheme& scheme);
    void run();
    AdaptiveVariationalSystem& get_system() { return *system; }
    const std::string get_table() const { return table.str(); }
    int accepted() const { return n_accepted; }
    int rejected() const { return n_rejected; }
    /// sum over the accepted slabs of the dofs (a measure of the work)
    double dof_steps() const { return work; }
  private:
    TDomain& domain;
    ParameterDatabase db;
    ErrorEstimator<VT_DIM>& estimator;
    /// vtsupg_probe: u_h at this point in the last column of the table
    bool probe = false;
    std::array<double, 3> probe_x = {0.0, 0.0, 0.0};
    Factory factory;
    const VariationalTimeScheme& sch;
    std::unique_ptr<AdaptiveVariationalSystem> system;
    std::ostringstream table;
    std::ofstream table_file;
    bool adaptive_mesh, adaptive_time, coarsening;
    double tol1, tol2, tolt, tau, tau_min, tau_max, coarsen_fraction;
    /// adaptive_tol_speed_exponent p, max|b(t_0)| (set at the first mesh adaptation), the
    /// current factor (max|b(t)| / max|b(t_0)|)^p of TOL1, TOL2
    double speed_exponent = 0.0, b0_max = -1.0, tol_scale = 1.0;
    /// adaptive_marking bulk: Doerfler parameters, relative tolerance, last eta / |||u_h|||
    bool bulk = false;
    double bulk_theta = 0.5, bulk_coarsen_theta = 0.01, bulk_tol = 0.0, bulk_ratio = 0.0;
    bool bulk_coarsen_gated = false;
    size_t mesh_every = 1;
    bool restart_after_remesh = false;
    /// step size controller: elementary, pc11, pid
    std::string controller;
    double theta, s_min, s_max;
    /// history of the accepted steps: r_n, r_{n-1}, tau_n (number available: n_hist)
    double r_prev = 0.0, r_prev2 = 0.0, tau_prev = 0.0;
    int n_hist = 0;
    /// proposal of the next step after the accepted step k with indicator r
    double propose(double k, double r) const;
    int initial_level, max_level, n_accepted = 0, n_rejected = 0;
    double work = 0.0;
    int step_iterations = 0;          ///< nonlinear iterations of the step, rejected included
    double wall0 = 0.0;               ///< wall clock at the start of run()
    bool vtk = false;
    std::string vtk_dir, vtk_name;
    double vtk_dt = 0.0, vtk_next = 0.0;
    int vtk_count = 0, vtk_every = 0;
    std::ostringstream pvd;
    /// write the VTK file of the current state (eta_K if the estimator was evaluated on it)
    void write_vtk(bool with_eta);
    void finish_pvd();
    void adapt_initial_mesh(double t0);
    /// mark and adapt the mesh; returns true if the mesh changed
    bool adapt_mesh(bool initial, int& n_marked, int& n_coarsen);
    void line(double t, double k, double eta_t, double eta, const std::array<double, 6>& e,
              int nm, int nc);
};

#endif // VARIATIONALADAPTIVETIMELOOP_H
