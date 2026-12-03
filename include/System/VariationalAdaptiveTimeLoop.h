// =============================================================================
// Space-time adaptive loop for discretisations with cGP(k) / dG(k) in time
// (AdaptiveVariationalSystem: SUPG or algebraic stabilisation):
//
//   (1) solve the slab (t, t + tau] on the current mesh;
//   (2) time: eta_t (post-processing indicator) > TOLT: reject, repeat with
//       tau <- tau max{0.2, 0.9 (TOLT / eta_t)^{1/(k+1)}} (at least tau_min);
//       otherwise accept and propose tau <- tau min{2, max{0.2, 0.9 (TOLT /
//       eta_t)^{1/(k+1)}}} (between tau_min and tau_max);
//   (3) space: John-Novo estimator with the discrete time derivative; cells
//       with eta_K > TOL1 are refined, cells with eta_K < TOL2 coarsened
//       (TDomain::RefineAndCoarsen), the solution is transferred
//       (SolutionTransfer), as in AdaptiveTimeLoop (parameters adaptive_*);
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
                                ErrorEstimator<2>& estimator, Factory factory,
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
    ErrorEstimator<2>& estimator;
    Factory factory;
    const VariationalTimeScheme& sch;
    std::unique_ptr<AdaptiveVariationalSystem> system;
    std::ostringstream table;
    std::ofstream table_file;
    bool adaptive_mesh, adaptive_time, coarsening;
    double tol1, tol2, tolt, tau, tau_min, tau_max, coarsen_fraction;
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
