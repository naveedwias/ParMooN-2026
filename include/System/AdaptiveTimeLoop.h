// =============================================================================
// Time loop with the TR-AB2 integrator and adaptive meshes (refinement and
// coarsening after every accepted step, as in de Frutos, Garcia-Archilla,
// John, Novo, CMAME 273 (2014), Section 3.3):
//
//   (1) one TR-AB2 step on the current mesh,
//   (2) a posteriori estimator with the discrete time derivative,
//   (3) cells with eta_K > TOL1 are refined, parents whose children all have
//       eta_K < TOL2 are coarsened (TDomain::RefineAndCoarsen),
//   (4) the system is rebuilt on the new mesh and u, d, d_old (and the
//       pressure) are transferred (SolutionTransfer),
//   (5) continue until the final time.
//
// The loop is independent of the PDE: a system implements AdaptiveTimeSystem
// (the TR-AB2 interface plus estimation, state transfer and bookkeeping),
// and a factory creates it on the current finest grid of the domain.
// =============================================================================
#ifndef ADAPTIVETIMELOOP_H
#define ADAPTIVETIMELOOP_H

#include "Domain.h"
#include "ErrorEstimator.h"
#include "ParameterDatabase.h"
#include "SolutionTransfer.h"
#include "TrapezoidalAB2.h"
#include <functional>
#include <memory>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

class AdaptiveTimeSystem : public TrapezoidalAB2_System
{
  public:
    /// @brief initial condition and initial time derivative at time_start;
    /// called by the loop for the first system only (systems created after a
    /// mesh change get their state from apply_state/copy_time_state)
    virtual void initialize() = 0;
    /// @brief estimate the error with the given estimator (the system passes
    /// its solution and discrete time derivative in the way the estimator
    /// expects)
    virtual void estimate(ErrorEstimator<2>& estimator) = 0;
    /// @brief the collection of the mesh the system lives on, the first one
    /// of TDomain::get_grid_collections() at the time of its construction (the
    /// loop deletes it after the next mesh change, when the system is gone)
    virtual const TCollection* get_collection() const = 0;
    virtual int get_n_dofs() const = 0;
    /// @brief all data needed on a new mesh (u, d, d_old, ...), recorded by
    /// SolutionTransfer before the mesh changes
    virtual std::vector<SolutionTransfer::Snapshot> record_state() const = 0;
    virtual void apply_state(const std::vector<SolutionTransfer::Snapshot>& maps) = 0;
    /// @brief copy the time integration state from the system on the old mesh
    virtual void copy_time_state(const AdaptiveTimeSystem& old) = 0;
    /// @brief error in the problem's norm against the exact solution, or a
    /// negative value if unknown
    virtual double exact_error() const = 0;
    /// @brief time the last estimate refers to (it differs from the current
    /// time if the system estimates with the state before an averaging step)
    virtual double estimate_time() const { return -1.; }
    /// @brief additional errors at the current time in standard norms (name,
    /// value), e.g. L2(u), H1(u), L2(p); written as extra table columns
    virtual std::vector<std::pair<std::string, double>> error_columns()
    { return {}; }
    /// @brief output (vtk etc.) at the current time with a running index
    /// (the index is kept by the loop, since the system is rebuilt on every
    /// mesh change)
    virtual void output(int index) = 0;
    /// @brief true if be_step() is implemented; the initial mesh adaptation
    /// then estimates the state after a trial backward Euler step (the
    /// projected u_0 is not consistent with a discrete constraint, and its
    /// stiff part inflates the estimate everywhere until it is damped)
    virtual bool has_be_step() const { return false; }
};

class AdaptiveTimeLoop
{
  public:
    static ParameterDatabase default_database();

    typedef std::function<std::unique_ptr<AdaptiveTimeSystem>()> SystemFactory;

    /// @param factory creates the system on the current finest grid of the
    /// domain; it is called once at the start and after every mesh change
    AdaptiveTimeLoop(TDomain& domain, const ParameterDatabase& db,
                     ErrorEstimator<2>& estimator, SystemFactory factory);

    /// @brief run until the final time
    void run();

    /// @brief the table (one line per accepted step)
    const std::string get_table() const { return table.str(); }
    AdaptiveTimeSystem& get_system() { return *system; }
    TrapezoidalAB2& get_integrator() { return integrator; }

  protected:
    TDomain& domain;
    ParameterDatabase db;
    ErrorEstimator<2>& estimator;
    SystemFactory factory;
    TrapezoidalAB2 integrator;
    std::unique_ptr<AdaptiveTimeSystem> system;
    std::ostringstream table;
    std::ofstream table_file;
    bool adaptive, coarsening, write_ps, write_mesh, initial_adaptation,
         be_only_after_coarsening;
    size_t initial_max_steps;
    /// @brief adapt the initial mesh to the initial condition: initialize,
    /// estimate, refine/coarsen as in the time loop, until nothing changes
    void adapt_initial_mesh();
    std::string mesh_prefix;
    /// @brief write the current mesh (PostScript if output_write_ps, VTK file
    /// with the cell data level, diameter and eta_K if adaptive_write_mesh)
    void write_mesh_files(double t, bool with_eta);
    double tol1, tol2, output_every, next_output, coarsen_fraction,
           remesh_force_factor, parent_factor;
    /// @brief with adaptive_coarsening_parent_factor C > 0: mark the children
    /// of a regularly refined parent for coarsening if C*sqrt(sum eta_K^2)
    /// < tol2 and none is marked for refinement; returns the number marked
    int mark_coarsening_by_parent(const TCollection* coll,
                                  const std::vector<bool>& refine,
                                  std::vector<bool>& coarsen) const;
    /// @brief eta_K of the cells refined in the last mesh change (as parents)
    std::unordered_map<const TBaseCell*, double> refined_eta;
    /// @brief print eta_parent/sqrt(sum eta_child^2) for those cells
    void report_refinement_ratio(const TCollection* coll);
    size_t remesh_min_steps, steps_since_remesh;
    int initial_level, output_index;
    size_t max_level;
};

#endif // ADAPTIVETIMELOOP_H
