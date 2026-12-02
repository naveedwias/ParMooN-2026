#include "VariationalAdaptiveTimeLoop.h"
#include "BaseCell.h"
#include "Collection.h"
#include "MooNMD_Io.h"

#include <algorithm>
#include <cmath>
#include <iomanip>

#ifdef __2D__

ParameterDatabase VariationalAdaptiveTimeLoop::default_database()
{
  ParameterDatabase db("VariationalAdaptiveTimeLoop database");
  db.add("adaptive_mesh", true, "adapt the mesh (John-Novo estimator)");
  db.add("adaptive_tol1", 1.e-3, "refine cells with eta_K > TOL1", 0., 1e10);
  db.add("adaptive_tol2", 5.e-5, "coarsen cells with eta_K < TOL2", 0., 1e10);
  db.add("adaptive_coarsening", true, "coarsen cells");
  db.add("adaptive_max_cell_level", 30u, "maximal refinement level of a cell", 0u, 1000u);
  db.add("adaptive_coarsening_min_fraction", 0.05,
         "remesh for coarsening only if at least this fraction of the cells is derefined",
         0., 1.);
  db.add("adaptive_initial_mesh", true, "adapt the initial mesh to u_0");
  db.add("adaptive_initial_max_steps", 10u, "steps of the initial mesh adaptation", 0u, 1000u);
  db.add("adaptive_table_file", "", "table of the accepted steps (empty: none)");
  db.add("vtsupg_adaptive_time", true, "adapt the time step (post-processing indicator)");
  db.add("vtsupg_tolt", 1e-4, "tolerance TOLT of the time indicator per slab", 0., 1e10);
  db.add("vtsupg_tau_min", 1e-8, "smallest time step", 0., 1e10);
  db.add("vtsupg_tau_max", 0.1, "largest time step", 0., 1e10);
  return db;
}

VariationalAdaptiveTimeLoop::VariationalAdaptiveTimeLoop(TDomain& dom,
                                                         const ParameterDatabase& param_db,
                                                         ErrorEstimator<2>& est, Factory fac,
                                                         const VariationalTimeScheme& scheme)
 : domain(dom), db(default_database()), estimator(est), factory(fac), sch(scheme)
{
  db.merge(param_db, true);
  adaptive_mesh = db["adaptive_mesh"];
  adaptive_time = db["vtsupg_adaptive_time"];
  coarsening = db["adaptive_coarsening"];
  tol1 = db["adaptive_tol1"];
  tol2 = db["adaptive_tol2"];
  tolt = db["vtsupg_tolt"];
  tau = db["time_step_length"];
  tau_min = db["vtsupg_tau_min"];
  tau_max = db["vtsupg_tau_max"];
  coarsen_fraction = db["adaptive_coarsening_min_fraction"];
  max_level = (size_t)db["adaptive_max_cell_level"];
  initial_level = db.contains("refinement_n_initial_steps")
                  ? (int)(size_t)db["refinement_n_initial_steps"] : 0;
  double t0 = db["time_start"];
  system = factory();
  system->initialize(t0);
  if(adaptive_mesh && (bool)db["adaptive_initial_mesh"])
    adapt_initial_mesh(t0);
  table << "# time  tau  eta_t  cells  dofs  eta_space  L2  H1  SUPG  min  max  integral"
           "  n_refine  n_coarsen\n";
  std::string file = db["adaptive_table_file"];
  if(!file.empty())
  {
    table_file.open(file);
    table_file << table.str() << std::flush;
  }
}

bool VariationalAdaptiveTimeLoop::adapt_mesh(bool initial, int& n_marked, int& n_coarsen)
{
  const TCollection* coll = system->get_collection();
  const int n_cells = coll->GetN_Cells();
  std::vector<bool> refine(n_cells, false), coarsen(n_cells, false);
  n_marked = n_coarsen = 0;
  for(int c = 0; c < n_cells; ++c)
  {
    const double eta_K = estimator.get_eta_K(c);
    if(eta_K > tol1 && coll->GetCell(c)->GetGeoLevel() < max_level)
    {
      refine[c] = true;
      n_marked++;
    }
    else if(coarsening && eta_K < tol2
            && (!initial || coll->GetCell(c)->GetGeoLevel() > initial_level))
    {
      coarsen[c] = true;
      n_coarsen++;
    }
  }
  bool remesh = n_marked > 0;
  if(!remesh && n_coarsen > 0)
  {
    const int n_par = domain.N_DerefinableParents(refine, coarsen, initial_level);
    remesh = n_par > 0 && 4. * n_par >= coarsen_fraction * n_cells;
  }
  if(!remesh)
    return false;
  double t = system->get_time();
  auto state = system->record_state();
  int n_deref = domain.RefineAndCoarsen(refine, coarsen, initial_level);
  auto new_system = factory();
  if(initial)
    new_system->initialize(t);   // project u_0 again on the new mesh
  else
  {
    new_system->copy_from(*system);
    new_system->apply_state(state, t);
  }
  system = std::move(new_system);
  Output::print<2>("adaptive: ", n_marked, " marked, ", n_deref, " parents derefined, ",
                   system->get_collection()->GetN_Cells(), " cells");
  return true;
}

void VariationalAdaptiveTimeLoop::adapt_initial_mesh(double)
{
  for(size_t step = 0; step <= (size_t)db["adaptive_initial_max_steps"]; ++step)
  {
    system->estimate(estimator);
    int n_cells = system->get_collection()->GetN_Cells();
    int nm, nc;
    bool changed = adapt_mesh(true, nm, nc);
    Output::print("initial mesh adaptation, step ", step, ": eta = ",
                  estimator.get_estimated_global_error(), ", cells ", n_cells, " -> ",
                  system->get_collection()->GetN_Cells());
    if(!changed
       || std::abs(system->get_collection()->GetN_Cells() - n_cells) < 0.005 * n_cells)
      break;
  }
}

void VariationalAdaptiveTimeLoop::line(double t, double k, double eta_t, double eta,
                                       const std::array<double, 6>& e, int nm, int nc)
{
  std::ostringstream os;
  os << std::scientific << std::setprecision(6) << t << " " << k << " " << eta_t << " "
     << system->get_collection()->GetN_Cells() << " " << system->get_n_dofs() << " " << eta;
  for(double v : e)
    os << " " << v;
  os << " " << nm << " " << nc << "\n";
  table << os.str();
  if(table_file.is_open())
    table_file << os.str() << std::flush;
}

void VariationalAdaptiveTimeLoop::run()
{
  const double T = db["time_end"];
  const double expo = 1.0 / (sch.degree() + 1.0);
  while(system->get_time() < T - 1e-12)
  {
    double t = system->get_time();
    double k = std::min(tau, T - t);
    system->solve_slab(t, k);
    double eta_t = system->time_indicator();
    if(adaptive_time && eta_t > tolt && k > tau_min * (1 + 1e-12))
    {
      double fac = std::max(0.2, 0.9 * std::pow(tolt / eta_t, expo));
      tau = std::max(k * fac, tau_min);
      n_rejected++;
      Output::print<2>("  t = ", t, ": step ", k, " rejected (eta_t = ", eta_t, "), new step ",
                       tau);
      continue;
    }
    system->accept();
    n_accepted++;
    work += system->get_n_dofs();
    if(adaptive_time)
    {
      double fac = eta_t > 0 ? 0.9 * std::pow(tolt / eta_t, expo) : 2.0;
      fac = std::min(2.0, std::max(0.2, fac));
      // after a shortened last step keep the proposed step of the previous one
      tau = std::min(std::max(k * fac, tau_min), tau_max);
    }
    double eta = 0.0;
    int nm = 0, nc = 0;
    if(adaptive_mesh)
    {
      system->estimate(estimator);
      eta = estimator.get_estimated_global_error();
    }
    line(system->get_time(), k, eta_t, eta, system->errors(), nm, nc);
    if(adaptive_mesh)
      adapt_mesh(false, nm, nc);
  }
  system->print_statistics();
  Output::print("VariationalAdaptiveTimeLoop: ", n_accepted, " accepted and ", n_rejected,
                " rejected steps, ", system->get_collection()->GetN_Cells(), " cells at the end");
}

#endif // __2D__
