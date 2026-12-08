#include <sstream>
#include <cctype>
#include "VariationalAdaptiveTimeLoop.h"
#include "BaseCell.h"
#include "Collection.h"
#include "MooNMD_Io.h"
#include "Vertex.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <chrono>
#include <sys/stat.h>
#include <cstdio>
#include <cstdlib>
#include <map>
#ifdef __3D__
#include "Domain.h"
#endif


ParameterDatabase VariationalAdaptiveTimeLoop::default_database()
{
  ParameterDatabase db("VariationalAdaptiveTimeLoop database");
  db.add("adaptive_mesh", true, "adapt the mesh (John-Novo estimator)");
  db.add("adaptive_tol1", 1.e-3, "refine cells with eta_K > TOL1", 0., 1e10);
  db.add("adaptive_tol2", 5.e-5, "coarsen cells with eta_K < TOL2", 0., 1e10);
  db.add("adaptive_marking", "tolerance",
         "marking of the cells: tolerance (eta_K > TOL1 refine, eta_K < TOL2 coarsen) or bulk "
         "(Doerfler: refine the fewest cells carrying the share adaptive_bulk_theta of "
         "sum eta_K^2 while eta > adaptive_bulk_tol |||u_h|||; coarsen the cells with the "
         "smallest eta_K carrying together at most the share adaptive_bulk_coarsen_theta)",
         {"tolerance", "bulk"});
  db.add("adaptive_bulk_theta", 0.5, "bulk marking: share of sum eta_K^2 to refine", 0., 1.);
  db.add("adaptive_bulk_coarsen_theta", 0.01,
         "bulk marking: share of sum eta_K^2 of the cells to coarsen", 0., 1.);
  db.add("adaptive_bulk_tol", 0.0,
         "bulk marking: refine only while eta > adaptive_bulk_tol |||u_h||| (relative error in "
         "the norm of the estimator; 0: always; about 0.6 on example 20, where the ratio is "
         "0.6-0.7 whatever the speed)", 0., 1e10);
  db.add("adaptive_bulk_coarsen_gated", false,
         "bulk marking: coarsen only while eta < adaptive_bulk_tol |||u_h||| (false: in every "
         "step; true makes the mesh swing between refinement and coarsening phases, 10k-20k "
         "cells on example 20, and is not recommended)");
  db.add("adaptive_tol_speed_exponent", 0.0,
         "TOL1, TOL2 are multiplied by (max|b(t)| / max|b(t_0)|)^p (0: off; 0.5 compensates "
         "the speed dependence of the SUPG norm, sum delta_K ||b . grad e||^2 with "
         "delta_K ~ h_K / |b|, for eps -> 0)", 0., 10.);
  db.add("adaptive_coarsening", true, "coarsen cells");
  db.add("adaptive_max_cell_level", 30u, "maximal refinement level of a cell", 0u, 1000u);
  db.add("adaptive_coarsening_min_fraction", 0.05,
         "remesh for coarsening only if at least this fraction of the cells is derefined",
         0., 1.);
  db.add("adaptive_mesh_every", 1u,
         "adapt the mesh after every n-th accepted step (1: every step; the transfer of u_h to "
         "a new mesh excites a fast transient that the time indicator sees)", 1u, 100000u);
  db.add("vtsupg_restart_after_remesh", false,
         "after a change of the mesh, forget the history of the time step controller (the next "
         "step from the elementary controller)");
  db.add("adaptive_initial_mesh", true, "adapt the initial mesh to u_0");
  db.add("adaptive_initial_max_steps", 10u, "steps of the initial mesh adaptation", 0u, 1000u);
  db.add("adaptive_table_file", "", "table of the accepted steps (empty: none)");
  db.add("vtsupg_adaptive_time", true, "adapt the time step (post-processing indicator)");
  db.add("vtsupg_tolt", 1e-4, "tolerance TOLT of the time indicator per slab", 0., 1e10);
  db.add("vtsupg_tau_min", 1e-8, "smallest time step", 0., 1e10);
  db.add("vtsupg_tau_max", 0.1, "largest time step", 0., 1e10);
  db.add("vtsupg_controller", "pc11",
         "time step controller: pc11, pid (Ahmed & John 2015, eqs. (11), (12)) or elementary",
         {"pc11", "pid", "elementary"});
  db.add("vtsupg_theta", 0.8, "safety factor theta of the time step controller", 0., 1.);
  db.add("vtsupg_smin", 0.1, "smallest ratio of two successive time steps", 0., 1.);
  db.add("vtsupg_smax", 2.0, "largest ratio of two successive time steps", 1., 1e10);
  db.add("adaptive3d_hmin", 1.0 / 64,
         "3D adaptivity: smallest target edge length of the regenerated mesh", 0., 1e10);
  db.add("adaptive3d_hmax", 1.0 / 8,
         "3D adaptivity: largest target edge length of the regenerated mesh", 0., 1e10);
  db.add("adaptive3d_remesh_command", "python3 gmsh_remesh.py",
         "3D adaptivity: command that writes a mesh; called with <out.mesh> <hmax> <size file>");
  db.add("adaptive3d_mesh_dir", "meshes", "3D adaptivity: directory of the generated meshes");
  db.add("adaptive3d_replay", "",
         "3D: replay the mesh sequence of another run instead of adapting: a file with lines "
         "'<time> <mesh file or -> [<step> [s]]' (e.g. the accepted step times of that run, the mesh it "
         "switched to after the step, its step length (Ritz damping) and s for a snapshot); every listed time is hit exactly by the time steps and "
         "the mesh is switched there (u_h transferred as in the adaptive run); empty: off");
  db.add("vtadapt_sample_n", 0u,
         "3D: with the snapshots, u_h on a regular grid of n^3 points (<name>_NNNN.samples; 0: none)",
         0u, 10000u);
  db.add("vtadapt_vtk", false, "write VTK files (mesh, u_h, eta_K, level) and a .pvd collection");
  db.add("vtadapt_vtk_dir", "vtk", "directory of the VTK files (created if missing)");
  db.add("vtadapt_vtk_name", "tcd2d_vtsupg", "base name of the VTK files");
  db.add("vtadapt_vtk_snapshots", 16u,
         "VTK files at t_0 + j (T - t_0) / n, j = 0..n (first accepted step at or after)", 1u,
         100000u);
  db.add("vtadapt_vtk_every", 0u, "in addition, every n-th accepted step (0: none)", 0u,
         100000000u);
  db.add("vtadapt_vtk_times", "",
         "times t_1 < t_2 < ... after a letter, e.g. t1.178,1.2328: if not empty, VTK files only at t_0, at the first "
         "accepted step at or after each t_i, and at T (replaces vtadapt_vtk_snapshots; the steps "
         "are not changed, the file records the time of the step)");
  return db;
}

VariationalAdaptiveTimeLoop::VariationalAdaptiveTimeLoop(TDomain& dom,
                                                         const ParameterDatabase& param_db,
                                                         ErrorEstimator<VT_DIM>& est, Factory fac,
                                                         const VariationalTimeScheme& scheme)
 : domain(dom), db(default_database()), estimator(est), factory(fac), sch(scheme)
{
  db.merge(param_db, true);
  adaptive_mesh = db["adaptive_mesh"];
  adaptive_time = db["vtsupg_adaptive_time"];
  coarsening = db["adaptive_coarsening"];
  tol1 = db["adaptive_tol1"];
  tol2 = db["adaptive_tol2"];
  speed_exponent = db["adaptive_tol_speed_exponent"];
  bulk = db["adaptive_marking"].is("bulk");
  mesh_every = (size_t)db["adaptive_mesh_every"];
  restart_after_remesh = db["vtsupg_restart_after_remesh"];
  bulk_theta = db["adaptive_bulk_theta"];
  bulk_coarsen_theta = db["adaptive_bulk_coarsen_theta"];
  bulk_tol = db["adaptive_bulk_tol"];
  bulk_coarsen_gated = db["adaptive_bulk_coarsen_gated"];
  tolt = db["vtsupg_tolt"];
  tau = db["time_step_length"];
  tau_min = db["vtsupg_tau_min"];
  tau_max = db["vtsupg_tau_max"];
  controller = db["vtsupg_controller"].get<std::string>();
  theta = db["vtsupg_theta"];
  s_min = db["vtsupg_smin"];
  s_max = db["vtsupg_smax"];
  coarsen_fraction = db["adaptive_coarsening_min_fraction"];
  max_level = (size_t)db["adaptive_max_cell_level"];
  initial_level = db.contains("refinement_n_initial_steps")
                  ? (int)(size_t)db["refinement_n_initial_steps"] : 0;
  hmin3d = db["adaptive3d_hmin"];
  hmax3d = db["adaptive3d_hmax"];
  sample_n = (size_t)db["vtadapt_sample_n"];
  if(db.contains("vtsupg_probe") && (bool)db["vtsupg_probe"])
  {
    probe = true;
    probe_x = {db["vtsupg_probe_x"], db["vtsupg_probe_y"], db["vtsupg_probe_z"]};
  }
  if(db.contains("adaptive3d_replay") && !db["adaptive3d_replay"].get<std::string>().empty())
  {
    std::ifstream rf(db["adaptive3d_replay"].get<std::string>());
    if(!rf)
      ErrThrow("adaptive3d_replay: cannot read ", db["adaptive3d_replay"].get<std::string>());
    double rt;
    std::string rm;
    std::string line;
    while(std::getline(rf, line))
    {
      std::istringstream ls(line);
      double rtau = -1.0;
      std::string flag;
      if(!(ls >> rt >> rm))
        continue;
      ls >> rtau >> flag;
      replay_snap.push_back(flag == "s");
      replay_t.push_back(rt);
      replay_mesh.push_back(rm);
      replay_tau.push_back(rtau);
    }
    replay = true;
    adaptive_mesh = false;   // no marking; the meshes come from the file
    Output::print("adaptive3d_replay: ", replay_t.size(), " times");
  }
  double t0 = db["time_start"];
  system = factory(current_domain());
  system->initialize(t0);
  if(adaptive_mesh && (bool)db["adaptive_initial_mesh"])
    adapt_initial_mesh(t0);
  table << "# time  tau  eta_t  cells  dofs  eta_space  L2  H1  SUPG  min  max  integral"
           "  n_refine  n_coarsen  iterations  wall";
  if(probe)
    table << "  u_probe";
  table << "\n";
  std::string file = db["adaptive_table_file"];
  if(!file.empty())
  {
    table_file.open(file);
    table_file << table.str() << std::flush;
  }
  vtk = db["vtadapt_vtk"];
  if(vtk)
  {
    vtk_dir = db["vtadapt_vtk_dir"].get<std::string>();
    vtk_name = db["vtadapt_vtk_name"].get<std::string>();
    vtk_every = (size_t)db["vtadapt_vtk_every"];
    vtk_dt = ((double)db["time_end"] - t0) / (size_t)db["vtadapt_vtk_snapshots"];
    vtk_next = t0 + vtk_dt;
    {
      std::string list = db["vtadapt_vtk_times"].get<std::string>();
      // every character that cannot belong to a number separates two times (the list starts
      // with a letter, e.g. "t1.178,1.2328", so that the input file reads it as a string)
      for(char& ch : list)
        if(!(std::isdigit(static_cast<unsigned char>(ch)) || ch == '.' || ch == 'e' || ch == 'E'
             || ch == '+' || ch == '-'))
          ch = ' ';
      std::istringstream is(list);
      double tv;
      while(is >> tv)
        if(tv > t0)
          vtk_times.push_back(tv);
      std::sort(vtk_times.begin(), vtk_times.end());
      if(!vtk_times.empty())
        Output::print("vtadapt_vtk_times: ", vtk_times.size(), " times");
    }
    if(!vtk_dir.empty())
      mkdir(vtk_dir.c_str(), 0755);   // exists already: no harm
    if(adaptive_mesh)
      system->estimate(estimator);
    write_vtk(adaptive_mesh);
  }
}

void VariationalAdaptiveTimeLoop::write_vtk(bool with_eta)
{
#ifdef __3D__
  // 3D: the nodal values x y z u m of every dof (write_nodal) in <dir>/<name>_NNNN.nodal, the
  // times in <dir>/<name>.times, the VTK file <dir>/<name>_NNNN.vtk (mesh, u_h at the vertices,
  // eta_K, mean edge length) and the collection <dir>/<name>.pvd
  std::ostringstream fn;
  fn << vtk_name << "_" << std::setw(4) << std::setfill('0') << vtk_count << ".nodal";
  std::string path = vtk_dir.empty() ? fn.str() : vtk_dir + "/" + fn.str();
  system->write_nodal(path);
  if(sample_n > 1)
  {
    std::string sp = path.substr(0, path.size() - 6) + ".samples";
    system->write_samples(sp, sample_n);
  }
  {
    // VTK file with the mesh, u_h at the vertices, eta_K (if evaluated) and the cell size
    std::string vp = path.substr(0, path.size() - 6) + ".vtk";
    std::vector<double> eta;
    if(with_eta)
    {
      eta.resize(system->get_collection()->GetN_Cells());
      for(size_t c = 0; c < eta.size(); ++c)
        eta[c] = estimator.get_eta_K(c);
    }
    system->write_vtk_3d(vp, with_eta ? &eta : nullptr);
    pvd << "    <DataSet timestep=\"" << std::setprecision(17) << system->get_time()
        << "\" file=\"" << fn.str().substr(0, fn.str().size() - 6) + ".vtk" << "\"/>\n";
    finish_pvd();
  }
  std::string tpath = (vtk_dir.empty() ? "" : vtk_dir + "/") + vtk_name + ".times";
  std::ofstream ts(tpath, vtk_count == 0 ? std::ios::trunc : std::ios::app);
  ts << vtk_count << " " << std::setprecision(17) << system->get_time() << " " << fn.str()
     << " " << mesh_name()
     << " " << system->get_collection()->GetN_Cells() << " " << system->get_n_dofs() << "\n";
  vtk_count++;
#else
  const TCollection* coll = system->get_collection();
  const int n_cells = coll->GetN_Cells();
  const std::vector<double>& u = system->solution();
  // points: the vertex dofs (P1: local dof k = vertex k; otherwise the first three local
  // dofs are not the vertices, and only the mesh and the cell data are written)
  std::vector<int> point(u.size(), -1), conn(3 * n_cells);
  std::vector<double> xy;
  std::vector<double> val;
  bool p1 = true;
  int np = 0;
  for(int c = 0; c < n_cells; ++c)
  {
    int nl;
    system->cell_dofs(c, nl);
    p1 = p1 && nl == 3 && coll->GetCell(c)->GetN_Vertices() == 3;
  }
  // higher order (P2, ...): u_h at the mesh vertices, evaluated in the cells (vertices shared)
  bool vertex_values = false;
  if(!p1 && n_cells > 0 && coll->GetCell(0)->GetN_Vertices() == 3)
  {
    double x0, y0;
    coll->GetCell(0)->GetVertex(0)->GetCoords(x0, y0);
    vertex_values = !std::isnan(system->value_in_cell(0, x0, y0));
  }
  std::map<const TVertex*, int> vid;
  if(!p1)
    point.assign(0, 0);
  std::vector<const TVertex*> verts;
  for(int c = 0; c < n_cells; ++c)
  {
    const TBaseCell* cell = coll->GetCell(c);
    int nl;
    const int* dof = system->cell_dofs(c, nl);
    for(int k = 0; k < 3; ++k)
    {
      const TVertex* v = cell->GetVertex(k);
      int id;
      if(p1)
      {
        if(point[dof[k]] < 0)
        {
          point[dof[k]] = np++;
          double x, y;
          v->GetCoords(x, y);
          xy.push_back(x);
          xy.push_back(y);
          val.push_back(u[dof[k]]);
        }
        id = point[dof[k]];
      }
      else if(vertex_values)
      {
        auto it = vid.find(v);
        if(it == vid.end())
        {
          double x, y;
          v->GetCoords(x, y);
          it = vid.emplace(v, np++).first;
          xy.push_back(x);
          xy.push_back(y);
          val.push_back(system->value_in_cell(c, x, y));
        }
        id = it->second;
      }
      else
      {
        id = np++;   // no sharing of vertices: cells written separately
        double x, y;
        v->GetCoords(x, y);
        xy.push_back(x);
        xy.push_back(y);
      }
      conn[3 * c + k] = id;
    }
  }
  std::ostringstream fn;
  fn << vtk_name << "_" << std::setw(4) << std::setfill('0') << vtk_count << ".vtk";
  std::string path = vtk_dir.empty() ? fn.str() : vtk_dir + "/" + fn.str();
  std::ofstream os(path);
  const double t = system->get_time();
  os << "# vtk DataFile Version 3.0\n" << vtk_name << " t = " << std::setprecision(17) << t
     << " dofs " << system->get_n_dofs() << "\nASCII\nDATASET UNSTRUCTURED_GRID\n";
  os << "FIELD FieldData 1\nTIME 1 1 double\n" << t << "\n";
  os << "POINTS " << np << " double\n" << std::setprecision(12);
  for(int i = 0; i < np; ++i)
    os << xy[2 * i] << " " << xy[2 * i + 1] << " 0\n";
  os << "CELLS " << n_cells << " " << 4 * n_cells << "\n";
  for(int c = 0; c < n_cells; ++c)
    os << "3 " << conn[3 * c] << " " << conn[3 * c + 1] << " " << conn[3 * c + 2] << "\n";
  os << "CELL_TYPES " << n_cells << "\n";
  for(int c = 0; c < n_cells; ++c)
    os << "5\n";
  os << "CELL_DATA " << n_cells << "\nSCALARS level int 1\nLOOKUP_TABLE default\n";
  for(int c = 0; c < n_cells; ++c)
    os << coll->GetCell(c)->GetGeoLevel() << "\n";
  if(with_eta)
  {
    os << "SCALARS eta_K double 1\nLOOKUP_TABLE default\n" << std::setprecision(8);
    for(int c = 0; c < n_cells; ++c)
      os << estimator.get_eta_K(c) << "\n";
  }
  if(p1 || vertex_values)
  {
    os << "POINT_DATA " << np << "\nSCALARS u double 1\nLOOKUP_TABLE default\n"
       << std::setprecision(15);
    for(int i = 0; i < np; ++i)
      os << val[i] << "\n";
  }
  pvd << "    <DataSet timestep=\"" << std::setprecision(17) << t << "\" file=\"" << fn.str()
      << "\"/>\n";
  vtk_count++;
  finish_pvd();   // rewritten after every file, so that it is complete if the run stops
#endif
}

void VariationalAdaptiveTimeLoop::finish_pvd()
{
  std::string path = (vtk_dir.empty() ? "" : vtk_dir + "/") + vtk_name + ".pvd";
  std::ofstream os(path);
  os << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\">\n"
        "  <Collection>\n" << pvd.str() << "  </Collection>\n</VTKFile>\n";
}

bool VariationalAdaptiveTimeLoop::adapt_mesh(bool initial, int& n_marked, int& n_coarsen)
{
#ifdef __3D__
  return adapt_mesh_3d(initial, n_marked, n_coarsen);
#else
  const TCollection* coll = system->get_collection();
  const int n_cells = coll->GetN_Cells();
  std::vector<bool> refine(n_cells, false), coarsen(n_cells, false);
  // speed-scaled tolerances: (max|b(t)| / max|b(t_0)|)^p, b_0 from the first call
  double scale = 1.0;
  if(speed_exponent > 0.0)
  {
    double b = system->convection_max(system->get_time());
    if(b0_max < 0.0)
      b0_max = b;
    if(b > 0.0 && b0_max > 0.0)
      scale = std::pow(b / b0_max, speed_exponent);
    else if(b < 0.0)
      ErrThrow("adaptive_tol_speed_exponent: this system cannot evaluate the convection");
  }
  tol_scale = scale;
  const double tol1 = this->tol1 * scale, tol2 = this->tol2 * scale;
  n_marked = n_coarsen = 0;
  if(bulk)
  {
    // Doerfler marking: cells sorted by eta_K; refine the largest until their share of
    // sum eta_K^2 reaches theta (cells at the maximal level count but are not refined), if
    // eta > bulk_tol |||u_h|||; coarsen the smallest while their share stays <= theta_c (with
    // adaptive_bulk_coarsen_gated only if eta < bulk_tol |||u_h|||)
    std::vector<double> e2(n_cells);
    double total = 0.0;
    for(int c = 0; c < n_cells; ++c)
      total += (e2[c] = std::pow(estimator.get_eta_K(c), 2));
    std::vector<int> order(n_cells);
    for(int c = 0; c < n_cells; ++c)
      order[c] = c;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return e2[a] > e2[b]; });
    const double norm = system->estimator_norm();
    if(norm <= 0.0)
      ErrThrow("adaptive_marking bulk: this system cannot compute the norm of u_h");
    bulk_ratio = std::sqrt(total) / norm;
    if(bulk_ratio > bulk_tol)
    {
      double cum = 0.0;
      for(int c : order)
      {
        if(cum >= bulk_theta * total)
          break;
        cum += e2[c];
        if(coll->GetCell(c)->GetGeoLevel() < max_level)
        {
          refine[c] = true;
          n_marked++;
        }
      }
    }
    if(coarsening && !initial && (!bulk_coarsen_gated || bulk_ratio < bulk_tol))
    {
      double cum = 0.0;
      for(auto it = order.rbegin(); it != order.rend(); ++it)
      {
        if(cum + e2[*it] > bulk_coarsen_theta * total)
          break;
        cum += e2[*it];
        if(!refine[*it])
        {
          coarsen[*it] = true;
          n_coarsen++;
        }
      }
    }
    Output::print("  bulk marking t ", system->get_time(), " eta ", std::sqrt(total), " |||u_h||| ",
                  norm, " ratio ", bulk_ratio, " refine ", n_marked, " coarsen ", n_coarsen);
  }
  for(int c = 0; c < n_cells && !bulk; ++c)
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
  auto new_system = factory(domain);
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
#endif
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
  os << std::scientific << std::setprecision(10) << t << " " << std::setprecision(6) << k << " " << eta_t << " "
     << system->get_collection()->GetN_Cells() << " " << system->get_n_dofs() << " " << eta;
  for(double v : e)
    os << " " << v;
  os << " " << nm << " " << nc << " " << step_iterations << " " << std::setprecision(4)
     << std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
            .count() - wall0
     ;
  if(probe)
    os << " " << std::setprecision(10) << system->point_value(probe_x);
  os << "\n";
  table << os.str();
  if(table_file.is_open())
    table_file << os.str() << std::flush;
}

double VariationalAdaptiveTimeLoop::propose(double k, double r) const
{
  const double p = sch.degree() + 1.0;
  if(r <= 0.0)
    return std::min(s_max * k, tau_max);
  double t_star;
  if(controller == "pc11" && n_hist >= 1)
    t_star = theta * std::pow(tolt * r_prev / (r * r), 1.0 / p) * k * k / tau_prev;
  else if(controller == "pid" && n_hist >= 2)
    t_star = theta * std::pow(tolt / r, 0.525 / p) * std::pow(r_prev / r, 0.225 / p)
             * std::pow(r_prev * r_prev / (r * r_prev2), 0.03 / p) * k;
  else
    t_star = theta * std::pow(tolt / r, 1.0 / p) * k;
  double t_new = std::min(s_max * k, std::max(s_min * k, t_star));
  return std::min(std::max(t_new, tau_min), tau_max);
}

void VariationalAdaptiveTimeLoop::run()
{
  const double T = db["time_end"];
  wall0 = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
            .count();
  while(system->get_time() < T - 1e-12)
  {
    double t = system->get_time();
    double k = std::min(tau, T - t);
    if(replay)
      for(double rt : replay_t)
        if(rt > t + replay_tol * std::max(1.0, T))   // times within replay_tol count as reached
        {
          k = std::min(k, rt - t);
          break;
        }
    system->solve_slab(t, k);
    step_iterations += system->slab_iterations();
    double eta_t = system->time_indicator();
    if(adaptive_time && eta_t > tolt && k > tau_min * (1 + 1e-12))
    {
      // elementary proposal from the rejected step (no history used)
      double t_star = theta * std::pow(tolt / eta_t, 1.0 / (sch.degree() + 1.0)) * k;
      tau = std::max(std::max(s_min * k, std::min(t_star, k)), tau_min);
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
      tau = propose(k, eta_t);
      // history of the accepted steps (a zero indicator carries no information)
      if(eta_t > 0.0)
      {
        r_prev2 = r_prev;
        r_prev = eta_t;
        tau_prev = k;
        n_hist++;
      }
      else
        n_hist = 0;
    }
    double eta = 0.0;
    int nm = 0, nc = 0;
    if(adaptive_mesh)
    {
      system->estimate(estimator);
      eta = estimator.get_estimated_global_error();
    }
    line(system->get_time(), k, eta_t, eta, system->errors(), nm, nc);
    step_iterations = 0;
    if(vtk)
    {
      const double tn = system->get_time();
      bool due = tn >= vtk_next - 1e-10 * std::max(1.0, std::abs(T)) || tn >= T - 1e-12
                 || (vtk_every > 0 && n_accepted % vtk_every == 0);
      if(!vtk_times.empty())
      {
        // only at the listed times (first accepted step at or after) and at T
        due = tn >= T - 1e-12;
        while(vtk_time_index < vtk_times.size()
              && tn >= vtk_times[vtk_time_index] - 1e-12 * std::max(1.0, std::abs(T)))
        {
          due = true;
          ++vtk_time_index;
        }
      }
      if(replay)
      {
        // snapshots exactly at the flagged times of the replayed run
        due = tn >= T - 1e-12;
        for(size_t i = 0; i < replay_t.size(); ++i)
          if(replay_snap[i] && std::abs(replay_t[i] - tn) < replay_tol * std::max(1.0, T))
            due = true;
      }
      if(due)
      {
        write_vtk(adaptive_mesh);
        while(vtk_next <= tn + 1e-10 * std::max(1.0, std::abs(T)))
          vtk_next += vtk_dt;
      }
    }
#ifdef __3D__
    if(replay)
      for(size_t i = 0; i < replay_t.size(); ++i)
        if(std::abs(replay_t[i] - system->get_time()) < replay_tol * std::max(1.0, T)
           && replay_mesh[i] != "-" && system->get_time() < T - 1e-12)
        {
          system->estimate(estimator);   // the discrete derivative d for the transfer
          n_remesh++;
          switch_mesh_3d(replay_mesh[i], false, replay_tau[i]);
        }
#endif
    // no adaptation after the last step (the final state stays the one in the table)
    if(adaptive_mesh && n_accepted % mesh_every == 0 && system->get_time() < T - 1e-12)
    {
      bool changed = adapt_mesh(false, nm, nc);
      // restart of the controller: the indicator of the steps before the change belongs to
      // another discrete problem; the next step from the elementary controller
      if(changed && restart_after_remesh)
        n_hist = 0;
    }
  }
  system->print_statistics();
  Output::print("VariationalAdaptiveTimeLoop: ", n_accepted, " accepted and ", n_rejected,
                " rejected steps, ", system->get_collection()->GetN_Cells(), " cells at the end");
}



std::string VariationalAdaptiveTimeLoop::mesh_name() const
{
  if(!current_mesh.empty())
    return current_mesh;
  if(n_remesh == 0)
    return db.contains("geo_file") ? db["geo_file"].get<std::string>() : std::string("initial");
  std::ostringstream os;
  std::string dir = db["adaptive3d_mesh_dir"].get<std::string>();
  os << (dir.empty() ? "" : dir + "/") << "mesh_" << std::setw(4) << std::setfill('0')
     << n_remesh << ".mesh";
  return os.str();
}

#ifdef __3D__
bool VariationalAdaptiveTimeLoop::adapt_mesh_3d(bool initial, int& n_marked, int& n_coarsen)
{
  const TCollection* coll = system->get_collection();
  const int n_cells = coll->GetN_Cells();
  n_marked = n_coarsen = 0;
  // cell sizes (mean edge length) and vertex numbers
  std::vector<double> size(n_cells);
  std::map<const TVertex*, int> vid;
  std::vector<std::array<int, 4>> cv(n_cells);
  std::vector<std::array<double, 12>> X(n_cells);
  for(int c = 0; c < n_cells; ++c)
  {
    TBaseCell* cell = coll->GetCell(c);
    if(cell->GetN_Vertices() != 4)
      ErrThrow("3D adaptivity: tetrahedral meshes only");
    for(int v = 0; v < 4; ++v)
    {
      const TVertex* vx = cell->GetVertex(v);
      vx->GetCoords(X[c][3 * v], X[c][3 * v + 1], X[c][3 * v + 2]);
      auto it = vid.find(vx);
      if(it == vid.end())
        it = vid.emplace(vx, (int)vid.size()).first;
      cv[c][v] = it->second;
    }
    double s = 0.0;
    for(int a = 0; a < 4; ++a)
      for(int b = a + 1; b < 4; ++b)
        s += std::sqrt(std::pow(X[c][3 * a] - X[c][3 * b], 2)
                       + std::pow(X[c][3 * a + 1] - X[c][3 * b + 1], 2)
                       + std::pow(X[c][3 * a + 2] - X[c][3 * b + 2], 2));
    size[c] = s / 6.0;
  }
  // marking (as in 2D: tolerance TOL1 / TOL2 or bulk; the bulk stop criterion needs the norm of
  // u_h and is used only if adaptive_bulk_tol > 0 and the system provides it)
  std::vector<char> refine(n_cells, 0), coarsen(n_cells, 0);
  const double ref_limit = 1.25 * hmin3d;   // cells that cannot be halved any more
  if(bulk)
  {
    std::vector<double> e2(n_cells);
    double total = 0.0;
    for(int c = 0; c < n_cells; ++c)
      total += (e2[c] = std::pow(estimator.get_eta_K(c), 2));
    std::vector<int> order(n_cells);
    for(int c = 0; c < n_cells; ++c)
      order[c] = c;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return e2[a] > e2[b]; });
    bool do_refine = true;
    double norm = system->estimator_norm();
    if(norm > 0.0)
    {
      bulk_ratio = std::sqrt(total) / norm;
      if(bulk_tol > 0.0)
        do_refine = bulk_ratio > bulk_tol;
    }
    if(do_refine)
    {
      double cum = 0.0;
      for(int c : order)
      {
        if(cum >= bulk_theta * total)
          break;
        cum += e2[c];
        if(size[c] > ref_limit)
        {
          refine[c] = 1;
          n_marked++;
        }
      }
    }
    if(coarsening && !initial)
    {
      double cum = 0.0;
      for(auto it = order.rbegin(); it != order.rend(); ++it)
      {
        if(cum + e2[*it] > bulk_coarsen_theta * total)
          break;
        cum += e2[*it];
        if(!refine[*it] && size[*it] < hmax3d / 1.25)
        {
          coarsen[*it] = 1;
          n_coarsen++;
        }
      }
    }
  }
  else
  {
    const double tol1 = this->tol1 * tol_scale, tol2 = this->tol2 * tol_scale;
    for(int c = 0; c < n_cells; ++c)
    {
      const double eta_K = estimator.get_eta_K(c);
      if(eta_K > tol1 && size[c] > ref_limit)
      {
        refine[c] = 1;
        n_marked++;
      }
      else if(coarsening && !initial && eta_K < tol2 && size[c] < hmax3d / 1.25)
      {
        coarsen[c] = 1;
        n_coarsen++;
      }
    }
  }
  if(bulk)
    Output::print("  bulk marking (3D) t ", system->get_time(), " eta / |||u_h||| ", bulk_ratio,
                  " refine ", n_marked, " coarsen ", n_coarsen);
  if(n_marked == 0 && n_coarsen < coarsen_fraction * n_cells)
    return false;
  // size field: target per cell, minimum over the cells at each vertex
  std::vector<double> hv(vid.size(), 1e300);
  for(int c = 0; c < n_cells; ++c)
  {
    double target = size[c] * (refine[c] ? 0.5 : (coarsen[c] ? 2.0 : 1.0));
    target = std::min(std::max(target, hmin3d), hmax3d);
    for(int v = 0; v < 4; ++v)
      hv[cv[c][v]] = std::min(hv[cv[c][v]], target);
  }
  std::string dir = db["adaptive3d_mesh_dir"].get<std::string>();
  if(!dir.empty())
    mkdir(dir.c_str(), 0755);
  std::ostringstream base;
  base << (dir.empty() ? "" : dir + "/") << "mesh_" << std::setw(4) << std::setfill('0')
       << ++n_remesh;
  const std::string size_file = base.str() + ".size", mesh_file = base.str() + ".mesh";
  {
    std::ofstream os(size_file);
    os << std::setprecision(10);
    for(int c = 0; c < n_cells; ++c)
    {
      for(int k = 0; k < 12; ++k)
        os << X[c][k] << " ";
      for(int v = 0; v < 4; ++v)
        os << hv[cv[c][v]] << (v < 3 ? " " : "\n");
    }
  }
  std::ostringstream cmd;
  cmd << db["adaptive3d_remesh_command"].get<std::string>() << " " << mesh_file << " "
      << std::setprecision(10) << hmax3d << " " << size_file;
  double w0 = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
                .count();
  int rc = std::system(cmd.str().c_str());
  if(rc != 0)
    ErrThrow("3D adaptivity: the remesh command failed (", rc, "): ", cmd.str());
  std::remove(size_file.c_str());
  switch_mesh_3d(mesh_file, initial);
  double w1 = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
                .count();
  Output::print<2>("adaptive (3D): ", n_marked, " refine, ", n_coarsen, " coarsen; new mesh ",
                   mesh_file, ": ", system->get_collection()->GetN_Cells(), " cells, ",
                   system->get_n_dofs(), " dofs (", w1 - w0, " s)");
  return true;
}

void VariationalAdaptiveTimeLoop::switch_mesh_3d(const std::string& mesh_file, bool initial,
                                                 double transfer_tau)
{
  ParameterDatabase ddb = TDomain::default_domain_parameters();
  ddb.merge(db, false);
  ddb["geo_file"].set<std::string>(mesh_file, false);
  ddb["boundary_file"].set<std::string>("none", false);
  ddb["refinement_n_initial_steps"] = (size_t)0;
  domains3d.emplace_back(new TDomain(ddb));
  domains3d.back()->refine_and_get_hierarchy_of_collections(ddb);
  double t = system->get_time();
  auto new_system = factory(*domains3d.back());
  if(initial)
    new_system->initialize(t);
  else
  {
    new_system->copy_from(*system);
    if(transfer_tau > 0.0)
      new_system->set_transfer_step(transfer_tau);
    new_system->transfer_from(*system, t);
  }
  system = std::move(new_system);
  // the old domains are not referenced any more
  while(domains3d.size() > 1)
    domains3d.erase(domains3d.begin());
  current_mesh = mesh_file;
}
#endif
