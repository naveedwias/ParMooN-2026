#include <Domain.h>
#include <Database.h>
#include "NavierStokes.h"
#include <Example_NSE2D.h>
#include <Chrono.h>
#include <LoopInfo.h>
#include <ParameterDatabase.h>
#include "ParMooN.h"
#include <chrono>
#include <unistd.h>

int main(int argc, char* argv[])
{
  Chrono timer; // start a stopwatch which measures time spent in program parts
  
  parmoon::parmoon_initialize(argc, argv);
  ParameterDatabase parmoon_db = ParameterDatabase::parmoon_default_database();
  parmoon_db.merge(NavierStokes<2>::default_nse_database());
  parmoon_db.add("shishkin_tau", -1.0,
                 "Width of the fine part of a piecewise uniform Shishkin mesh "
                 "for a layer at x = 1 on the unit square. A value in (0, 1/2] "
                 "replaces the initial mesh by TDomain::QuadShishkin(1 - tau, "
                 "0.5), a 2 x 2 macro mesh split at x = 1 - tau and y = 1/2; "
                 "after refinement_n_initial_steps = L uniform refinements it "
                 "has N = 2^(L+1) cells per direction, N/2 of them in "
                 "[1 - tau, 1]. Needs geo_file UnitSquare and boundary_file "
                 "Default_UnitSquare. A value <= 0 (default) leaves the mesh "
                 "unchanged.", -1.0, 0.5);
  parmoon_db.read(argv[1]);
  
  bool linear_problem = (parmoon_db["problem_type"].is(3)
                         || parmoon_db["problem_type"].is(7));
  TDatabase::ParamDB->INTERNAL_PROBLEM_LINEAR = linear_problem;
  
  TDomain domain(parmoon_db);

  // optional piecewise uniform Shishkin mesh (layer at x = 1)
  double shishkin_tau = parmoon_db["shishkin_tau"];
  if(shishkin_tau > 0)
  {
    std::string geo_file = parmoon_db["geo_file"];
    std::string boundary_file = parmoon_db["boundary_file"];
    if(geo_file != "UnitSquare" || boundary_file != "Default_UnitSquare")
      ErrThrow("shishkin_tau > 0 needs geo_file UnitSquare and boundary_file "
               "Default_UnitSquare");
    domain.QuadShishkin(1.0 - shishkin_tau, 0.5);
    int n_steps = parmoon_db["refinement_n_initial_steps"];
    int N = 2 << n_steps; // cells per direction after refinement
    Output::print("Shishkin mesh: tau = ", shishkin_tau, ", N = ", N,
                  ", h_fine = ", 2. * shishkin_tau / N, ", h_coarse = ",
                  2. * (1. - shishkin_tau) / N);
  }
  
  // possibly change parameters in the database, if they are not meaningful now
  check_parameters_consistency_NSE(parmoon_db);
  
  // Choose and construct example.
  Example_NSE2D example(parmoon_db);

  // refine grid
  domain.refine_and_get_hierarchy_of_collections(parmoon_db, example.get_bc(0));
  
  // write grid into an Postscript file
  if(parmoon_db["output_write_ps"])
    domain.PS("Domain.ps", It_Finest, 0);
  
  // wall-clock times (std::chrono::steady_clock) of setup (spaces, matrix
  // structures), assembly and solve; printed as one line 'PILOT_TIMING ...'
  using clock = std::chrono::steady_clock;
  auto seconds = [](clock::time_point a, clock::time_point b)
  { return std::chrono::duration<double>(b - a).count(); };
  auto t_setup = clock::now();
  // create an object of the Navier-Stokes class
  NavierStokes<2> ns(domain, parmoon_db);
  auto t_assemble = clock::now();
  ns.assemble_linear_terms();
  auto t_assembled = clock::now();
  double time_solve = 0.;
  double time_assemble_nl = 0.;
  // if solution was not zero up to here, you should call 
  //ns.assemble_nonlinear_term();
  
  // Routines for periodic boundary conditions (for example Brinkman_Riverbed.h)
  if(parmoon_db["example"].is(15))
  {
    ns.findPeriodicDOFs(0.0, 2.0);
    ns.checkPeriodicDOFs();
    ns.makePeriodicBoundary();
  }

  ns.stop_it(0);
  
  LoopInfo<Residuals> loop_info("nonlinear");
  loop_info.print_time_every_step = true;
  loop_info.verbosity_threshold = 1; // full verbosity
  loop_info.print(0, ns.get_residuals());
  
  timer.restart_and_print("setting up spaces, matrices, linear assemble");
  
  //======================================================================
  // nonlinear loop
  // in function 'stopIt' termination condition is checked
  for(unsigned int k = 1;; k++)
  {
    Output::print<3>(); // new line for a new nonlinear iteration
    auto t0 = clock::now();
    ns.solve();
    time_solve += seconds(t0, clock::now());
    
    //no nonlinear iteration for Stokes or Brinkman problems
    if(linear_problem)
      break;
    
    t0 = clock::now();
    ns.assemble_nonlinear_term();
    time_assemble_nl += seconds(t0, clock::now());
    
    if(ns.stop_it(k))
    {
      loop_info.finish(k, ns.get_residuals());
      break;
    }
    else
      loop_info.print(k, ns.get_residuals());
  } // end for k
  
  timer.restart_and_print("solving procedure");
  {
    char host[256] = "unknown";
    gethostname(host, sizeof(host) - 1);
    double time_assembly = seconds(t_assemble, t_assembled) + time_assemble_nl;
    Output::print(std::setprecision(6), "PILOT_TIMING setup_s=",
                  seconds(t_setup, t_assemble), " assembly_s=", time_assembly,
                  " solve_s=", time_solve, " assembly_plus_solve_s=",
                  time_assembly + time_solve, " host=", host);
  }
  
  ns.output();
  
  timer.print_total_time("complete NSE2D_ParMooN program");
  
  parmoon::parmoon_finalize();
}
