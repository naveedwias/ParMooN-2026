/**
 * Test of TimeConvectionDiffusion_VariationalAFC / SpaceTimeAFC (cGP / dG in time with algebraic
 * stabilisation), following the checklist of the galerkit handoff (Sect. 12):
 *  1. reference L2 errors of galerkit (feature/afc-variational-time) on the translating Gaussian,
 *     h = 1/16, tau = h/2, T = 0.4 (nodal agreement with galerkit was checked to <= 3e-8 with
 *     scripts/convection_diffusion/time_dependent/variational_time/compare_galerkit.py; the L2 values below are ParMooN's own quadrature);
 *  2. stage 2 with every theta = 1 equals stage 1 (lumped mass, and consistent mass);
 *  3. discrete maximum principle at the time nodes: rotating bodies, h = 1/16, 25 steps per
 *     revolution, T = 0.8: stage 2 within [0, 1] up to 1e-8 for all six spatial methods, while
 *     stage 1 violates the bounds;
 *  4. limiting towards low order: bounds hold for large tau (0.05, 1, 20).
 */
#include "Database.h"
#include "Domain.h"
#include "Example_TimeCD2D.h"
#include "LocalAssembling.h"
#include "ParMooN.h"
#include "TimeConvectionDiffusion_VariationalAFC.h"
#include "TimeDiscretizations.h"

#include <cmath>
#include <map>

namespace
{
ParameterDatabase base_db(int example, int refinements)
{
  ParameterDatabase db = ParameterDatabase::parmoon_default_database();
  db.merge(Example2D::default_example_database());
  db.merge(TimeDiscretization::default_TimeDiscretization_database());
  db.merge(TimeConvectionDiffusion_VariationalAFC<2>::default_database());
  db.add("boundary_file", "Default_UnitSquare", "");
  db.add("geo_file", "TwoTriangles", "", {"UnitSquare", "TwoTriangles"});
  db.add("refinement_n_initial_steps", (size_t)refinements, "");
  db["example"] = example;
  db["problem_type"] = 2;
  return db;
}

struct Run
{
  std::vector<double> u;
  std::array<double, 4> err;
  SpaceTimeAFC::RunResult res;
};

Run run(const ParameterDatabase& db)
{
  TDomain domain(db);
  domain.refine_and_get_hierarchy_of_collections(db);
  Example_TimeCD2D example(db);
  TimeConvectionDiffusion_VariationalAFC<2> tcd(domain, db, example);
  tcd.solve();
  tcd.output();
  return Run{tcd.solution(), tcd.errors(), tcd.result()};
}

ParameterDatabase gaussian(const std::string& stab, const std::string& scheme = "dg1")
{
  ParameterDatabase db = base_db(17, 4);
  db["diffusion_coefficient"] = 1e-4;
  db["translating_sigma"] = 0.1;
  db["time_end"] = 0.4;
  db["time_step_length"] = 0.5 / 16;
  db["vtafc_scheme"].set<std::string>(scheme, false);  // cgp<k> / dg<k>: no fixed range
  db["vtafc_stabilisation"] = stab;
  return db;
}

void check_close(const std::string& what, double v, double ref, double rtol)
{
  Output::print(what, ": ", v, " (reference ", ref, ")");
  if(std::abs(v - ref) > rtol * std::abs(ref))
    ErrThrow(what, ": ", v, " differs from the reference ", ref);
}

double max_diff(const std::vector<double>& a, const std::vector<double>& b)
{
  double m = 0.0;
  for(size_t i = 0; i < a.size(); ++i)
    m = std::max(m, std::abs(a[i] - b[i]));
  return m;
}
} // namespace

int main(int, char**)
{
  parmoon::parmoon_initialize();
  // 1. reference values (galerkit, h = 1/16; the handoff tables: 6.69e-2, 6.43e-2, 3.76e-2,
  //    4.27e-2, 2.39e-2, 8.58e-2)
  {
    check_close("L2 SMUAS stage 1", run(gaussian("smuas")).err[0], 6.68611e-02, 1e-4);
    check_close("L2 BJK stage 1", run(gaussian("bjk")).err[0], 6.42649e-02, 1e-4);
    ParameterDatabase db = gaussian("bjk");
    db["vtafc_limiting"] = "spacetime";
    db["vtafc_relax"] = "smooth1";
    db["vtafc_gamma_t"] = 4.0;
    db["vtafc_mass"] = "consistent";
    db["vtafc_relax_space"] = "smooth";
    Run r = run(db);
    check_close("L2 BJK S2-MR", r.err[0], 3.76257e-02, 1e-4);
    if(!r.res.not_converged.empty())
      ErrThrow("BJK S2-MR: Newton did not converge in ", r.res.not_converged.size(), " steps");
    db = gaussian("smuas");
    db["vtafc_limiting"] = "low";
    db["vtafc_mass"] = "consistent";
    db["vtafc_relax"] = "smooth1";
    check_close("L2 LOW", run(db).err[0], 4.27367e-02, 1e-4);
    db = gaussian("none");
    db["vtafc_mass"] = "consistent";
    check_close("L2 Galerkin M_C", run(db).err[0], 2.39279e-02, 1e-4);
    check_close("L2 Galerkin M_L", run(gaussian("none")).err[0], 8.58207e-02, 1e-4);
  }
  // 2. stage 2 with theta = 1 equals stage 1 (dG(1), cGP(2); lumped and consistent mass)
  for(std::string scheme : {"dg1", "cgp2"})
    for(std::string mass : {"lumped", "consistent"})
    {
      ParameterDatabase db = gaussian("bjk", scheme);
      db["vtafc_mass"] = mass;
      Run s1 = run(db);
      db["vtafc_limiting"] = "spacetime";
      db["vtafc_limit_time"] = false;
      Run s2 = run(db);
      double dmax = max_diff(s1.u, s2.u);
      Output::print("stage 2 (theta = 1) - stage 1, ", scheme, ", ", mass, ": ", dmax);
      if(dmax > 1e-8)
        ErrThrow("stage 2 with theta = 1 differs from stage 1 by ", dmax);
    }
  // 3. discrete maximum principle at the time nodes (rotating bodies)
  {
    auto rot = [](const std::string& stab, const std::string& limiting)
    {
      ParameterDatabase db = base_db(3, 4);
      db["time_end"] = 0.8;
      db["time_step_length"] = 2 * M_PI / 25;
      db["vtafc_stabilisation"] = stab;
      db["vtafc_limiting"] = limiting;
      db["vtafc_bounds_given"] = true;
      db["vtafc_bound_lo"] = 0.0;
      db["vtafc_bound_hi"] = 1.0;
      return run(db).res;
    };
    SpaceTimeAFC::RunResult s1 = rot("smuas", "space");
    double v1 = std::max(s1.max_overshoot, s1.max_undershoot);
    Output::print("rotating bodies, stage 1 SMUAS: violation ", v1);
    if(v1 < 1e-4)
      ErrThrow("stage 1 was expected to violate the bounds in time (", v1, ")");
    for(std::string stab : {"bjk", "kuzmin", "mc", "muas", "smuas", "bbk"})
    {
      SpaceTimeAFC::RunResult s2 = rot(stab, "spacetime");
      double v2 = std::max(s2.max_overshoot, s2.max_undershoot);
      Output::print("rotating bodies, stage 2 ", stab, ": violation ", v2, ", not converged ",
                    s2.not_converged.size());
      if(v2 > 1e-8)
        ErrThrow("stage 2 with ", stab, " violates the bounds by ", v2);
    }
  }
  // 4. limiting towards low order: bounds for every tau
  for(double tau : {0.05, 1.0, 20.0})
  {
    ParameterDatabase db = base_db(3, 3);
    db["time_end"].set<double>(tau, false);
    db["time_step_length"].set<double>(tau, false);
    db["vtafc_scheme"].set<std::string>("cgp2", false);
    db["vtafc_limiting"] = "low";
    db["vtafc_bounds_given"] = true;
    db["vtafc_bound_lo"] = 0.0;
    db["vtafc_bound_hi"] = 1.0;
    SpaceTimeAFC::RunResult r = run(db).res;
    double v = std::max(std::max(r.max_overshoot, r.max_undershoot), r.low_order_violation);
    Output::print("low, tau = ", tau, ": violation ", v);
    if(v > 1e-12)
      ErrThrow("limit to low order: bounds violated by ", v, " for tau = ", tau);
  }
  Output::print("tcd2d_vtafc_test: ok");
  parmoon::parmoon_finalize();
}
