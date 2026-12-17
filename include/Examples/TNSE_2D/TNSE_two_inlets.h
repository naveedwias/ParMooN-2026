// =============================================================================
// Channel with two inlets and an obstacle (Example_TimeNSE2D 38), a
// time-dependent Navier-Stokes example without known solution for the adaptive
// SUPG/PSPG/grad-div program tnse2d_adaptive_spg.
//
// Domain and boundary components: scripts/navier_stokes/time_dependent/make_two_inlets_mesh.py, default
// (0, 5) x (0, 1) without the disk of radius 0.1 around (1, 0.5):
//   0 bottom wall, 1 outlet x = 5 (do-nothing), 2 top wall,
//   3, 5, 7 short parts of the left wall x = 0,
//   4 inlet A  (x = 0, y in (0.52, 0.98)),  6 inlet B  (x = 0, y in (0.02, 0.48)),
//   8 obstacle (circle on the centre line, no-slip).
//
// Inflow: u = (g(t) 6 s (1 - s), 0) with the parameter s in [0, 1] along the
// inlet (mean velocity U g(t)), on
//   inlet A: g_A(t) = U S(t / t_r) (1 - S((t - t_1)/(t_2 - t_1))),
//   inlet B: g_B(t) = U S((t - t_1)/(t_2 - t_1)),
//   S(tau) = tau^3 (10 - 15 tau + 6 tau^2) on [0, 1], 0 before, 1 after (C^2),
// the same switch function as the layer-switch examples 36, 37. The flow
// starts from rest (u_0 = 0, compatible with g_A(0) = 0), inlet A is ramped up
// on [0, t_r]; on [t_1, t_2] inlet A is closed and inlet B opened. Both inlets
// have the same width, so the total inflow is constant during the switch and
// only its position changes.
//
// Observed behaviour (input file tnse2d_adaptive_spg_two_inlets.dat, Re_D =
// 200): in phase A the jet from inlet A runs above the obstacle as a free
// shear layer that rolls up into vortices and reattaches at x ~ 2.5; the half
// of the channel behind the closed inlet acts as a backward-facing step, and
// the obstacle sits in its recirculation zone with a trapped vortex behind it
// (no periodic shedding off the obstacle; c_L ~ -0.24 at t = 4). During the
// switch the jet, its shear layer and the recirculation zone move to the
// other half of the channel and c_L changes sign. Phase B is not the mirror
// image of phase A: jet B passes close below the obstacle, vortices roll up
// over its top, and drag and lift oscillate with period ~ 1.8 (c_L between
// about 0 and 0.86 for t in (10, 14)). The step size varies between ~6e-4 and
// ~2e-2 throughout; the number of cells grows from 616 to ~6200 (coarsening
// by the predicted parent indicator, 6900 with the old rule) and the mesh does
// not release the region of the old jet: in phase B vortices fill the whole
// channel, so no region becomes quiet after the switch. (A first design with a narrow inlet A in
// front of the obstacle at (1, 0.75) was discarded: the jet bent below it.)
//
// Setup and results of all runs with figures: documentation/TWO_INLETS_EXAMPLE.md.
//
// Parameters (input file): two_inlets_velocity U (default 1), two_inlets_ramp
// t_r (1), two_inlets_switch_start t_1 (6), two_inlets_switch_end t_2 (8);
// nu = 1/reynolds_number (Re_D = U D / nu with D = 0.2: reynolds_number 500 gives
// Re_D = 100). f = 0. Quantities of interest: drag and lift on component 8
// (tnse_obstacle_component: 8).
// =============================================================================

namespace two_inlets_parameters
{
  double U = 1., t_r = 1., t_1 = 6., t_2 = 8.;
}

void set_two_inlets_parameters(double U, double t_r, double t_1, double t_2)
{
  if(t_r <= 0. || t_2 <= t_1)
    ErrThrow("two inlets example: need two_inlets_ramp > 0 and "
             "two_inlets_switch_end > two_inlets_switch_start");
  two_inlets_parameters::U = U;
  two_inlets_parameters::t_r = t_r;
  two_inlets_parameters::t_1 = t_1;
  two_inlets_parameters::t_2 = t_2;
}

void ExampleFile()
{
  using namespace two_inlets_parameters;
  Output::print("Example: TNSE_two_inlets.h, U = ", U, ", ramp on [0, ", t_r,
                "], switch A -> B on [", t_1, ", ", t_2, "]");
}

// S(tau), C^2 switch from 0 to 1 on [0, 1]
double two_inlets_S(double tau)
{
  if(tau <= 0.)
    return 0.;
  if(tau >= 1.)
    return 1.;
  return tau*tau*tau*(10. - 15.*tau + 6.*tau*tau);
}

double inflow_factor_A(double t)
{
  using namespace two_inlets_parameters;
  return U*two_inlets_S(t/t_r)*(1. - two_inlets_S((t - t_1)/(t_2 - t_1)));
}

double inflow_factor_B(double t)
{
  using namespace two_inlets_parameters;
  return U*two_inlets_S((t - t_1)/(t_2 - t_1));
}

auto& ExactU1 = unknown_solution_2d;
auto& ExactU2 = unknown_solution_2d;
auto& ExactP = unknown_solution_2d;

void InitialU1(double, double, double *values) { values[0] = 0.; }
void InitialU2(double, double, double *values) { values[0] = 0.; }
void InitialP(double, double, double *values) { values[0] = 0.; }

void BoundCondition(int i, double, BoundCond &cond)
{
  cond = (i == 1) ? NEUMANN : DIRICHLET;
}

void U1BoundValue(int BdComp, double s, double &value)
{
  const double t = TDatabase::TimeDB->CURRENTTIME;
  switch(BdComp)
  {
    case 4:
      value = inflow_factor_A(t)*6.*s*(1. - s);
      break;
    case 6:
      value = inflow_factor_B(t)*6.*s*(1. - s);
      break;
    case 0: case 1: case 2: case 3: case 5: case 7: case 8:
      value = 0.;
      break;
    default:
      ErrThrow("two inlets example: wrong boundary component ", BdComp);
  }
}

void U2BoundValue(int BdComp, double, double &value)
{
  if(BdComp < 0 || BdComp > 8)
    ErrThrow("two inlets example: wrong boundary component ", BdComp);
  value = 0.;
}

void LinCoeffs(int n_points, const double *, const double *,
               const double *const*, double **coeffs)
{
  const double nu = 1./TDatabase::ParamDB->RE_NR;
  for(int i = 0; i < n_points; i++)
  {
    coeffs[i][0] = nu;
    coeffs[i][1] = 0.;   // f1
    coeffs[i][2] = 0.;   // f2
    coeffs[i][3] = 0.;   // div u
    coeffs[i][4] = 0.;
    coeffs[i][5] = 0.;
    coeffs[i][6] = 0.;
  }
}
