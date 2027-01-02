// =============================================================================
// Cross channel with a square obstacle and two switched inlets
// (Example_TimeNSE2D 39), a time-dependent Navier-Stokes example without known
// solution for the adaptive SUPG/PSPG/grad-div program tnse2d_adaptive_spg.
// Geometry and data from the hand sketch "tnse_example.pdf" (DAEDALUS RTG 2433),
// written out in galerkit-latex navier_stokes/cross_channel/cross_channel_setup.tex.
//
// Domain and boundary components: scripts/navier_stokes/time_dependent/make_cross_channel_mesh.py, default
//   Omega = ((-a, a) x (-w, w) u (-w, w) x (-a, a)) \ [-s, s]^2,  a = 3, w = 1, s = 0.25,
// a horizontal and a vertical channel of width 2 crossing at the origin with the
// square obstacle (side D = 0.5) in the crossing. Components (outer boundary
// counterclockwise from (-a, -w), obstacle clockwise from (-s, -s)):
//    0, 1, 3, 4, 6, 7, 9, 10  walls (no-slip)
//    2  outlet 2  y = -a       (do-nothing)       8  inlet 2  y =  a
//    5  outlet 1  x =  a       (do-nothing)      11  inlet 1  x = -a
//   12-15  obstacle sides x = -s, y = s, x = s, y = -s (no-slip)
// Every component is a straight line, parametrized by s in [0, 1] from its start
// to its end point; on both inlets y/w resp. x/w = 1 - 2s, so the parabolic
// profile 1 - (y/w)^2 resp. 1 - (x/w)^2 is 4 s (1 - s) for every width w.
//
// Inflow (maximum velocity U, sketch: U = 1, t_1 = 1/2, t_2 = 3/2, T = 2):
//   inlet 1:  u = U g_1(t) 4 s (1 - s) (1, 0)    (to the right),
//   inlet 2:  u = U g_2(t) 4 s (1 - s) (0, -1)   (downwards),
//   g_1(t) = R(t) on [0, t_1),  R(t) cos^2(pi/2 (t - t_1)/(t_2 - t_1)) on [t_1, t_2],  0 after,
//   g_2(t) = 0 before t_1,      sin^2(pi/2 (t - t_1)/(t_2 - t_1)) on [t_1, t_2],      1 after,
// with the optional start-up ramp R(t) = S(t/t_r), S(tau) = tau^3 (10 - 15 tau + 6 tau^2)
// (C^2), R = 1 for t_r = 0. Without the ramp (t_r = 0, as in the sketch) the inflow
// is switched on at t = 0 against the initial value u_0 = 0 (impulsive start).
// The ramp must end before the switch (t_r <= t_1). For t >= t_r: g_1 + g_2 = 1, so
// the inflow rate (4/3) U w is constant and only its position changes; how it
// splits between the two outlets is not prescribed. g_1, g_2 are C^1 in time.
//
// Parameters (input file): cross_channel_velocity U (default 1), cross_channel_ramp
// t_r (0), cross_channel_switch_start t_1 (0.5), cross_channel_switch_end t_2 (1.5);
// nu = 1/reynolds_number (Re_D = U D / nu with D = 0.5: reynolds_number 100 gives
// Re_D = 50). f = 0. Drag and lift on the obstacle: tnse_obstacle_component: 12,
// tnse_obstacle_n_components: 4, tnse_force_scale: 2/(U^2 D) = 4 for U = 1.
// =============================================================================

namespace cross_channel_parameters
{
  double U = 1., t_r = 0., t_1 = 0.5, t_2 = 1.5;
}

void set_cross_channel_parameters(double U, double t_r, double t_1, double t_2)
{
  if(t_r < 0. || t_2 <= t_1 || t_r > t_1)
    ErrThrow("cross channel example: need 0 <= cross_channel_ramp <= "
             "cross_channel_switch_start < cross_channel_switch_end");
  cross_channel_parameters::U = U;
  cross_channel_parameters::t_r = t_r;
  cross_channel_parameters::t_1 = t_1;
  cross_channel_parameters::t_2 = t_2;
}

void ExampleFile()
{
  using namespace cross_channel_parameters;
  Output::print("Example: TNSE_cross_channel.h, U = ", U, ", ramp on [0, ", t_r,
                "], switch inlet 1 -> inlet 2 on [", t_1, ", ", t_2, "]");
  if(t_r == 0.)
    Output::print("cross channel: no start-up ramp, inflow switched on at t = 0 "
                  "against u_0 = 0");
}

// C^2 ramp from 0 to 1 on [0, 1]
double cross_channel_S(double tau)
{
  if(tau <= 0.)
    return 0.;
  if(tau >= 1.)
    return 1.;
  return tau*tau*tau*(10. - 15.*tau + 6.*tau*tau);
}

double cross_channel_ramp(double t)
{
  using namespace cross_channel_parameters;
  return t_r > 0. ? cross_channel_S(t/t_r) : 1.;
}

// fraction of the switch interval passed, in [0, 1]
double cross_channel_switch_phase(double t)
{
  using namespace cross_channel_parameters;
  if(t <= t_1)
    return 0.;
  if(t >= t_2)
    return 1.;
  return (t - t_1)/(t_2 - t_1);
}

double inflow_factor_1(double t)
{
  const double c = std::cos(0.5*M_PI*cross_channel_switch_phase(t));
  return cross_channel_parameters::U*cross_channel_ramp(t)*c*c;
}

double inflow_factor_2(double t)
{
  const double s = std::sin(0.5*M_PI*cross_channel_switch_phase(t));
  return cross_channel_parameters::U*s*s;
}

auto& ExactU1 = unknown_solution_2d;
auto& ExactU2 = unknown_solution_2d;
auto& ExactP = unknown_solution_2d;

void InitialU1(double, double, double *values) { values[0] = 0.; }
void InitialU2(double, double, double *values) { values[0] = 0.; }
void InitialP(double, double, double *values) { values[0] = 0.; }

void BoundCondition(int i, double, BoundCond &cond)
{
  cond = (i == 2 || i == 5) ? NEUMANN : DIRICHLET;
}

void U1BoundValue(int BdComp, double s, double &value)
{
  if(BdComp < 0 || BdComp > 15)
    ErrThrow("cross channel example: wrong boundary component ", BdComp);
  const double t = TDatabase::TimeDB->CURRENTTIME;
  value = (BdComp == 11) ? inflow_factor_1(t)*4.*s*(1. - s) : 0.;
}

void U2BoundValue(int BdComp, double s, double &value)
{
  if(BdComp < 0 || BdComp > 15)
    ErrThrow("cross channel example: wrong boundary component ", BdComp);
  const double t = TDatabase::TimeDB->CURRENTTIME;
  value = (BdComp == 8) ? -inflow_factor_2(t)*4.*s*(1. - s) : 0.;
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
