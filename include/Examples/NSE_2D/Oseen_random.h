// =============================================================================
// Random Oseen problem with a manufactured solution (example 25), for learning the
// constants of the estimator of Afzal, Ahmed, John (CMA 2026); not an example of
// that paper. The solution, the convection field, the reaction and the layer widths
// are given by the database parameter 'random_oseen_params' (34 numbers, see
// Oseen_random_math.h; written by scripts/navier_stokes/steady/spg_nn/sample_problems.py).
// Dirichlet data from the exact solution on the whole boundary; int p = 0.
// Coefficient layout: coeff[0] = nu, coeff[1..2] = f, coeff[3] = g (= 0),
//   coeff[4..5] = b, coeff[6] = sigma.
// =============================================================================
#include "Constants.h"
#include "MooNMD_Io.h"
#include "Oseen_random_math.h"
#include <string>

static RandomOseen::Params random_params;

void ExampleFile()
{
  Output::print<1>("Example: Oseen_random.h (random manufactured solution), nb = ",
                   random_params.nb, ", interior layer ", random_params.AI != 0.,
                   ", b type ", random_params.btype, ", sigma = ", random_params.sigma);
}

void set_parameters(const std::string& s)
{
  try { random_params = RandomOseen::parse(s); }
  catch(std::exception& e) { ErrThrow(e.what()); }
}

void ExactU1(double x, double y, double *values)
{
  double u2[4];
  RandomOseen::velocity(random_params, x, y, values, u2);
}

void ExactU2(double x, double y, double *values)
{
  double u1[4];
  RandomOseen::velocity(random_params, x, y, u1, values);
}

void ExactP(double x, double y, double *values)
{
  RandomOseen::pressure(random_params, x, y, values);
}

void BoundCondition(int, double, BoundCond &cond)
{
  cond = DIRICHLET;
}

static void bd_point(int BdComp, double Param, double& x, double& y)
{
  switch(BdComp)
  {
    case 0: x = Param;    y = 0.;       break;
    case 1: x = 1.;       y = Param;    break;
    case 2: x = 1.-Param; y = 1.;       break;
    case 3: x = 0.;       y = 1.-Param; break;
    default: ErrThrow("wrong boundary part number ", BdComp);
  }
}

void U1BoundValue(int BdComp, double Param, double &value)
{
  double x, y, v[4];
  bd_point(BdComp, Param, x, y);
  ExactU1(x, y, v);
  value = v[0];
}

void U2BoundValue(int BdComp, double Param, double &value)
{
  double x, y, v[4];
  bd_point(BdComp, Param, x, y);
  ExactU2(x, y, v);
  value = v[0];
}

void LinCoeffs(int n_points, const double *X, const double *Y,
               const double *const*, double **coeffs)
{
  const double nu = 1./TDatabase::ParamDB->RE_NR;
  const double sigma = random_params.sigma;
  double u1[4], u2[4], p[4];
  for(int i = 0; i < n_points; i++)
  {
    const double x = X[i], y = Y[i];
    RandomOseen::velocity(random_params, x, y, u1, u2);
    RandomOseen::pressure(random_params, x, y, p);
    double b1, b2;
    RandomOseen::convection(random_params, x, y, b1, b2);
    coeffs[i][0] = nu;
    coeffs[i][1] = -nu*u1[3] + b1*u1[1] + b2*u1[2] + sigma*u1[0] + p[1]; // f1
    coeffs[i][2] = -nu*u2[3] + b1*u2[1] + b2*u2[2] + sigma*u2[0] + p[2]; // f2
    coeffs[i][3] = u1[1] + u2[2]; // g (= 0)
    coeffs[i][4] = b1;
    coeffs[i][5] = b2;
    coeffs[i][6] = sigma;
  }
}
