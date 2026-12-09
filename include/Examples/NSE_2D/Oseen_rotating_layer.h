// =============================================================================
// Oseen problem with a rotating convection field (example 24)
// Added for fitting the constants of the estimator of Afzal, Ahmed, John (CMA 2026);
// not an example of that paper. Generated with sympy (scripts: see commit message).
//
// u = curl(psi), psi = 16 x^2(1-x)^2 y^2 (1 - exp(lam (y-1)))^2: a boundary layer at y = 1 only;
// u = 0 on the boundary; p = x^3 + y^3 - 1/2 (zero mean);
// b = 2 (-(y-1/2), x-1/2) (solid-body rotation, div b = 0, not parallel to the walls).
// Coefficient layout: coeff[0] = nu, coeff[1..2] = f, coeff[3] = g (= 0),
//   coeff[4..5] = b, coeff[6] = sigma (= 0). Exact solution layout: values[0] = u,
//   [1] = u_x, [2] = u_y, [3] = Laplace(u). lam = 0.5/sqrt(nu) as in Example 22.
// =============================================================================
#include "Constants.h"
#include "MooNMD_Io.h"
#include <cmath>

void ExampleFile()
{
  Output::print<1>("Example: Oseen_rotating_layer.h, lambda = 0.5/sqrt(nu)");
}

static inline double get_lambda()
{
  return 0.5*std::sqrt(TDatabase::ParamDB->RE_NR); // = 0.5/sqrt(nu)
}
void ExactU1(double x, double y, double *values)
{
  const double lam = get_lambda();
  const double t0 = pow(x, 2);
  const double t1 = x - 1;
  const double t2 = pow(t1, 2);
  const double t3 = lam*(y - 1);
  const double t4 = exp(t3);
  const double t5 = t4 - 1;
  const double t6 = -t5;
  const double t7 = pow(t6, 2);
  const double t8 = 32*t0;
  const double t9 = t2*t6*t8;
  const double t10 = pow(y, 2);
  const double t11 = lam*t4;
  const double t12 = t10*t11;
  const double t13 = 2*x - 2;
  const double t14 = t12*t6;
  const double t15 = pow(lam, 2);
  const double t16 = lam*y;
  const double t17 = t16*t4;
  const double t18 = t0*t17;
  const double t19 = t10*t15;
  const double t20 = t19*t4;
  const double t21 = pow(t1, 2);
  const double t22 = 6*t4;
  const double t23 = 4*t1*x;
  values[0] = 32*t0*t2*t7*y - t12*t9;
  values[1] = 32*t0*t13*t7*y - t13*t14*t8 - 64*t14*t2*x + 64*t2*t7*x*y;
  values[2] = 32*t0*t10*t15*t2*exp(2*t3) + 32*t0*t2*t7 - 128*t18*t2*t6 - t20*t9;
  values[3] = t11*t21*t8*(t16*t22 + 6*t16*t5 + t19*t5 + 3*t20 + t22 - 6) + 64*t5*y*(t0*t5 + t17*t21 + t17*t23 + t18 + t21*t5 + t23*t5);
}

void ExactU2(double x, double y, double *values)
{
  const double lam = get_lambda();
  const double t0 = x - 1;
  const double t1 = pow(t0, 2);
  const double t2 = pow(y, 2);
  const double t3 = lam*(y - 1);
  const double t4 = exp(t3);
  const double t5 = t4 - 1;
  const double t6 = -t5;
  const double t7 = pow(t6, 2);
  const double t8 = t2*t7;
  const double t9 = 32*t8;
  const double t10 = t1*t9;
  const double t11 = pow(x, 2);
  const double t12 = 2*x;
  const double t13 = t12 - 2;
  const double t14 = t13*t8;
  const double t15 = 64*x;
  const double t16 = t7*y;
  const double t17 = t1*t15;
  const double t18 = 32*t11*t13;
  const double t19 = lam*t2*t4*t6;
  const double t20 = pow(t5, 2);
  const double t21 = pow(lam, 2)*t2;
  const double t22 = t21*exp(2*t3);
  const double t23 = t4*t5;
  const double t24 = 4*lam*t23*y;
  const double t25 = t21*t23;
  values[0] = -t10*x - 16*t11*t14;
  values[1] = -t10 - t11*t9 - t14*t15;
  values[2] = -t16*t17 - t16*t18 + t17*t19 + t18*t19;
  values[3] = -t0*t15*(t0*t20 + t0*t22 + t0*t24 + t0*t25 + t20*x + t22*x + t24*x + t25*x) - 192*t2*t20*(t12 - 1);
}

void ExactP(double x, double y, double *values)
{
  values[0] = pow(x, 3) + pow(y, 3) - 1.0/2.0;
  values[1] = 3*pow(x, 2);
  values[2] = 3*pow(y, 2);
  values[3] = 6*x + 6*y;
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
  const bool navier_stokes = (TDatabase::ParamDB->FLOW_PROBLEM_TYPE == 5);
  double u1[4], u2[4], p[4];
  for(int i = 0; i < n_points; i++)
  {
    const double x = X[i], y = Y[i];
    ExactU1(x, y, u1);
    ExactU2(x, y, u2);
    ExactP(x, y, p);
    const double b1 = navier_stokes ? u1[0] : 1 - 2*y;
    const double b2 = navier_stokes ? u2[0] : 2*x - 1;
    (void) x; (void) y;
    coeffs[i][0] = nu;
    coeffs[i][1] = -nu*u1[3] + b1*u1[1] + b2*u1[2] + p[1]; // f1
    coeffs[i][2] = -nu*u2[3] + b1*u2[1] + b2*u2[2] + p[2]; // f2
    coeffs[i][3] = u1[1] + u2[2]; // g (= 0)
    coeffs[i][4] = b1;
    coeffs[i][5] = b2;
    coeffs[i][6] = 0.;
  }
}
