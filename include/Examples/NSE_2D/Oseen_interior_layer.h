// =============================================================================
// Oseen problem with an interior layer (example 23)
// Added for fitting the constants of the estimator of Afzal, Ahmed, John (CMA 2026);
// not an example of that paper. Generated with sympy (scripts: see commit message).
//
// u = curl(psi) = (psi_y, -psi_x), psi = 256 x^2(1-x)^2 y^2(1-y)^2 tanh(lam (y - 1/2 - (x-1/2)/4)),
// i.e. an interior layer of width ~ sqrt(nu) along a line crossing the domain; u = 0 on the
// boundary; p = sin(pi x) cos(pi y) (zero mean); b = (1, -1/2) (oblique to the layer).
// Coefficient layout: coeff[0] = nu, coeff[1..2] = f, coeff[3] = g (= 0),
//   coeff[4..5] = b, coeff[6] = sigma (= 0). Exact solution layout: values[0] = u,
//   [1] = u_x, [2] = u_y, [3] = Laplace(u). lam = 0.5/sqrt(nu) as in Example 22.
// =============================================================================
#include "Constants.h"
#include "MooNMD_Io.h"
#include <cmath>

void ExampleFile()
{
  Output::print<1>("Example: Oseen_interior_layer.h, lambda = 0.5/sqrt(nu)");
}

static inline double get_lambda()
{
  return 0.5*std::sqrt(TDatabase::ParamDB->RE_NR); // = 0.5/sqrt(nu)
}
void ExactU1(double x, double y, double *values)
{
  const double lam = get_lambda();
  const double t0 = x - 1;
  const double t1 = pow(t0, 2);
  const double t2 = pow(x, 2);
  const double t3 = 512*t2;
  const double t4 = t1*t3;
  const double t5 = (1.0/4.0)*x - y + 3.0/8.0;
  const double t6 = -tanh(lam*t5);
  const double t7 = y - 1;
  const double t8 = pow(t7, 2);
  const double t9 = t6*t8;
  const double t10 = t4*t9;
  const double t11 = 256*t2;
  const double t12 = pow(y, 2);
  const double t13 = t12*t6;
  const double t14 = 2*y;
  const double t15 = t14 - 2;
  const double t16 = t1*t15;
  const double t17 = t13*t16;
  const double t18 = lam*t12;
  const double t19 = 1 - pow(t6, 2);
  const double t20 = t19*t8;
  const double t21 = t1*t20;
  const double t22 = t18*t21;
  const double t23 = x*y;
  const double t24 = 1024*t1;
  const double t25 = 512*x;
  const double t26 = 2*x - 2;
  const double t27 = t11*t26;
  const double t28 = t2*y;
  const double t29 = lam*t28;
  const double t30 = 128*t21;
  const double t31 = t18*t19;
  const double t32 = pow(lam, 2);
  const double t33 = t13*t4;
  const double t34 = pow(t0, 2);
  const double t35 = tanh(lam*t5);
  const double t36 = 6*t35;
  const double t37 = t36*y;
  const double t38 = t36*t7;
  const double t39 = pow(t35, 2);
  const double t40 = t39 - 1;
  const double t41 = lam*t40;
  const double t42 = 3*t41;
  const double t43 = t41*t7*y;
  const double t44 = pow(t7, 2);
  const double t45 = pow(lam, 3);
  const double t46 = pow(t40, 2)*t45;
  const double t47 = t12*t44;
  const double t48 = t32*t40;
  const double t49 = 2*t40;
  const double t50 = t39*t45;
  const double t51 = 32*t35;
  const double t52 = 128*t0*t35;
  const double t53 = t2*t7;
  const double t54 = t34*t51;
  const double t55 = t28*t7;
  const double t56 = t34*t35;
  values[0] = t10*y + t11*t17 + t11*t22;
  values[1] = t13*t15*t27 + t13*t2*t30*t32 - 64*t16*t2*t31 + t17*t25 + t18*t20*t27 + t22*t25 + t23*t24*t9 + t26*t3*t9*y - t29*t30;
  values[2] = t10 + t15*t31*t4 + 1024*t16*t28*t6 + t20*t24*t29 - t20*t32*t33 + t33;
  values[3] = -t3*t34*(t12*t38*t48 + t12*t42 + t37*t44*t48 + t37 + t38 + t42*t44 + 12*t43 + t46*t47 + t47*t49*t50) + 32*t7*y*(16*lam*t0*t2*t40*t7 + 16*lam*t0*t2*t40*y + 16*lam*t34*t40*t7*x + 16*lam*t34*t40*x*y + 16*t0*t2*t32*t35*t40*t7*y - 64*t0*t43*x - t14*t2*t48*t56 - t14*t34*t40*t50*t53 - t23*t52 - t28*t51 + 16*t32*t34*t35*t40*t7*x*y - t32*t49*t53*t56 - 16*t34*t43 - t34*t46*t55 - 16*t41*t55 - t51*t53 - t52*t7*x - t54*t7 - t54*y);
}

void ExactU2(double x, double y, double *values)
{
  const double lam = get_lambda();
  const double t0 = y - 1;
  const double t1 = pow(t0, 2);
  const double t2 = (1.0/4.0)*x - y + 3.0/8.0;
  const double t3 = -tanh(lam*t2);
  const double t4 = t1*t3;
  const double t5 = 512*t4;
  const double t6 = pow(y, 2);
  const double t7 = x - 1;
  const double t8 = pow(t7, 2);
  const double t9 = t6*t8;
  const double t10 = t5*t9;
  const double t11 = 2*x;
  const double t12 = t11 - 2;
  const double t13 = t12*t4;
  const double t14 = pow(x, 2);
  const double t15 = t14*t6;
  const double t16 = 256*t15;
  const double t17 = 1 - pow(t3, 2);
  const double t18 = 1024*x;
  const double t19 = t9*x;
  const double t20 = lam*t1*t17;
  const double t21 = pow(lam, 2);
  const double t22 = t15*t17*t21*t4*t8;
  const double t23 = 2*y - 2;
  const double t24 = t23*t3;
  const double t25 = 512*t19;
  const double t26 = t12*t16;
  const double t27 = tanh(lam*t2);
  const double t28 = pow(t27, 2);
  const double t29 = t28 - 1;
  const double t30 = lam*t29;
  const double t31 = 48*t30;
  const double t32 = t7*x;
  const double t33 = t30*t32;
  const double t34 = pow(t7, 2);
  const double t35 = pow(lam, 3);
  const double t36 = pow(t29, 2)*t35;
  const double t37 = t14*t34;
  const double t38 = t28*t29*t35;
  const double t39 = pow(t0, 2);
  const double t40 = 8*t6;
  const double t41 = t39*t40;
  const double t42 = t27*x;
  const double t43 = t0*y;
  const double t44 = 32*t43;
  const double t45 = 8*t39;
  const double t46 = t27*t7;
  const double t47 = t39*y;
  const double t48 = 16*t30;
  const double t49 = t48*x;
  const double t50 = t0*t6;
  const double t51 = t48*t7;
  const double t52 = t39*t6;
  const double t53 = t21*t29;
  const double t54 = t41*t53;
  const double t55 = 4*t42*t53*t7;
  values[0] = 64*lam*t1*t14*t17*t6*t8 - t10*x - t13*t16;
  values[1] = -t10 + 128*t12*t15*t20 - t13*t18*t6 - t15*t5 + 256*t19*t20 + 32*t22;
  values[2] = 128*lam*t1*t14*t17*t8*y + 64*lam*t14*t17*t23*t6*t8 - t12*t14*t5*y - t18*t4*t8*y - t20*t25 - t20*t26 - 128*t22 - t24*t25 - t24*t26;
  values[3] = 128*t32*(-t11*t38*t52*t7 - t32*t36*t52 - t33*t39 - 4*t33*t43 - t33*t6 + t40*t42 + t40*t46 + t42*t44 + t42*t45 + t42*t54 + t44*t46 + t45*t46 + t46*t54 + t47*t49 + t47*t51 - t47*t55 + t49*t50 + t50*t51 - t50*t55) + t41*(24*t14*t21*t27*t29*t7 - t14*t31 + 24*t21*t27*t29*t34*x + 384*t27*t7 + 384*t27*x - t31*t34 - 192*t33 - t36*t37 - 2*t37*t38);
}

void ExactP(double x, double y, double *values)
{
  const double t0 = M_PI*x;
  const double t1 = sin(t0);
  const double t2 = M_PI*y;
  const double t3 = cos(t2);
  const double t4 = t1*t3;
  values[0] = t4;
  values[1] = M_PI*t3*cos(t0);
  values[2] = -M_PI*t1*sin(t2);
  values[3] = -2*pow(M_PI, 2)*t4;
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
    const double b1 = navier_stokes ? u1[0] : 1;
    const double b2 = navier_stokes ? u2[0] : -1.0/2.0;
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
