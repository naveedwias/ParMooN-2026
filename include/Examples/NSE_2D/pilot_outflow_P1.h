// Oseen problem P1 of the DFG pilot study (pilot_protocol.md, Section 3, P1)
//
//   -nu Lap u + (b.grad) u + sigma u + grad p = f,  div u = 0  in (0,1)^2,  b = (1,0),
//   u = ( s'(y) Phi(x), -s(y) phi(x) ),  s(y) = sin(pi y),  p = cos(pi x) cos(pi y),
//   phi(x) = x - (exp((x-1)/nu) - exp(-1/nu)) / (1 - exp(-1/nu))   (-nu phi'' + phi' = 1, phi(0)=phi(1)=0),
//   Phi(x) = int_0^x phi = x^2/2 - (nu (exp((x-1)/nu) - exp(-1/nu)) - x exp(-1/nu)) / (1 - exp(-1/nu)).
// Exponential outflow layer of width O(nu) at x = 1; |u| bounded uniformly in nu; for sigma = 0
// the forcing is smooth and bounded uniformly in nu (verified in pilot/verify_manufactured.py).
// Dirichlet data from the exact solution on the whole boundary.
// values[] convention of ParMooN: [0] value, [1] d/dx, [2] d/dy, [3] Laplacian.
// exp((x-1)/nu) is evaluated directly (argument <= 0); never form exp(x/nu) * exp(-1/nu).
// The reaction coefficient sigma is read from TDatabase::ParamDB->P0 (as in harmonic_poly.h); use 0.

double DIMENSIONLESS_VISCOSITY;

void ExampleFile()
{
  Output::print<1>("Example: pilot_outflow_P1.h (DFG pilot study, problem P1), nu = ",
                   DIMENSIONLESS_VISCOSITY);
}

namespace p1aux
{
  const double pi = 3.14159265358979323846;
  struct Phi { double phi, dphi, ddphi, Phi_; };
  inline Phi eval(double x)
  {
    const double nu = DIMENSIONLESS_VISCOSITY;
    const double E = std::exp(-1.0 / nu);          // underflows to 0 for small nu: fine
    const double D = 1.0 - E;
    const double L = std::exp((x - 1.0) / nu);     // argument <= 0 on [0,1]
    Phi r;
    r.phi   = x - (L - E) / D;
    r.dphi  = 1.0 - L / (nu * D);
    r.ddphi = -L / (nu * nu * D);
    r.Phi_  = 0.5 * x * x - (nu * (L - E) - x * E) / D;
    return r;
  }
}

// ========================================================================
// exact solution
// ========================================================================
void ExactU1(double x, double y, double *values)
{
  using namespace p1aux;
  const Phi f = eval(x);
  const double s1 = pi * std::cos(pi * y);       // s'
  const double s2 = -pi * pi * std::sin(pi * y); // s''
  const double s3 = -pi * pi * s1;               // s'''
  values[0] = s1 * f.Phi_;                       // u1 = s' Phi
  values[1] = s1 * f.phi;                        // d/dx
  values[2] = s2 * f.Phi_;                       // d/dy
  values[3] = s1 * f.dphi + s3 * f.Phi_;         // Laplacian
}

void ExactU2(double x, double y, double *values)
{
  using namespace p1aux;
  const Phi f = eval(x);
  const double s0 = std::sin(pi * y);
  const double s1 = pi * std::cos(pi * y);
  const double s2 = -pi * pi * s0;
  values[0] = -s0 * f.phi;                       // u2 = -s phi
  values[1] = -s0 * f.dphi;
  values[2] = -s1 * f.phi;
  values[3] = -s0 * f.ddphi - s2 * f.phi;
}

void ExactP(double x, double y, double *values)
{
  using namespace p1aux;
  values[0] = std::cos(pi * x) * std::cos(pi * y);   // mean zero on (0,1)^2
  values[1] = -pi * std::sin(pi * x) * std::cos(pi * y);
  values[2] = -pi * std::cos(pi * x) * std::sin(pi * y);
  values[3] = -2.0 * pi * pi * values[0];
}

// ========================================================================
// boundary conditions
// ========================================================================
void BoundCondition(int, double, BoundCond &cond)
{
  cond = DIRICHLET;
}

void transform(const int BdComp, const double Param, double& x, double& y, 
               double& nx, double& ny)
{
  switch(BdComp)
  {
    case 0:
      x = Param;
      y = 0.;
      nx = 0.;
      ny = -1.;
      break;
    case 1:
      x = 1.;
      y = Param;
      nx = 1.;
      ny = 0.;
      break;
    case 2:
      x = 1. - Param;
      y = 1.;
      nx = 0.;
      ny = 1.;
      break;
    case 3:
      x = 0.;
      y = 1. - Param;
      nx = -1.;
      ny = 0.;
      break;
    default:
      ErrThrow("wrong boundary part number", BdComp);
      break;
  }
}

void U1BoundValue(int BdComp, double Param, double &value)
{
  // Neumann boundary means setting T.n where n is outer normal and T is either
  // 2nu D(u) - p  (for LAPLACETYPE==1) or nu grad(u) - p   (for LAPLACETYPE==0)
  const int lt = TDatabase::ParamDB->LAPLACETYPE;
  const double nu = DIMENSIONLESS_VISCOSITY;
  // find out boundary condition at the evaluation point on the boundary
  BoundCond cond;
  BoundCondition(BdComp, Param, cond);
  // find coordinates and normal of evaluation point on the boundary
  double x, y, nx, ny;
  transform(BdComp, Param, x, y, nx, ny);
  // evaluate the exact solution at the given point
  double u1[4];
  double u2[4];
  double p[4];
  ExactU1(x, y, u1);
  ExactU2(x, y, u2);
  ExactP(x, y, p);
  if(cond == DIRICHLET)
    value = u1[0];
  else
  {
    // NEUMANN
    value = nu * (nx * u1[1] + ny * u1[2]) - p[0] * nx;
    if(lt == 1)
    {
      value *= 0.5;
      value += 0.5 * nu * (nx * u1[1] + ny * u2[1]);
    }
  }
  return;
}

void U2BoundValue(int BdComp, double Param, double &value)
{
  // Neumann boundary means setting T.n where n is outer normal and T is either
  // 2nu D(u) - p  (for LAPLACETYPE==1) or nu grad(u) - p   (for LAPLACETYPE==0)
  const int lt = TDatabase::ParamDB->LAPLACETYPE;
  const double nu = DIMENSIONLESS_VISCOSITY;
  // find out boundary condition at the evaluation point on the boundary
  BoundCond cond;
  BoundCondition(BdComp, Param, cond);
  // find coordinates and normal of evaluation point on the boundary
  double x, y, nx, ny;
  transform(BdComp, Param, x, y, nx, ny);
  // evaluate the exact solution at the given point
  double u1[4];
  double u2[4];
  double p[4];
  ExactU1(x, y, u1);
  ExactU2(x, y, u2);
  ExactP(x, y, p);
  if(cond == DIRICHLET)
    value = u2[0];
  else
  {
    // NEUMANN
    value = nu * (nx * u2[1] + ny * u2[2]) - p[0] * ny;
    if(lt == 1)
    {
      value *= 0.5;
      value += 0.5 * nu * (nx * u1[2] + ny * u2[2]);
    }
  }
  return;
}

// ========================================================================
// coefficients for Stokes form: A, B1, B2, f1, f2
// ========================================================================
void LinCoeffs(int n_points, const double *X, const double *Y,
               const double *const*, double **coeffs)
{
  // Oseen: coeffs[0] = nu, [1],[2] = f, [3] = g = div u = 0, [4],[5] = b = (1,0), [6] = sigma.
  // f in closed form (smooth for sigma = 0; verified in pilot/verify_manufactured.py):
  //   f1 = s'(x - nu + E/D) - nu s''' Phi + sigma u1 + p_x,   f2 = -s + nu s'' phi + sigma u2 + p_y.
  using namespace p1aux;
  const double nu = DIMENSIONLESS_VISCOSITY;
  const double sigma = TDatabase::ParamDB->P0;
  const double E = std::exp(-1.0 / nu), D = 1.0 - E;
  for(int i = 0; i < n_points; i++)
  {
    const double x = X[i], y = Y[i];
    const Phi f = eval(x);
    const double s0 = std::sin(pi * y), s1 = pi * std::cos(pi * y);
    const double s2 = -pi * pi * s0, s3 = -pi * pi * s1;
    double p[4];
    ExactP(x, y, p);
    coeffs[i][0] = nu;
    coeffs[i][1] = s1 * (x - nu + E / D) - nu * s3 * f.Phi_ + sigma * s1 * f.Phi_ + p[1];
    coeffs[i][2] = -s0 + nu * s2 * f.phi - sigma * s0 * f.phi + p[2];
    coeffs[i][3] = 0.0;
    coeffs[i][4] = 1.0;
    coeffs[i][5] = 0.0;
    coeffs[i][6] = sigma;
  }
}


