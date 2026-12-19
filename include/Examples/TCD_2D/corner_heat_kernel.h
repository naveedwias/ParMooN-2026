/**
 * Heat kernel centred at the corner (0, 0) of the unit square (galerkit study, handoff Sect. 10,
 * problem 4): b = 0, eps = diffusion_coefficient (2e-2 in the study), sigma = translating_sigma
 * (0.2), u = (sigma^2 / s^2) exp(-|x|^2 / s^2), s^2 = sigma^2 + 4 eps t; homogeneous Neumann data on
 * x = 0 and y = 0 (exact by symmetry), Dirichlet data u on x = 1 and y = 1. T = 0.4.
 */
double eps = 2e-2;
double sigma = 0.2;
constexpr bool rhs_depends_on_time = false;
constexpr bool coefficients_depend_on_time = false;

void ExampleFile()
{
  Output::print("Example: corner_heat_kernel.h, eps = ", eps, ", sigma = ", sigma);
}

void Exact(double x, double y, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  double s2 = sigma * sigma + 4 * eps * t;
  double u = sigma * sigma / s2 * std::exp(-(x * x + y * y) / s2);
  values[0] = u;
  values[1] = -2.0 * x / s2 * u;
  values[2] = -2.0 * y / s2 * u;
  values[3] = u * (4.0 * (x * x + y * y) / (s2 * s2) - 4.0 / s2);
}

void InitialCondition(double x, double y, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = 0.0;
  Exact(x, y, values);
  TDatabase::TimeDB->CURRENTTIME = t;
}

// boundary components of the unit square: 0 y = 0, 1 x = 1, 2 y = 1, 3 x = 0
void BoundCondition(int BdComp, double, BoundCond &cond)
{
  cond = (BdComp == 0 || BdComp == 3) ? NEUMANN : DIRICHLET;
}

void BoundValue(int BdComp, double Param, double &value)
{
  double x = 0, y = 0, v[4];
  switch(BdComp)
  {
    case 0: value = 0; return;
    case 1: x = 1; y = Param; break;
    case 2: x = 1 - Param; y = 1; break;
    case 3: value = 0; return;
  }
  Exact(x, y, v);
  value = v[0];
}

void BilinearCoeffs(int n_points, const double *, const double *, const double *const*,
                    double **coeffs)
{
  for(int i = 0; i < n_points; i++)
  {
    coeffs[i][0] = eps;
    coeffs[i][1] = 0;
    coeffs[i][2] = 0;
    coeffs[i][3] = 0;
    coeffs[i][4] = 0;
  }
}
