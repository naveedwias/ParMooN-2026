/**
 * Translating, diffusing Gaussian on the unit square (exact solution; galerkit study of the
 * algebraic stabilisations with cGP / dG in time, handoff afc_cgp_dg_handoff_parmoon.md, Sect. 10):
 *   u_t - eps Delta u + b . grad u = 0,  b = (1, 0.5),  x0 = (0.3, 0.3),
 *   u = (sigma^2 / s^2) exp(-|x - x0 - b t|^2 / s^2),  s^2 = sigma^2 + 4 eps t,
 * Dirichlet data u on the whole boundary. eps = diffusion_coefficient, sigma = translating_sigma
 * (variants of the study: eps = 1e-4, sigma = 0.1, T = 0.4; eps = 1e-3; eps = 0.1, sigma = 0.15).
 */
double eps = 1e-4;
double sigma = 0.1;
constexpr bool rhs_depends_on_time = false;
constexpr bool coefficients_depend_on_time = false;
const double bx = 1.0, by = 0.5, x0 = 0.3, y0 = 0.3;

void ExampleFile()
{
  Output::print("Example: translating_gaussian.h, eps = ", eps, ", sigma = ", sigma);
}

void Exact(double x, double y, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  double s2 = sigma * sigma + 4 * eps * t;
  double rx = x - x0 - bx * t, ry = y - y0 - by * t;
  double u = sigma * sigma / s2 * std::exp(-(rx * rx + ry * ry) / s2);
  values[0] = u;
  values[1] = -2.0 * rx / s2 * u;
  values[2] = -2.0 * ry / s2 * u;
  values[3] = u * (4.0 * (rx * rx + ry * ry) / (s2 * s2) - 4.0 / s2);
}

void InitialCondition(double x, double y, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = 0.0;
  Exact(x, y, values);
  TDatabase::TimeDB->CURRENTTIME = t;
}

void BoundCondition(int, double, BoundCond &cond)
{
  cond = DIRICHLET;
}

void BoundValue(int BdComp, double Param, double &value)
{
  double x = 0, y = 0, v[4];
  switch(BdComp)
  {
    case 0: x = Param; y = 0; break;
    case 1: x = 1; y = Param; break;
    case 2: x = 1 - Param; y = 1; break;
    case 3: x = 0; y = 1 - Param; break;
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
    coeffs[i][1] = bx;
    coeffs[i][2] = by;
    coeffs[i][3] = 0;
    coeffs[i][4] = 0;
  }
}
