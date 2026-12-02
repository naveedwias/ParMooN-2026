/**
 * Translating, diffusing Gaussian in the unit cube (exact solution; galerkit study, handoff
 * Sect. 10, problem 5): b = (1, 0.5, 0.25), x0 = (0.35, 0.35, 0.35),
 *   u = (sigma^2 / s^2)^(3/2) exp(-|x - x0 - b t|^2 / s^2),  s^2 = sigma^2 + 4 eps t,
 * Dirichlet data u on the boundary; eps = diffusion_coefficient (1e-3), sigma = translating_sigma
 * (0.25 or 0.15), T = 0.2.
 */
double eps = 1e-3;
double sigma = 0.25;
constexpr bool rhs_depends_on_time = false;
constexpr bool coefficients_depend_on_time = false;
const double bx = 1.0, by = 0.5, bz = 0.25, x0 = 0.35, y0 = 0.35, z0 = 0.35;

void ExampleFile()
{
  Output::print("Example: gaussian_3d.h, eps = ", eps, ", sigma = ", sigma);
}

void Exact(double x, double y, double z, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  double s2 = sigma * sigma + 4 * eps * t;
  double rx = x - x0 - bx * t, ry = y - y0 - by * t, rz = z - z0 - bz * t;
  double r2 = rx * rx + ry * ry + rz * rz;
  double u = std::pow(sigma * sigma / s2, 1.5) * std::exp(-r2 / s2);
  values[0] = u;
  values[1] = -2.0 * rx / s2 * u;
  values[2] = -2.0 * ry / s2 * u;
  values[3] = -2.0 * rz / s2 * u;
  values[4] = u * (4.0 * r2 / (s2 * s2) - 6.0 / s2);
}

void InitialCondition(double x, double y, double z, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = 0.0;
  Exact(x, y, z, values);
  TDatabase::TimeDB->CURRENTTIME = t;
}

void BoundCondition(int, double, double, double, BoundCond &cond)
{
  cond = DIRICHLET;
}

void BoundValue(int, double x, double y, double z, double &value)
{
  double v[5];
  Exact(x, y, z, v);
  value = v[0];
}

void BilinearCoeffs(int n_points, const double *, const double *, const double *,
                    const double *const*, double **coeffs)
{
  for(int i = 0; i < n_points; i++)
  {
    coeffs[i][0] = eps;
    coeffs[i][1] = bx;
    coeffs[i][2] = by;
    coeffs[i][3] = bz;
    coeffs[i][4] = 0;
    coeffs[i][5] = 0;
  }
}
