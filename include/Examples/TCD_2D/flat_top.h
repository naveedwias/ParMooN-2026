/**
 * Translated flat-top bump on the unit square (galerkit study, handoff Sect. 10, problem 3):
 *   u = exp(-(r / sigma)^p),  r = |x - x0 - b t|,  b = (1, 0.5),  x0 = (0.3, 0.3),  sigma = 0.15,
 * the solution of pure transport; the PDE has eps = diffusion_coefficient (1e-6 in the study), so
 * the "exact" solution of the error computation is that of eps = 0. p = flat_top_power (2, 4, 6).
 * Dirichlet data u on the whole boundary.
 */
double eps = 1e-6;
double sigma = 0.15;
double power = 2.0;
constexpr bool rhs_depends_on_time = false;
constexpr bool coefficients_depend_on_time = false;
const double bx = 1.0, by = 0.5, x0 = 0.3, y0 = 0.3;

void ExampleFile()
{
  Output::print("Example: flat_top.h, eps = ", eps, ", sigma = ", sigma, ", p = ", power);
}

void Exact(double x, double y, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  double rx = x - x0 - bx * t, ry = y - y0 - by * t;
  double r = std::sqrt(rx * rx + ry * ry);
  double u = std::exp(-std::pow(r / sigma, power));
  values[0] = u;
  if(r > 0)
  {
    double dudr = -power * std::pow(r, power - 1) / std::pow(sigma, power) * u;
    values[1] = dudr * rx / r;
    values[2] = dudr * ry / r;
  }
  else
  {
    values[1] = values[2] = 0.0;
  }
  values[3] = 0.0;  // not used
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
