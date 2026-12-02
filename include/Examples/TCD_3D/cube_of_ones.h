/**
 * Cube of ones on (0.2, 0.5)^3 transported by b = (1, 0.5, 0.25) in the unit cube (galerkit
 * study of the algebraic stabilisations with cGP / dG in time, handoff Sect. 10, problem 5):
 * eps = diffusion_coefficient (1e-6 in the study), f = 0, u = 0 on the boundary, T = 0.3;
 * bounds [0, 1]. No exact solution (Exact returns the transported cube for eps = 0).
 */
double eps = 1e-6;
constexpr bool rhs_depends_on_time = false;
constexpr bool coefficients_depend_on_time = false;
const double bx = 1.0, by = 0.5, bz = 0.25;

void ExampleFile()
{
  Output::print("Example: cube_of_ones.h, eps = ", eps);
}

void Exact(double x, double y, double z, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  double X = x - bx * t, Y = y - by * t, Z = z - bz * t;
  bool in = X > 0.2 && X < 0.5 && Y > 0.2 && Y < 0.5 && Z > 0.2 && Z < 0.5;
  values[0] = in ? 1.0 : 0.0;
  values[1] = values[2] = values[3] = values[4] = 0.0;
}

void InitialCondition(double x, double y, double z, double *values)
{
  bool in = x > 0.2 && x < 0.5 && y > 0.2 && y < 0.5 && z > 0.2 && z < 0.5;
  values[0] = in ? 1.0 : 0.0;
}

void BoundCondition(int, double, double, double, BoundCond &cond)
{
  cond = DIRICHLET;
}

void BoundValue(int, double, double, double, double &value)
{
  value = 0.0;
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
