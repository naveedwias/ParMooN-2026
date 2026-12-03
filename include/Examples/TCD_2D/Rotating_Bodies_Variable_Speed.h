/*!
 * Rotating bodies with a time-dependent speed of rotation: Ahmed & John, CMAME 285 (2015),
 * Example 1. Omega = (0,1)^2, eps = 1e-20, c = 0, f = 0, u = 0 on the boundary,
 *   b(t, x, y) = (0.5 - y, x - 0.5) / (1 + 0.98 sin(4 t)),
 * the bodies of Rotating_Bodies.h (slotted cylinder, cone, hump). The solution is u_0 rotated
 * counterclockwise about (0.5, 0.5) by the angle
 *   Theta(t) = int_0^t ds / (1 + a sin 4s) = (F(4t) - F(0)) / 4,  a = 0.98, c = sqrt(1 - a^2),
 *   F(x) = 2/c (arctan((tan(x/2) + a) / c) + m pi),  m = floor((x + pi) / (2 pi))
 * (continuous branch; checked against numerical quadrature). T = 6.164546203: five
 * revolutions (Theta(T) = 10 pi + 3e-6). The speed varies between 0.505 and 50.
 */
#ifndef __ROTATING_BODIES_VARIABLE_SPEED__
#define __ROTATING_BODIES_VARIABLE_SPEED__

void ExampleFile()
{
  Output::print("Example: Rotating_Bodies_Variable_Speed.h (Ahmed & John 2015, Example 1)");
}

constexpr bool rhs_depends_on_time = false;
constexpr bool coefficients_depend_on_time = true;
constexpr double a_speed = 0.98;

double speed(double t)
{
  return 1.0 / (1.0 + a_speed * std::sin(4.0 * t));
}

double angle(double t)
{
  const double c = std::sqrt(1.0 - a_speed * a_speed);
  auto F = [c](double x)
  {
    double m = std::floor((x + M_PI) / (2.0 * M_PI));
    return 2.0 / c * (std::atan((std::tan(0.5 * x) + a_speed) / c) + m * M_PI);
  };
  return 0.25 * (F(4.0 * t) - F(0.0));
}

double bodies(double x, double y)
{
  double v = 0.0;
  if((x - 0.5) * (x - 0.5) + (y - 0.75) * (y - 0.75) <= 0.15 * 0.15)
    if(std::abs(x - 0.5) >= 0.0225 || y >= 0.85)
      v = 1.0;
  double conical = std::sqrt((x - 0.5) * (x - 0.5) + (y - 0.25) * (y - 0.25)) / 0.15;
  if(conical <= 1.0)
    v = 1.0 - conical;
  double hump = std::sqrt((x - 0.25) * (x - 0.25) + (y - 0.5) * (y - 0.5)) / 0.15;
  if(hump <= 1.0)
    v = 0.25 * (1.0 + std::cos(M_PI * hump));
  return v;
}

void Exact(double x, double y, double *values)
{
  double th = angle(TDatabase::TimeDB->CURRENTTIME), c = std::cos(th), s = std::sin(th);
  // rotate back by th
  double x0 = c * (x - 0.5) + s * (y - 0.5) + 0.5;
  double y0 = -s * (x - 0.5) + c * (y - 0.5) + 0.5;
  values[0] = bodies(x0, y0);
  values[1] = 0;
  values[2] = 0;
  values[3] = 0;
}

void BoundCondition(int, double, BoundCond &cond)
{
  cond = DIRICHLET;
}

void BoundValue(int, double, double &value)
{
  value = 0;
}

void InitialCondition(double x, double y, double *values)
{
  values[0] = bodies(x, y);
}

void BilinearCoeffs(int n_points, const double *X, const double *Y, const double *const*,
                    double **coeffs)
{
  const double w = speed(TDatabase::TimeDB->CURRENTTIME);
  for(int i = 0; i < n_points; i++)
  {
    double *coeff = coeffs[i];
    coeff[0] = 1.0e-20;
    coeff[1] = w * (0.5 - Y[i]);
    coeff[2] = w * (X[i] - 0.5);
    coeff[3] = 0;
    coeff[4] = 0;
    coeff[5] = 0;
  }
}

#endif // __ROTATING_BODIES_VARIABLE_SPEED__
