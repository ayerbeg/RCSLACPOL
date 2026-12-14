/*
 * runge_kutta.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: util_opt3.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file runge_kutta.hpp
 * @brief Adaptive Runge-Kutta quadrature used by the old external RC code
 *        (external_code = 1, Fortran extern.f).
 *
 * Faithful port of ODEINT_EX1 / RKQC_EX1 / RK4_EX1 / OPT_DERIVS_EXT1 (util_opt3.f), which
 * are the Numerical Recipes (1st edition, 1986) routines odeint / rkqc / rk4 for a single
 * variable.  The integral  I = int_{x1}^{x2} f(x) dx  is obtained by integrating the
 * equation dy/dx = f(x), y(x1) = y_start, with 4th-order Runge-Kutta steps and step
 * doubling: each step is done once with h and twice with h/2, the difference estimates
 * the error and is also used to improve the result (local extrapolation, factor ~1/15).
 *
 * Remembered integrand values (Fortran COMMON /LATEST_EX1/, kept on purpose):
 * the last ten (x, f(x)) pairs are stored and a stored value is returned whenever the
 * same x is requested again.  The store is keyed on x ONLY and is never cleared, so it is
 * shared by all integrands and all kinematic points (defect B36).  This changes the
 * results slightly and is reproduced; it lives in the RungeKuttaQuadrature object, which
 * the external RC keeps for the whole run.
 * (The Fortran's intermediate-point storage /PATH_EX1/ is never enabled and is not ported.)
 */
#pragma once
#include <cmath>
#include <cstdio>

namespace rcslacpol::numerics {

class RungeKuttaQuadrature {
 public:
  /**
   * Returns y_start + int_{x1}^{x2} f(x) dx  (Fortran ODEINT_EX1, NVAR = 1).
   * @param f          integrand, called as f(x) -> double
   * @param y_start    initial value y(x1) (the external RC passes 0)
   * @param x1, x2     integration limits (x2 < x1 is allowed)
   * @param tolerance  relative accuracy per step [Fortran EPS]
   * @param first_step size of the first step [H1]; @param min_step  warning threshold [HMIN]
   * After 10000 steps the integration is abandoned and y_start returned (as in the Fortran).
   */
  template <class Integrand>
  double integrate(Integrand&& f, double y_start, double x1, double x2, double tolerance, double first_step,
                   double min_step) {
    constexpr int max_steps = 10000;
    constexpr double tiny = 1.0e-30, zero = 0.0;
    double x = x1;
    double h = std::copysign(std::fabs(first_step), x2 - x1);  // Fortran SIGN(H1, X2-X1)
    double y = y_start, dydx, y_scale, h_done, h_next;
    for (int step = 1; step <= max_steps; ++step) {
      dydx = derivative(f, x);
      y_scale = std::fabs(y) + std::fabs(h * dydx) + tiny;  // error scale of this step
      if ((x + h - x2) * (x + h - x1) > zero) h = x2 - x;   // do not step past x2
      quality_controlled_step(f, y, dydx, x, h, tolerance, y_scale, h_done, h_next);
      if ((x - x2) * (x2 - x1) >= zero) return y;          // reached x2
      if (std::fabs(h_next) < min_step) std::puts(" Stepsize < min in ODEINT_EX1");
      h = h_next;
    }
    std::puts(" Too many steps.");
    return y_start;  // the Fortran leaves YSTART unchanged
  }

 private:
  double x_last_[11] = {};     ///< last ten arguments (1-based) [/LATEST_EX1/ XLAST]
  double dydx_last_[11] = {};  ///< and the integrand values [/LATEST_EX1/ DYDXLAST]
  int i_last_ = 0;             ///< slot written last [SAVEd ILAST]

  /// f(x), or the stored value if x is one of the last ten arguments (OPT_DERIVS_EXT1).
  template <class Integrand>
  double derivative(Integrand& f, double x) {
    for (int i = 1; i <= 10; ++i)
      if (x == x_last_[i]) return dydx_last_[i];
    const double value = f(x);
    i_last_ = i_last_ + 1;
    if (i_last_ == 11) i_last_ = 1;
    x_last_[i_last_] = x;
    dydx_last_[i_last_] = value;
    return value;
  }

  /// One classical 4th-order Runge-Kutta step of size h from (x, y) (RK4_EX1).
  template <class Integrand>
  void rk4_step(Integrand& f, double y, double dydx, double x, double h, double& y_out) {
    const double half_h = h * 0.5;
    const double h_over_6 = h / 6.0;
    const double x_half = x + half_h;
    // The integrand does not depend on y, so the two midpoint slopes are equal (the
    // Fortran still evaluates both; the second comes from the stored values).
    double slope_t = derivative(f, x_half);
    double slope_m = derivative(f, x_half);
    slope_m = slope_t + slope_m;
    slope_t = derivative(f, x + h);
    y_out = y + h_over_6 * (dydx + slope_t + 2.0 * slope_m);
  }

  /// Step with error control (RKQC_EX1): tries h_try, shrinks it until the error is below
  /// tolerance, advances (x, y, dydx) and proposes the next step h_next.
  template <class Integrand>
  void quality_controlled_step(Integrand& f, double& y, double& dydx, double& x, double h_try, double tolerance,
                               double y_scale, double& h_done, double& h_next) {
    // Numerical Recipes constants; correction = 1/15 rounded as in the Fortran.
    constexpr double correction = 0.0666666667, one = 1.0, safety = 0.9, error_grow_limit = 6.0e-4;
    const double grow_power = -0.2, shrink_power = -0.25;
    const double x_start = x, y_start = y, dydx_start = dydx;
    double h = h_try, half_h, y_temp, error_max;
    for (;;) {
      half_h = 0.5 * h;
      rk4_step(f, y_start, dydx_start, x_start, half_h, y_temp);  // two half steps ...
      x = x_start + half_h;
      dydx = derivative(f, x);
      rk4_step(f, y_temp, dydx, x, half_h, y);
      x = x_start + h;
      if (x == x_start) std::puts(" Stepsize not significant in RKQC_EX1");
      rk4_step(f, y_start, dydx_start, x_start, h, y_temp);  // ... and one full step
      error_max = 0.0;
      y_temp = y - y_temp;  // difference = error estimate
      {
        const double e = std::fabs(y_temp / y_scale);
        error_max = (error_max >= e) ? error_max : e;  // Fortran MAX(ERRMAX, ...)
      }
      error_max = error_max / tolerance;
      if (error_max > one) {  // too large: shrink the step and retry
        h = safety * h * std::pow(error_max, shrink_power);
        continue;
      }
      h_done = h;
      if (error_max > error_grow_limit)
        h_next = safety * h * std::pow(error_max, grow_power);
      else
        h_next = 4.0 * h;
      break;
    }
    y = y + y_temp * correction;  // local extrapolation
  }
};

}  // namespace rcslacpol::numerics
