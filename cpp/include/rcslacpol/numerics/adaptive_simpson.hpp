/*
 * adaptive_simpson.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: util_opt3.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file adaptive_simpson.hpp
 * @brief Adaptive Simpson integration with Richardson extrapolation (the QUADMO routine of
 *        the Fortran, util_opt3.f, QUADMO1..QUADMO4).
 *
 * Used for every integral of the internal radiative correction (elastic, quasi-elastic and
 * inelastic tails) and for the integrals of the external correction (externnew.f).
 * The four Fortran copies QUADMO1..4 have identical bodies; they exist only because
 * Fortran 77 has no recursion and the RC integrals are nested.  In C++ one recursive
 * function serves all.
 *
 * Algorithm (identical to the Fortran, which is a goto-based version of it):
 *  - each interval [left, right] carries f(left), f(mid), f(right) and its parent's
 *    Simpson estimate of it; f is evaluated at the two quarter points, giving Simpson
 *    estimates of the two halves (the factor 1/12 is applied only to the final sum);
 *  - abs_area accumulates a running estimate of the integral of |f| over the whole range
 *    (it is shared by all intervals, so the order of evaluation matters);
 *  - an interval is accepted when |parent estimate - (left + right)| <= tolerance * abs_area
 *    and it is at least at depth 3; the accepted value is the Richardson-extrapolated
 *    (16 (left+right) - parent) / 15;
 *  - otherwise it is bisected and the halves are refined, left first.  The left half is
 *    refined with tolerance/1.4, the right half with the *unchanged* tolerance (Fortran:
 *    EPSX(LEVEL) is saved before the division; see defect B50);
 *  - at depth 24 the interval is accepted without extrapolation and counted in
 *    n_max_level (a sign that the integrand is singular or the tolerance too small).
 *
 * The integrand is evaluated in exactly the Fortran order (left end, midpoint, right end,
 * then the quarter points of each interval, left subtree first).  This matters because
 * several integrands remember their last argument/result.
 */
#pragma once

namespace rcslacpol::numerics {

namespace detail {

/// State of one adaptive-Simpson integration (see adaptive_simpson()).
template <class Integrand>
class AdaptiveSimpson {
 public:
  explicit AdaptiveSimpson(Integrand& f) : f_(f) {}

  /// Integral of f over [lower, upper] times 12 (the Simpson weights without the 1/12).
  double run(double lower, double upper, double tolerance) {
    abs_area_ = 0.0;
    n_max_level_ = 0;
    const double f_lower = f_(lower);
    const double f_mid = f_(0.5 * (lower + upper));
    const double f_upper = f_(upper);
    return refine(lower, upper, f_lower, f_mid, f_upper, 0.0, tolerance, 1);
  }

  int n_max_level() const { return n_max_level_; }

 private:
  static constexpr int min_level = 3;   ///< intervals are always bisected down to this depth
  static constexpr int max_level = 24;  ///< deepest bisection; accepted without extrapolation

  /// Refines [left, right] (depth `level`) whose parent estimate is `parent_estimate`;
  /// returns 12 x its integral.
  double refine(double left, double right, double f_left, double f_mid, double f_right,
                double parent_estimate, double tolerance, int level) {
    const double mid = 0.5 * (left + right);
    const double width = right - left;
    if (width != 0) {
      const double f_left_quarter = f_(0.5 * (left + mid));
      const double f_right_quarter = f_(0.5 * (mid + right));
      const double estimate_left = (f_left + 4.0 * f_left_quarter + f_mid) * width;
      const double estimate_right = (f_mid + 4.0 * f_right_quarter + f_right) * width;
      const double estimate = estimate_left + estimate_right;
      const double area = __builtin_fabs(estimate_left) + __builtin_fabs(estimate_right);
      abs_area_ = area + abs_area_ - __builtin_fabs(parent_estimate);
      if (level == max_level) {  // give up refining: accept the plain Simpson value
        n_max_level_ = n_max_level_ + 1;
        return estimate;
      }
      const bool converged = !(__builtin_fabs(parent_estimate - estimate) > (tolerance * abs_area_));
      if (converged && level >= min_level) return (1.6e1 * estimate - parent_estimate) / 15.0;
      const double left_half = refine(left, mid, f_left, f_left_quarter, f_mid, estimate_left,
                                      tolerance / 1.4, level + 1);
      const double right_half = refine(mid, right, f_mid, f_right_quarter, f_right, estimate_right,
                                       tolerance, level + 1);  // unchanged tolerance (B50)
      return left_half + right_half;
    }
    // Zero-width interval (underflow): keep the parent's estimate.  At depth 1 (lower ==
    // upper) the Fortran reads RETRN(0) out of bounds; all callers avoid that case.
    return level > 1 ? parent_estimate : 0.0;
  }

  Integrand& f_;          ///< the integrand, called as f(x) -> double
  double abs_area_ = 0;   ///< running estimate of the integral of |f| (x 12) [Fortran ABAREA]
  int n_max_level_ = 0;   ///< intervals that reached max_level [Fortran NLVL]
};

}  // namespace detail

/**
 * Integral of f over [lower, upper] by adaptive Simpson integration (Fortran QUADMO).
 * @param f            integrand, called as f(x) -> double
 * @param lower,upper  integration limits (lower == upper is not allowed, as in the Fortran)
 * @param tolerance    relative accuracy, with respect to the integral of |f| [Fortran EPSLON];
 *                     RCSLACPOL uses run_constants.integration_tolerance (1e-4)
 * @param n_max_level  out: number of sub-intervals that reached the maximum depth (24)
 */
template <class Integrand>
double adaptive_simpson(Integrand&& f, double lower, double upper, double tolerance, int& n_max_level) {
  detail::AdaptiveSimpson<Integrand> integrator(f);
  const double twelve_times_integral = integrator.run(lower, upper, tolerance);
  n_max_level = integrator.n_max_level();
  return twelve_times_integral / 12.0;
}

}  // namespace rcslacpol::numerics
