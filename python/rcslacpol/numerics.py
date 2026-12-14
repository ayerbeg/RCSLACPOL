# numerics.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: util_opt3.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (include/rcslacpol/numerics/)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Integrators of the Fortran (util_opt3.f), ported unchanged in algorithm and evaluation order.

* :func:`adaptive_simpson` -- QUADMO1..QUADMO4: adaptive Simpson integration with Richardson
  extrapolation, used for every integral of the internal radiative correction (elastic,
  quasi-elastic and inelastic tails) and for the integrals of the external correction
  (externnew.f).  The four Fortran copies have identical bodies; they exist only because
  Fortran 77 has no recursion and the RC integrals are nested.  Here one recursive
  function serves all.
* :class:`RungeKuttaQuadrature` -- ODEINT_EX1 / RKQC_EX1 / RK4_EX1 / OPT_DERIVS_EXT1, the
  Numerical Recipes (1st edition, 1986) odeint/rkqc/rk4 for a single variable, used by the
  old external RC code (external_code = 1, extern.f).

Adaptive Simpson algorithm (identical to the Fortran, which is a goto-based version of it):

- each interval [left, right] carries f(left), f(mid), f(right) and its parent's Simpson
  estimate of it; f is evaluated at the two quarter points, giving Simpson estimates of the
  two halves (the factor 1/12 is applied only to the final sum);
- abs_area accumulates a running estimate of the integral of |f| over the whole range (it is
  shared by all intervals, so the order of evaluation matters);
- an interval is accepted when |parent estimate - (left + right)| <= tolerance * abs_area and
  it is at least at depth 3; the accepted value is (16 (left+right) - parent)/15;
- otherwise it is bisected and the halves are refined, left first.  The left half is refined
  with tolerance/1.4, the right half with the *unchanged* tolerance (Fortran: EPSX(LEVEL) is
  saved before the division; defect B50);
- at depth 24 the interval is accepted without extrapolation and counted in n_max_level.

The integrand is evaluated in exactly the Fortran order (left end, midpoint, right end, then
the quarter points of each interval, left subtree first).  This matters because several
integrands remember their last argument/result -- and it is the reason why the integration
is not vectorised with NumPy here: a breadth-first, vectorised version would visit the
points in another order and accept other intervals.
"""
import math

_fabs = math.fabs


class _Simpson:
    __slots__ = ("f", "abs_area", "n_max_level")
    MIN_LEVEL = 3     # intervals are always bisected down to this depth
    MAX_LEVEL = 24    # deepest bisection; accepted without extrapolation

    def __init__(self, f):
        self.f = f
        self.abs_area = 0.0     # [ABAREA] running estimate of the integral of |f| (x 12)
        self.n_max_level = 0    # [NLVL] intervals that reached MAX_LEVEL

    def refine(self, left, right, f_left, f_mid, f_right, parent_estimate, tolerance, level):
        """12 x the integral over [left, right] (depth ``level``)."""
        mid = 0.5 * (left + right)
        width = right - left
        if width != 0:
            f = self.f
            f_lq = f(0.5 * (left + mid))
            f_rq = f(0.5 * (mid + right))
            est_l = (f_left + 4.0 * f_lq + f_mid) * width
            est_r = (f_mid + 4.0 * f_rq + f_right) * width
            estimate = est_l + est_r
            area = _fabs(est_l) + _fabs(est_r)
            self.abs_area = area + self.abs_area - _fabs(parent_estimate)
            if level == 24:          # give up refining: accept the plain Simpson value
                self.n_max_level += 1
                return estimate
            converged = not (_fabs(parent_estimate - estimate) > (tolerance * self.abs_area))
            if converged and level >= 3:
                return (1.6e1 * estimate - parent_estimate) / 15.0
            left_half = self.refine(left, mid, f_left, f_lq, f_mid, est_l, tolerance / 1.4, level + 1)
            right_half = self.refine(mid, right, f_mid, f_rq, f_right, est_r, tolerance, level + 1)  # B50
            return left_half + right_half
        # Zero-width interval (underflow): keep the parent's estimate.  At depth 1 (lower ==
        # upper) the Fortran reads RETRN(0) out of bounds; all callers avoid that case.
        return parent_estimate if level > 1 else 0.0


def adaptive_simpson(f, lower, upper, tolerance):
    """Integral of f over [lower, upper] by adaptive Simpson integration (Fortran QUADMO).

    Parameters
    ----------
    f : callable
        integrand, f(x) -> float
    lower, upper : float
        integration limits (lower == upper is not allowed, as in the Fortran)
    tolerance : float
        relative accuracy, with respect to the integral of |f| [EPSLON]; RCSLACPOL uses
        run_constants.integration_tolerance (1e-4)

    Returns
    -------
    (integral, n_max_level) -- n_max_level = number of sub-intervals that reached the
    maximum depth (24), a sign that the integrand is singular or the tolerance too small.
    """
    s = _Simpson(f)
    f_lower = f(lower)
    f_mid = f(0.5 * (lower + upper))
    f_upper = f(upper)
    twelve = s.refine(lower, upper, f_lower, f_mid, f_upper, 0.0, tolerance, 1)
    return twelve / 12.0, s.n_max_level


class RungeKuttaQuadrature:
    """Adaptive Runge-Kutta quadrature (ODEINT_EX1 with NVAR = 1).

    The integral I = int_{x1}^{x2} f(x) dx is obtained by integrating dy/dx = f(x),
    y(x1) = y_start, with 4th-order Runge-Kutta steps and step doubling: each step is done
    once with h and twice with h/2; the difference estimates the error and is also used to
    improve the result (local extrapolation, factor ~1/15).

    Remembered integrand values (Fortran COMMON /LATEST_EX1/, kept on purpose): the last ten
    (x, f(x)) pairs are stored and a stored value is returned whenever the same x is
    requested again.  The store is keyed on x ONLY and is never cleared, so it is shared by
    all integrands and all kinematic points (defect B36).  This changes the results slightly
    and is reproduced; it lives in this object, which the external RC keeps for the whole
    run.  (The Fortran's intermediate-point storage /PATH_EX1/ is never enabled and is not
    ported.)
    """

    def __init__(self):
        self.x_last = [0.0] * 11      # [XLAST] last ten arguments (1-based)
        self.dydx_last = [0.0] * 11   # [DYDXLAST] and the integrand values
        self.i_last = 0               # [ILAST] slot written last

    def integrate(self, f, y_start, x1, x2, tolerance, first_step, min_step):
        """Returns y_start + int_{x1}^{x2} f(x) dx.  After 10000 steps the integration is
        abandoned and y_start returned (as in the Fortran)."""
        x = x1
        h = math.copysign(_fabs(first_step), x2 - x1)   # Fortran SIGN(H1, X2-X1)
        y = y_start
        for _ in range(10000):
            dydx = self._derivative(f, x)
            y_scale = _fabs(y) + _fabs(h * dydx) + 1.0e-30
            if (x + h - x2) * (x + h - x1) > 0.0:          # do not step past x2
                h = x2 - x
            y, dydx, x, h_done, h_next = self._quality_controlled_step(f, y, dydx, x, h, tolerance, y_scale)
            if (x - x2) * (x2 - x1) >= 0.0:                 # reached x2
                return y
            if _fabs(h_next) < min_step:
                print(" Stepsize < min in ODEINT_EX1")
            h = h_next
        print(" Too many steps.")
        return y_start

    def _derivative(self, f, x):
        """f(x), or the stored value if x is one of the last ten arguments (OPT_DERIVS_EXT1)."""
        xl = self.x_last
        for i in range(1, 11):
            if x == xl[i]:
                return self.dydx_last[i]
        value = f(x)
        self.i_last += 1
        if self.i_last == 11:
            self.i_last = 1
        xl[self.i_last] = x
        self.dydx_last[self.i_last] = value
        return value

    def _rk4_step(self, f, y, dydx, x, h):
        """One classical 4th-order Runge-Kutta step of size h from (x, y) (RK4_EX1)."""
        half_h = h * 0.5
        h_over_6 = h / 6.0
        x_half = x + half_h
        # The integrand does not depend on y, so the two midpoint slopes are equal (the
        # Fortran still evaluates both; the second comes from the stored values).
        slope_t = self._derivative(f, x_half)
        slope_m = self._derivative(f, x_half)
        slope_m = slope_t + slope_m
        slope_t = self._derivative(f, x + h)
        return y + h_over_6 * (dydx + slope_t + 2.0 * slope_m)

    def _quality_controlled_step(self, f, y, dydx, x, h_try, tolerance, y_scale):
        """Step with error control (RKQC_EX1): tries h_try, shrinks it until the error is
        below tolerance; returns (y, dydx, x, h_done, h_next)."""
        correction, safety, error_grow_limit = 0.0666666667, 0.9, 6.0e-4   # 1/15 rounded as in the Fortran
        x_start, y_start, dydx_start = x, y, dydx
        h = h_try
        while True:
            half_h = 0.5 * h
            y_temp = self._rk4_step(f, y_start, dydx_start, x_start, half_h)   # two half steps ...
            x = x_start + half_h
            dydx = self._derivative(f, x)
            y = self._rk4_step(f, y_temp, dydx, x, half_h)
            x = x_start + h
            if x == x_start:
                print(" Stepsize not significant in RKQC_EX1")
            y_temp = self._rk4_step(f, y_start, dydx_start, x_start, h)       # ... and one full step
            error_max = 0.0
            y_temp = y - y_temp                                                # error estimate
            e = _fabs(y_temp / y_scale)
            error_max = error_max if error_max >= e else e
            error_max = error_max / tolerance
            if error_max > 1.0:   # too large: shrink the step and retry
                h = safety * h * math.pow(error_max, -0.25)
                continue
            h_done = h
            if error_max > error_grow_limit:
                h_next = safety * h * math.pow(error_max, -0.2)
            else:
                h_next = 4.0 * h
            break
        y = y + y_temp * correction    # local extrapolation
        return y, dydx, x, h_done, h_next
