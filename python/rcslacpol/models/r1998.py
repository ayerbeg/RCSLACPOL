# r1998.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# Translated from: r1998.f, rdcorr.f (Fortran RCSLACPOL, 2012 version);
#                  R1990, DR1990 of newSFs.f (version of 1/19/2026, S. Kuhn)
#                  (fit of the E143 Collaboration, Phys. Lett. B 452 (1999) 194)
#                  through the C++ translation (src/models/r1998.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""R = sigma_L/sigma_T: the E143 world fit "R1998" and the deuteron correction of R.

R1998 is a fit to the world measurements of R in DIS made by E143 with three
phenomenological forms R_a, R_b, R_c (three parameters each, fitted in the variable
log(1 + R/2)); their average is R and their spread the model uncertainty.
Reference: K. Abe et al. (E143), Phys. Lett. B 452, 194 (1999), hep-ex/9808028.
Port of ``r1998.f`` (SUBROUTINE R1998, FUNCTION DR1998) and ``rdcorr.f``.
"""
from ..fmath import exp, log, sqrt, pow, sq, ipow4, ipow5, ipow20
from collections import namedtuple

#: R, its absolute uncertainty dR, and in_fit_range [GOODFIT] (False outside x >= 0.02,
#: Q2 >= 0.3 GeV^2).
R1998Result = namedtuple("R1998Result", "R dR in_fit_range")

_A = (4.8520E-02, 5.4704E-01, 2.0621E+00, -3.8036E-01, 5.0896E-01, -2.8548E-02)
_B = (4.8051E-02, 6.1130E-01, -3.5081E-01, -4.6076E-01, 7.1697E-01, -3.1726E-02)
_C = (5.7654E-02, 4.6441E-01, 1.8288E+00, 1.2371E+01, -4.3104E+01, 4.1741E+01)
_Q2_LIMIT = .2


def dr1998(x, q2):
    """Statistical part of the uncertainty of R1998 [Fortran ``DR1998(X,Q2)``]."""
    return .0078 - .013 * x + (.070 - .39 * x + .70 * (x * x)) / (1.7 + q2)


def r1998(x, q2_in):
    """R and its uncertainty at (x, Q^2 [GeV^2]) [Fortran ``R1998(X,Q2,R,DR,GOODFIT)``].

    Below Q^2 = 0.2 GeV^2 the value at 0.2 is scaled linearly to 0 (local modification of
    11/2001 documented in the Fortran).  The Fortran modifies and restores its argument Q2;
    here it is not modified, which is equivalent.
    """
    A, B, C = _A, _B, _C
    in_fit_range = not (x < 0.02 or q2_in < 0.3)
    q2 = q2_in if q2_in >= _Q2_LIMIT else _Q2_LIMIT
    fac = 1.0 + 12.0 * q2 / (q2 + 1.0) * ((.125 * .125) / ((.125 * .125) + x * x))
    rlog = fac / log(q2 / .04)
    q2_4 = (q2 * q2) * (q2 * q2)
    a2_4 = (A[2] * A[2]) * (A[2] * A[2])
    qp2 = (A[1] / pow(q2_4 + a2_4, .25)) * (1.0 + A[3] * x + A[4] * (x * x))
    r_a = A[0] * rlog + qp2 * pow(x, A[5])
    qp2 = (1.0 + B[3] * x + B[4] * (x * x)) * (B[1] / q2 + B[2] / (q2 * q2 + .09))
    r_b = B[0] * rlog + qp2 * pow(x, B[5])
    q2thr = C[3] * x + C[4] * (x * x) + C[5] * (x * x * x)
    qp2 = C[1] / sqrt((q2 - q2thr) * (q2 - q2thr) + C[2] * C[2])
    r_c = C[0] * rlog + qp2
    R = (r_a + r_b + r_c) / 3.0
    d1 = dr1998(x, q2)
    d2 = sqrt((sq(r_a - R) + sq(r_b - R) + sq(r_c - R)) / 2.0)
    d3 = .023 * (1.0 + .5 * R)
    if q2 < 1.0 or x < 0.1:
        d3 = 1.5 * d3
    dR = sqrt(d1 * d1 + d2 * d2 + d3 * d3)
    if q2_in < _Q2_LIMIT:                       # Q2 restored, R scaled to 0
        R = q2_in / _Q2_LIMIT * R
    return R1998Result(R, dR, in_fit_range)


_RDCORR_A = (0.0, 3.95782e-01, 8.78634e-01, 1.44187e-01, 2.11798e-01, 1.66622e+00,
             3.34587e-01, 2.00212e-01, 2.16980e+00, -6.63565e-01, 2.09388e-01,
             2.95009e+00, 6.68717e-01, 3.74751e-01, -3.20000e+00, -3.20000e+00)


def rdcorr(w2, q2=None):
    """Christy-Bosted correction of R for the deuteron, E06-009 [Fortran ``rdcorr(w2,q2,drd)``].

    Used by the "dr" variant of F1F2IN09.  ``q2`` is unused, as in the Fortran.
    """
    a = _RDCORR_A
    x = w2

    def g(c, m, s):
        u = (x - m) / s
        return c * exp(-0.5 * (u * u))
    return (-0.37 + g(a[1], a[2], a[3]) + g(a[4], a[5], a[6]) + g(a[7], a[8], a[9])
            + g(a[10], a[11], a[12]) + a[13] / (1. + exp(a[14] * (x + a[15]))))


# ---- R1990 (Whitlow et al.) as written out in newSFs.f of 1/19/2026 (used by DISP) ----

def dr1990(x, q2):
    """Uncertainty part of R1990 [Fortran ``DR1990(X,Q2)``, newSFs.f 2021]."""
    qmax = 64.
    q = min(q2, qmax)
    s = .006 + .03 * (x * x)
    a = max(.05, 8.33 * x - .66)
    xlow = .020 + abs(s * log(q / a))
    xm = max(.1, x)
    xhigh = .1 * ipow20(xm) / (ipow20(.86) + ipow20(xm))
    return sqrt(xlow * xlow + xhigh * xhigh)


def r1990(x, q2):
    """R1990 (L. W. Whitlow et al., Phys. Lett. B 250 (1990) 193) and its uncertainty
    [Fortran ``R1990(X,Q2,R,DR,GOODFIT)`` of newSFs.f 2021].  Returns R1998Result
    (in_fit_range = not Q2 < 0.3)."""
    a = (0., .06723, .46714, 1.89794)
    b = (0., .06347, .57468, -.35342)
    c = (0., .05992, .50885, 2.10807)
    fac = 1 + 12. * (q2 / (1. + q2)) * ((.125 * .125) / (x * x + (.125 * .125)))
    rlog = fac / log(q2 / .04)
    q2thr = 5. * ipow5(1. - x)
    r_a = a[1] * rlog + a[2] / sqrt(sqrt(ipow4(q2) + ipow4(a[3])))
    r_b = b[1] * rlog + b[2] / q2 + b[3] / (q2 * q2 + (.3 * .3))
    r_c = c[1] * rlog + c[2] / sqrt(sq(q2 - q2thr) + c[3] * c[3])
    R = (r_a + r_b + r_c) / 3.
    d1 = dr1990(x, q2)
    d2 = sqrt((sq(r_a - R) + sq(r_b - R) + sq(r_c - R)) / 2.)
    d3 = .023 * (1. + .5 * R)
    if q2 < 1 or x < .1:
        d3 = 1.5 * d3
    dR = sqrt(d1 * d1 + d2 * d2 + d3 * d3)
    return R1998Result(R, dR, not (q2 < .3))
