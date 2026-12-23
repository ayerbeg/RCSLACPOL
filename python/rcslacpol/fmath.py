# fmath.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Mathematical functions with the IEEE behaviour of Fortran and C.

Python's ``math`` raises an exception where Fortran (and C) return NaN or infinity:
``math.sqrt(-1)``, ``math.log(0)``, ``math.pow(-2, 0.5)``, ``math.exp(1000)``; and ``x ** y``
with negative x and non-integer y even returns a *complex* number.  The original program
relies in a few places on the IEEE results (for instance ``ARC`` printed as -Infinity,
defect B12), and some integrands are evaluated at points where a branch produces NaN that
is discarded later.  The translation therefore uses these functions wherever an argument
can leave the domain; they return what gfortran's code returns.
"""
import math

_sqrt, _log, _exp, _pow = math.sqrt, math.log, math.exp, math.pow
nan, inf = math.nan, math.inf
fabs, atan, atan2, sin, cos, tan, floor = math.fabs, math.atan, math.atan2, math.sin, math.cos, math.tan, math.floor


def sq(x):
    """Fortran x**2 with an integer exponent.  gfortran computes integer powers by
    multiplication (the C++ fc::ipow<n>); Python's ``x ** 2`` calls the C pow, which differs
    from x*x by one unit in the last place for about 1 argument in 1000 (and far more often
    for higher powers).  ipow3..ipow5 follow GCC's multiplication chains (powi_table)."""
    return x * x


def ipow3(x):
    """Fortran x**3: (x*x)*x, as gfortran."""
    return (x * x) * x


def ipow4(x):
    """Fortran x**4: h = x*x; h*h, as gfortran."""
    h = x * x
    return h * h


def ipow5(x):
    """Fortran x**5: ((x*x)*x)*(x*x), as gfortran."""
    h = x * x
    return (h * x) * h


def ipow20(x):
    """Fortran x**20: h = x**5 (as ipow5); h = h*h; h*h, as gfortran (powi_table: 20 = 2*10,
    10 = 2*5; checked against the oracle, C++ fc::ipow<20>)."""
    h = ipow5(x)
    h = h * h
    return h * h


def _load_c_tgamma():
    """tgamma of the C mathematical library, through ctypes (part of the standard library;
    nothing is compiled).  None if no C library with tgamma can be loaded."""
    import ctypes
    import ctypes.util
    candidates = ["libm.so.6", ctypes.util.find_library("m"), None]   # None: symbols of the process
    for name in candidates:
        try:
            f = ctypes.CDLL(name).tgamma
        except (OSError, AttributeError, TypeError):
            continue
        f.restype = ctypes.c_double
        f.argtypes = [ctypes.c_double]
        return f
    return None


_c_tgamma = _load_c_tgamma()


def tgamma(x):
    """Gamma function as computed by the C library (tgamma), which is what gfortran's GAMMA
    intrinsic and the C++ std::tgamma call.  CPython's math.gamma is a separate
    implementation that differs from it by up to a few ulp (measured: 6 ulp, for 73 % of
    the arguments in [1, 1.05]); the old external code amplifies such differences to
    1e-5 of the cross section.  Falls back to math.gamma if no C library can be loaded."""
    if _c_tgamma is not None:
        return _c_tgamma(x)
    return math.gamma(x)


def sqrt(x):
    """sqrt(x); NaN for x < 0 (as C/Fortran)."""
    return _sqrt(x) if x >= 0.0 else nan


def log(x):
    """Natural logarithm; -inf for 0 and NaN for x < 0 (as C/Fortran)."""
    if x > 0.0:
        return _log(x)
    return -inf if x == 0.0 else nan


def log10(x):
    """Decimal logarithm; -inf for 0 and NaN for x < 0."""
    if x > 0.0:
        return math.log10(x)
    return -inf if x == 0.0 else nan


def exp(x):
    """exp(x); +inf on overflow (as C/Fortran)."""
    try:
        return _exp(x)
    except OverflowError:
        return inf


def pow(x, y):
    """x**y with real y; NaN for x < 0 and non-integer y, inf for 0**(negative) and overflow."""
    try:
        return _pow(x, y)
    except ValueError:
        if x == 0.0:
            return inf
        return nan
    except OverflowError:
        return inf if (x > 0 or float(y).is_integer() and int(y) % 2 == 0) else -inf


def div(a, b):
    """a/b with the IEEE result for b = 0 (+-inf, or NaN for 0/0)."""
    try:
        return a / b
    except ZeroDivisionError:
        if a == 0.0 or a != a:
            return nan
        return math.copysign(inf, a) * math.copysign(1.0, b)


def sign(a, b):
    """Fortran SIGN(a, b): |a| with the sign of b (b = 0 counts as positive)."""
    return abs(a) if b >= 0.0 else -abs(a)


def nint(x):
    """Fortran NINT: nearest integer, halves away from zero."""
    return int(math.floor(x + 0.5)) if x >= 0 else -int(math.floor(-x + 0.5))


def fint(x):
    """Fortran INT (and C++ static_cast<int>) of a REAL*8 on x86-64: truncation towards zero;
    NaN and values outside the INTEGER*4 range give -2147483648 (the cvttsd2si result),
    where Python's int() would raise."""
    if -2147483649.0 < x < 2147483648.0:
        return int(x)
    return -2147483648


_COS_ATAN_CUTOFF = float.fromhex("0x1.fffffffffffffp+511")


def cos_atan_gfortran(x):
    """COS(ATAN(x)) as compiled by gfortran -O2: GCC folds cos(atan(x)) into
    |x| < 0x1.fffffffffffffp+511 ? 1/sqrt(x*x+1) : 0 (verified on the oracle object
    rle155.o).  Used once: RLE155 hanger (rle155.f:506)."""
    return 1.0 / math.sqrt(x * x + 1.0) if math.fabs(x) < _COS_ATAN_CUTOFF else 0.0
