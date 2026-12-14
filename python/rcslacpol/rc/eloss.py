# eloss.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: eloss_prob.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/rc/eloss.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Energy loss of the electron by bremsstrahlung in the target materials (external
radiation), and the depolarization it causes.  Port of eloss_prob.f (L. Stuart, 1994).

Physics (references as given in the Fortran comments; see the Physics manual):

* Tsai, SLAC-PUB-848 (1971), App. B: probability I(E0, E, t) that an electron of energy E0
  has energy E after crossing t radiation lengths, I = I_b (bremsstrahlung) + I_i
  (ionisation; never implemented in the original, so I = I_b);
* Tsai, Rev. Mod. Phys. 46, 815 (1974), Eqs. 3.83-3.84: complete-screening bremsstrahlung
  spectrum, with radiation logarithms L_rad, L'_rad (Table B.2 for Z <= 4) and the Coulomb
  correction f(Z) (Eq. 3.3);
* Olsen & Maximon, Phys. Rev. 114, 887 (1959), Eqs. 6.20, 9.11, 9.13: loss of longitudinal
  polarization when the electron radiates.

Units: energies in GeV, thicknesses in radiation lengths.
"""
import math

from .. import constants
from ..fmath import pow, log, div

# Constants of eloss_prob.f
BREMS_ALPHA = 7.2973515e-3   # [ALPHA] local fine-structure constant of BREMS (not constants.alpha)


class BremsstrahlungConstants:
    """Z-dependent constants of the bremsstrahlung spectrum, left behind by
    bremsstrahlung_spectrum() for the caller (Fortran COMMON /B_ELOSS/ FZ, BZ)."""
    __slots__ = ("F_Z", "b")

    def __init__(self):
        self.F_Z = 0.0   # [FZ] F(Z) = (Z+1)/(12 (Z (L_rad - f(Z)) + L'_rad)), ~0.012 for Z = 7
        self.b = 0.0     # [BZ] b = 4/3 (1 + F(Z)) (Tsai's straggling parameter, ~1.35)


def bremsstrahlung_spectrum(y, Z):
    """Bremsstrahlung spectrum k dsigma/dk normalised to 1 + F(Z) at y = 0 (Fortran BREMS;
    Tsai RMP 46, Eq. 3.83, complete screening): (1 - y + 3/4 y^2) + (1 - y) F(Z), y = k/E.
    Uses its own alpha = 7.2973515e-3 (not constants.alpha), as in the Fortran.
    Returns (spectrum, F_Z, b)."""
    alpha = BREMS_ALPHA
    # Radiation logarithms: Tsai RMP 46 Table B.2 for Z = 1..4, otherwise the
    # Thomas-Fermi-Moliere expressions (Eqs. 3.67, 3.68).  Z is compared exactly.
    if Z == 1.0:
        L_rad, L_rad_prime = 5.31, 6.144
    elif Z == 2.0:
        L_rad, L_rad_prime = 4.79, 5.62
    elif Z == 3.0:
        L_rad, L_rad_prime = 4.74, 5.805
    elif Z == 4.0:
        L_rad, L_rad_prime = 4.71, 5.924
    else:
        L_rad = math.log(184.15) - log(Z) / 3.0
        L_rad_prime = math.log(1194.0) - 2.0 * log(Z) / 3.0
    # Coulomb correction f(Z) (Tsai Eq. 3.3, first terms of the series in (Z alpha)^2)
    za = Z * alpha
    za2 = za * za
    za4 = za2 * za2
    za6 = za4 * za2
    coulomb_f = 1.202 * za2 - 1.0369 * za4 + 1.008 * za6 / (1.0 + za2)
    F_Z = (Z + 1.0) / (12.0 * (Z * (L_rad - coulomb_f) + L_rad_prime))
    spectrum = (1.0 - y + .75 * (y * y)) + (1.0 - y) * F_Z
    b = 4.0 / 3.0 * (1.0 + F_Z)
    return spectrum, F_Z, b


def bremsstrahlung_normalization(bt, F_Z):
    """Analytic integral over 0 < y < 1 of y^(bt) phi(y) bt/y without the 1/Gamma(1+bt)
    factor, with phi = bremsstrahlung_spectrum():
    N = 1 - bt/(1+bt) + 3 bt/(4 (2+bt)) + F(Z) (1 - bt/(1+bt)).
    Divides the energy-loss densities so that they integrate to 1 (BREMSSTRAHLUNG of
    eloss_prob.f, NORMCOR of the EXTERNI*NEW integrands of externnew.f)."""
    return 1.0 - bt / (1.0 + bt) + 3.0 * bt / (4.0 * (2.0 + bt)) + F_Z * (1.0 - bt / (1.0 + bt))


def bremsstrahlung_probability(E_before, E_after, thickness, Z, consts):
    """Probability density (per GeV of E_after) that an electron of energy E_before leaves
    ``thickness`` radiation lengths with energy E_after (Fortran BREMSSTRAHLUNG; Tsai
    SLAC-PUB-848 Eqs. B.43 and B.3): I_b = (b t) y^(b t) phi(y)/k/N, k = E_before - E_after,
    y = k/E_before, with phi = bremsstrahlung_spectrum() and N its analytic integral over y.
    Updates ``consts`` (a BremsstrahlungConstants)."""
    k = E_before - E_after   # energy radiated
    y = k / E_before
    spectrum, consts.F_Z, consts.b = bremsstrahlung_spectrum(y, Z)
    spectrum_over_k = spectrum / k
    bt = consts.b * thickness
    gamma_factor = 1.0   # 1/Gamma(1+bt): cancels against the normalisation
    probability = pow(y, bt) * spectrum_over_k * thickness * consts.b * gamma_factor
    # analytic integral of y^(bt) phi(y) bt/y over 0 < y < 1 (makes the density integrate to 1)
    normalization = gamma_factor * bremsstrahlung_normalization(bt, consts.F_Z)
    return probability / normalization


def energy_loss_probability(E_before, E_after, thickness, Z, include_ionization, consts):
    """Fortran ELOSS_PROB: I(E0, E, t) = I_b (the ionisation term was never implemented and
    ``include_ionization`` is ignored, as in the original)."""
    ionization = 0.0   # "not yet implemented" in the Fortran
    return ionization + bremsstrahlung_probability(E_before, E_after, thickness, Z, consts)


def _powi(x, m):
    """x**m for a run-time integer m >= 0 (libgcc __powidf2 multiplication order)."""
    n = m
    y = x if n % 2 else 1.0
    n >>= 1
    while n:
        x = x * x
        if n % 2:
            y = y * x
        n >>= 1
    return y


def gamma_function_polynomial(x):
    """Gamma function by the 8-term polynomial of Arfken (Eq. 10.56) (Fortran GAMMA of
    eloss_prob.f).  Not used by the calculation: in extern.f the name GAMMA resolves to the
    Fortran 2008 intrinsic; kept for the unit test."""
    B = (0.0, -0.577191652, 0.988205891, -0.897056937, 0.918206857, -0.756704078, 0.482199394,
         -0.193527818, 0.035868343)
    y, recursion_factor = x, 1.0
    while y > 1.0:   # Gamma(1+y) = y Gamma(y): bring y into [0, 1]
        recursion_factor = recursion_factor * y
        y = y - 1.0
    while y < 0.0:
        recursion_factor = div(recursion_factor, y + 1.0)   # Fortran: +-Inf at negative integers
        y = y + 1.0
    g = 1.0
    for n in range(1, 9):
        g = g + B[n] * _powi(y, n)
    g = g * recursion_factor
    return g / x   # Gamma(x) = Gamma(1+x)/x


def bremsstrahlung_depolarization(E_before, E_after, Z):
    """Fractional loss of longitudinal polarization of an electron that radiates a photon and
    goes from E_before to E_after (Fortran DEPOLARIZATION; Olsen & Maximon 1959, Eqs. 6.20,
    9.11, 9.13, complete screening).  0 for k = 0, growing like k^2.  Used by the external RC
    when beam_depolarization is on."""
    total = 0.0
    za = Z * constants.alpha
    for i in range(1, 21):
        total = total + 1.0 / (float(i) * (float(i * i) + za * za))
    coulomb_f = za * za * total
    log_screening = log(183.0 / pow(Z, 1.0 / 3.0))
    psi1 = 4.0 * (log_screening - coulomb_f)
    psi2 = psi1 - 2.0 / 3.0
    k = E_before - E_after
    xi = 1.0   # the Fortran's XI1Z (screening parameter for complete screening)
    return k * k * (psi1 - xi * xi * (psi1 - 2.0 * psi2 / 3.0)) / (
        (E_before * E_before + E_after * E_after) * psi1 - 2.0 * E_before * E_after * psi2 / 3.0)
