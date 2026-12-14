# form_factors.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: newSFs.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/models/form_factors.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Elastic form factors of the 2012 model set (``newSFs.f``): nucleon, deuteron and 3He.

They give the elastic radiative tails (coherent nuclear peak) and the quasi-elastic tail
(incoherent sum over nucleons, Pauli-suppressed).  Elastic structure functions in terms of
the Sachs form factors (Rosenbluth form), tau = Q^2/(4 M^2), as used by
:meth:`rcslacpol.models.sf2012.StructureFunctions2012.elas`::

    W1 = 2 M tau G_M^2,  W2 = 2 M (G_E^2 + tau G_M^2)/(1 + tau)   (delta(W^2 - M^2) removed)
    G1 = G_M (G_E + tau G_M)/(M (1 + tau)),  G2 = G_M (G_E - G_M)/(2 M (1 + tau))
"""
from math import fabs
from ..fmath import exp, sqrt
from collections import namedtuple

from .. import constants
from .model_constants import PROTON_MAGNETIC_MOMENT, NEUTRON_MAGNETIC_MOMENT, DIPOLE_MASS2

# ---- constants of the form factors of newSFs.f [Fortran name]
NUCLEON_MASS2 = 0.88172        # [0.88172] M^2 in tau of NewFORM [GeV^2] (= 0.939^2, rounded)
HE3_MASS = 2.80833             # [MHE3 in FFHE3new] 3He mass [GeV] (2.80841 in radcon.inc)
HE3_MAGNETIC_MOMENT = -3.2     # [MUHE3] 3He magnetic moment [nuclear magnetons]
HBARC2_GEV2_FM2 = 0.0389379    # [HBARC2] (hbar c)^2 [GeV^2 fm^2]: Q^2 to fm^-2

#: Sachs form factors of proton and neutron (G_M in nuclear magnetons, G_M(0) = mu).
NucleonFormFactors = namedtuple("NucleonFormFactors", "GEp GEn GMp GMn")


def nucleon_form_factors(model, Q2):
    """Nucleon form factors [Fortran ``NewFORM(IG,QQG,GEP,GEN,GMP,GMN)``, SEK 3-Oct-2007].

    Parameters
    ----------
    model : int
        21: "true" proton form factors (used for the spin structure functions), rational fit
        of the Arrington et al. type; 22: "fudged" fit tuned to cross sections (used for
        W1, W2).  Any other value prints ``Wrong Farm Factor Model`` and returns zeros, as
        the Fortran does.
    Q2 : float
        four-momentum transfer squared [GeV^2].

    Returns
    -------
    NucleonFormFactors
        GMn from a continued-fraction fit (CLAS/Mainz), GEn of Galster form (Madey).
    """
    nucleon_mass2_fit = NUCLEON_MASS2
    mu_p, mu_n = PROTON_MAGNETIC_MOMENT, NEUTRON_MAGNETIC_MOMENT
    tau = Q2 / (4.0 * nucleon_mass2_fit)
    if model == 21:
        GEp = (1.0 + tau * (3.439 + tau * (-1.602 + tau * 0.068))) / \
              (1.0 + tau * (15.055 + tau * (48.061 + tau * (99.304 + tau * (0.012 + tau * 8.65)))))
        GMp = mu_p * (1.0 + tau * (-1.465 + tau * (1.26 + tau * 0.262))) / \
              (1.0 + tau * (9.627 + tau * tau * tau * (11.179 + tau * 13.245)))
    elif model == 22:
        GEp = (1.0 + tau * (-1.651 + tau * (1.287 + tau * (-0.185)))) / \
              (1.0 + tau * (9.531 + tau * (0.591 + tau * tau * tau * 4.994)))
        GMp = mu_p * (1.0 + tau * (-2.151 + tau * (4.261 + tau * 0.159))) / \
              (1.0 + tau * (8.647 + tau * (0.001 + tau * (5.245 + tau * (82.817 + tau * 14.191)))))
    else:
        print(" Wrong Farm Factor Model")
        return NucleonFormFactors(0.0, 0.0, 0.0, 0.0)
    GMn = mu_n / (1.0 + 3.26 * Q2 / (1 - 0.272 * Q2 / (1 + 0.0123 * Q2 / (1 - 2.52 * Q2 / (1 + 2.55 * Q2)))))
    t = 1.0 + Q2 / DIPOLE_MASS2
    G_dipole = 1.0 / (t * t)
    GEn = 0.888 * (-mu_n) * tau * G_dipole / (1.0 + 3.21 * tau)
    return NucleonFormFactors(GEp, GEn, GMp, GMn)


def deuteron_form_factors(Q2):
    """Deuteron "G_E, G_M" [Fortran ``FFDnew(Q2,GE,GM)``, L. Stuart 2/94].

    From fits of the elastic structure functions A(Q^2) and B(Q^2), assuming the
    nucleon-like Rosenbluth form B = 2 tau G_M^2, A = (G_E^2 + tau G_M^2)/(1 + tau),
    tau = Q^2/(4 M_d^2).  The error branches of the Fortran are dead (local
    ``ERROR = .FALSE.``) and not ported.

    Returns
    -------
    (GE, GM) : tuple of float
    """
    BQA, BQB, BQC, BQD, BQE = 0.0046, 6.8, 9.44e-09, 5.46, 1.6588
    AQA, AQB, AQC, AQD, AQE = 24.4819, -75.0541, 162.5866, 3.1238, 1.3093
    q2sq = Q2 * Q2
    p = AQA * (q2sq * q2sq) + AQB * (Q2 * Q2 * Q2) + AQC * q2sq + AQD * Q2 + AQE
    A_struct = 1.0 / (p * p)
    d = sqrt(Q2) - BQE
    B_struct = BQA * exp((-BQB) * Q2) + BQC * exp((-BQD) * (d * d))
    tau = Q2 / (4.0 * constants.deuteron_mass * constants.deuteron_mass)
    GM = sqrt(B_struct / (2.0 * tau)) if B_struct > 0.0 else 0.0
    if A_struct * (1.0 + tau) > tau * GM * GM:
        GE = sqrt(A_struct * (1.0 + tau) - tau * GM * GM)
    else:
        GE = 0.0
    return GE, GM


def he3_form_factors(Q2):
    """3He charge and magnetic form factors [Fortran ``FFHE3new(Q2,GE,GM)``].

    McCarthy et al., Phys. Rev. C 15, 1396 (1977) below 0.8 GeV^2; Arnold et al.,
    Phys. Rev. Lett. 40, 1429 (1978) above 0.7 GeV^2; linear blending in between.

    Returns
    -------
    (GE, GM) : tuple of float
        Z F_C and Z mu F_M (Z = 2, mu = -3.2).
    """
    mu_he3, he3_mass, hbarc2_GeV_fm = HE3_MAGNETIC_MOMENT, HE3_MASS, HBARC2_GEV2_FM2
    AFC, BFC, CFC, DFC, PFC, Q0FC = 0.675, 0.366, 0.836, -0.00678, 0.9, 3.98
    AFM, BFM, CFM = 0.654, 0.456, 0.821
    AA, BA = 0.034, 2.72
    F_charge = 0.0          # a SAVEd local in the Fortran; every path sets it before use
    tau = Q2 / (4.0 * he3_mass * he3_mass)
    Q2_fm = Q2 / hbarc2_GeV_fm
    q_fm = sqrt(Q2_fm)
    if Q2 < 0.8:
        t = (q_fm - Q0FC) / PFC
        F_charge = fabs(exp((-AFC) * AFC * Q2_fm) - BFC * BFC * Q2_fm * exp((-CFC) * CFC * Q2_fm)
                        + DFC * exp(-(t * t)))
    F_magnetic = fabs(exp((-AFM) * AFM * Q2_fm) - BFM * BFM * Q2_fm * exp((-CFM) * CFM * Q2_fm))
    if Q2 > 0.7:
        A_struct = AA * exp((-BA) * Q2)
        F_charge_high = sqrt(fabs(A_struct * A_struct * (1.0 + tau)
                                  - F_magnetic * F_magnetic * mu_he3 * mu_he3 * tau))
        if Q2 >= 0.8:
            F_charge = F_charge_high
        else:                                   # continuity over the overlap region
            weight_high = (Q2 - 0.7) / 0.1
            F_charge = weight_high * F_charge_high + (1.0 - weight_high) * F_charge
    Z = 2.0                                     # Z absorbed from the Mott cross section
    return Z * fabs(F_charge), Z * mu_he3 * fabs(F_magnetic)
