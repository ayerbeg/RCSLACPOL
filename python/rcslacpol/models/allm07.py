# allm07.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# Translated from: f2allm.f (Fortran RCSLACPOL, 2012 version);
#                  F2ALLM of newSFs.f (version of 1/19/2026, S. Kuhn): allm97_F2
#                  (D. Gabbert, L. De Nardo)
#                  through the C++ translation (src/models/allm07.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""sigma_tot(gamma* p) and F2 of the proton: the ALLM functional form, 2007 refit.

The ALLM parametrization (Abramowicz, Levin, Levy, Maor) of the total virtual-photon proton
cross section sigma_tot = sigma_T + sigma_L, as a sum of a Pomeron and a Reggeon term,
F2 = Q^2/(Q^2 + m0^2) (F2_P + F2_R), refitted in 2007 to the world data including HERA.
The 2012 code uses it for the proton F2 in the DIS region (W^2 > 6-9 GeV^2).

Port of ``f2allm.f`` (SUBROUTINE SIGMATOT_PARAM) by D. Gabbert and L. De Nardo,
DESY 07-107, arXiv:0708.3196.  Parameters and covariance matrix are read from
``F2ALLM07.inp1`` / ``F2ALLM07.inp2`` (23 parameters).  The local names (XP, XR, AP, BP,
CP, AR, BR, CR, T, ...) follow the published code and the ALLM notation on purpose.
"""
import os
from ..fmath import log, sqrt, pow, sq
from collections import namedtuple

import numpy as np

# PARAMETERs of f2allm.f [same names].  They belong to the published fit, so they keep
# their values (PI with 6 digits, its own proton mass: defect B54); single-precision
# literals of the Fortran, their decimal values here.
PI = 3.14159            # [PI]
MP = 0.9382723          # [MP] proton mass [GeV]
ALPHA = 0.00729735257   # [ALPHA] fine-structure constant
HBARC = 1.97327E-16     # [HBARC] hbar c [GeV m]
MPBARN = 1.E-28         # [MPBARN] m^2 per barn

#: sigma_tot and its error [microbarn], F2 and its error (-999 for Q2 = 0), and the
#: kinematics after the call (the Fortran overwrites x or W2).
AllmResult = namedtuple("AllmResult", "sigma_tot sigma_tot_error F2 F2_error x W2")


class Allm07:
    """ALLM07 fit, with the parameters read from ``data_dir``.

    Parameters
    ----------
    data_dir : str
        folder with ``F2ALLM07.inp1`` (23 lines ``value error``) and ``F2ALLM07.inp2``
        (23 x 23 covariance matrix, one number per line).
    """

    def __init__(self, data_dir="."):
        p1 = os.path.join(data_dir, "F2ALLM07.inp1")
        p2 = os.path.join(data_dir, "F2ALLM07.inp2")
        try:
            with open(p1) as f:
                v1 = [float(t) for t in f.read().split()]
            with open(p2) as f:
                v2 = [float(t) for t in f.read().split()]
        except OSError as e:
            raise RuntimeError(f"Allm07: cannot open F2ALLM07.inp1/inp2 in {data_dir}") from e
        if len(v1) < 46 or len(v2) < 529:
            raise RuntimeError("Allm07: read error in F2ALLM07.inp1/inp2")
        # 1-based like the Fortran: PAR[1..23]
        self.par = [0.0] + v1[0:46:2]
        self.epar = [0.0] + v1[1:46:2]
        self.cov = np.array(v2[:529]).reshape(23, 23)

    def evaluate(self, XBJ, QSQR, WSQR, FLAG):
        """sigma_tot and F2 of the proton [Fortran ``SIGMATOT_PARAM``].

        FLAG == 2: (Q2, W2) are the input and x is recomputed; otherwise (x, Q2) are the
        input and W2 is recomputed.
        """
        PAR = self.par
        DADP = [0.0] * 24
        NU = (WSQR - MP * MP + QSQR) / (2 * MP)
        if FLAG == 2:
            XBJ = QSQR / (2 * MP * NU)
        else:
            WSQR = (1 - XBJ) / XBJ * QSQR + MP * MP
        P = pow
        if QSQR != 0.:
            T = log(log((QSQR + PAR[4]) / PAR[5]) / log(PAR[4] / PAR[5]))
            XP = (1. + (WSQR - MP * MP) / (QSQR + PAR[2]))
            XR = (1. + (WSQR - MP * MP) / (QSQR + PAR[3]))
            AP = PAR[6] + (PAR[6] - PAR[7]) * (1. / (1 + P(T, PAR[8])) - 1.)
            BP = PAR[9] + PAR[10] * P(T, PAR[11])
            CP = PAR[12] + (PAR[12] - PAR[13]) * (1. / (1 + P(T, PAR[14])) - 1.)
            AR = PAR[15] + PAR[16] * P(T, PAR[17])
            BR = PAR[18] + PAR[19] * P(T, PAR[20])
            CR = PAR[21] + PAR[22] * P(T, PAR[23])
            FP = CP * P(XP, -AP) * P(1 - XBJ, BP)
            FR = CR * P(XR, -AR) * P(1 - XBJ, BR)
            Q1 = QSQR + PAR[1]
            A = 1. / Q1 * (FP + FR)
            xpa, xra = P(XP, -AP), P(XR, -AR)
            omb, omr = P(1 - XBJ, BP), P(1 - XBJ, BR)
            l1x = log(1 - XBJ)
            DADP[1] = -1. / Q1 * A
            DADP[2] = 1. / Q1 * CP * omb * AP * P(XP, -AP - 1) * (WSQR - MP * MP) / sq(QSQR + PAR[2])
            DADP[3] = 1. / Q1 * CR * omr * AR * P(XR, -AR - 1) * (WSQR - MP * MP) / sq(QSQR + PAR[3])
            # DADP(4) and DADP(5) share the same bracket
            d = -xpa * omb * (PAR[12] - PAR[13]) * PAR[14] * P(T, PAR[14] - 1) / sq(1 + P(T, PAR[14]))
            d = d - CP * xpa * omb * log(1. / XP) * (PAR[6] - PAR[7]) * PAR[8] * P(T, PAR[8] - 1) / sq(1 + P(T, PAR[8]))
            d = d + CP * xpa * omb * l1x * PAR[10] * PAR[11] * P(T, PAR[11] - 1)
            d = d + xra * omr * PAR[22] * PAR[23] * P(T, PAR[23] - 1)
            d = d + CR * xra * omr * log(1. / XR) * PAR[16] * PAR[17] * P(T, PAR[17] - 1)
            d = d + CR * xra * omr * l1x * PAR[19] * PAR[20] * P(T, PAR[20] - 1)
            DADP[4] = d * 1. / Q1 * (1. / (QSQR + PAR[4]) * 1. / log((QSQR + PAR[4]) / PAR[5])
                                     - 1. / PAR[4] / log(PAR[4] / PAR[5]))
            DADP[5] = d * 1. / Q1 * 1. / PAR[5] * (1. / log(PAR[4] / PAR[5]) - 1. / log((QSQR + PAR[4]) / PAR[5]))
            t8, t11, t14 = P(T, PAR[8]), P(T, PAR[11]), P(T, PAR[14])
            t17, t20, t23 = P(T, PAR[17]), P(T, PAR[20]), P(T, PAR[23])
            lT = log(T)
            DADP[6] = 1. / Q1 * CP * omb * xpa * 1. / (1 + t8) * log(XP)
            DADP[7] = 1. / Q1 * CP * omb * xpa * (1 - 1. / (1 + t8)) * log(1. / XP)
            DADP[8] = -1. / Q1 * CP * omb * xpa * ((PAR[6] - PAR[7]) / sq(1 + t8)) * t8 * lT * log(1. / XP)
            DADP[9] = 1. / Q1 * CP * xpa * omb * l1x
            DADP[10] = 1. / Q1 * CP * xpa * omb * l1x * t11
            DADP[11] = 1. / Q1 * CP * xpa * omb * l1x * PAR[10] * t11 * lT
            DADP[12] = 1. / Q1 * xpa * omb / (1 + t14)
            DADP[13] = 1. / Q1 * xpa * omb * (1 - 1. / (1 + t14))
            DADP[14] = -1. / Q1 * xpa * omb * (PAR[12] - PAR[13]) / sq(1 + t14) * t14 * lT
            DADP[15] = 1. / Q1 * CR * omr * xra * log(1. / XR)
            DADP[16] = 1. / Q1 * CR * omr * xra * log(1. / XR) * t17
            DADP[17] = 1. / Q1 * CR * omr * xra * log(1. / XR) * PAR[16] * t17 * lT
            DADP[18] = 1. / Q1 * CR * xra * omr * l1x
            DADP[19] = 1. / Q1 * CR * xra * omr * l1x * t20
            DADP[20] = 1. / Q1 * CR * xra * omr * l1x * PAR[19] * t20 * lT
            DADP[21] = 1. / Q1 * xra * omr
            DADP[22] = 1. / Q1 * xra * omr * t23
            DADP[23] = 1. / Q1 * xra * omr * PAR[22] * t23 * lT
            DA = self._error(DADP)
            conv = 4 * (PI * PI) * ALPHA / QSQR / (1 - XBJ) * (QSQR + 4 * MP * MP * XBJ * XBJ) / QSQR * QSQR * HBARC * HBARC / MPBARN
            return AllmResult(A * conv, DA * conv, A * QSQR, DA * QSQR, XBJ, WSQR)
        w = WSQR - MP * MP
        A = 1. / PAR[1] * (PAR[12] * P(1 + w / PAR[2], -PAR[6]) + PAR[21] * P(1 + w / PAR[3], -PAR[15]))
        DADP[1] = -1. / PAR[1] * A
        DADP[2] = 1. / PAR[1] * PAR[12] * PAR[6] * P(1 + w / PAR[2], -PAR[6] - 1) * w / P(PAR[2], 2.)
        DADP[3] = 1. / PAR[1] * PAR[21] * PAR[15] * P(1 + w / PAR[3], -PAR[15] - 1) * w / (PAR[3] * PAR[3])
        DADP[6] = -1. / PAR[1] * PAR[12] * P(1 + w / PAR[2], -PAR[6]) * log(1 + w / PAR[2])
        DADP[12] = 1. / PAR[1] * P(1 + w / PAR[2], -PAR[6])
        DADP[15] = -1. / PAR[1] * PAR[21] * P(1 + w / PAR[3], -PAR[15]) * log(1 + w / PAR[3])
        DADP[21] = 1. / PAR[1] * P(1 + w / PAR[3], -PAR[15])
        DA = self._error(DADP)
        conv = (4 * (PI * PI) * ALPHA) * ((HBARC * HBARC) / MPBARN)
        return AllmResult(A * conv, DA * conv, -999., -999., XBJ, WSQR)

    def _error(self, DADP):
        """sqrt(sum_ij COV_ij DADP_i DADP_j) (the double loop of the Fortran, with numpy)."""
        v = np.array(DADP[1:])
        return sqrt(float(v @ self.cov @ v))


# ---- ALLM97 (Abramowicz, Levy, hep-ph/9712415) as written out in newSFs.f of 1/19/2026:
#      FUNCTION F2ALLM(X,Q2), used by DISP of the Christy-Kalantarians 2014 proton fit ----
ALLM97_S11, ALLM97_S12, ALLM97_S13 = 0.28067, 0.22291, 2.1979      # Pomeron
ALLM97_A11, ALLM97_A12, ALLM97_A13 = -0.0808, -0.44812, 1.1709
ALLM97_B11, ALLM97_B12, ALLM97_B13 = 0.60243 * 0.60243, 1.3754 * 1.3754, 1.8439
ALLM97_M12 = 49.457
ALLM97_S21, ALLM97_S22, ALLM97_S23 = 0.80107, 0.97307, 3.4942      # Reggeon
ALLM97_A21, ALLM97_A22, ALLM97_A23 = 0.58400, 0.37888, 2.6063
ALLM97_B21, ALLM97_B22, ALLM97_B23 = 0.10711 * 0.10711, 1.9386 * 1.9386, 0.49338
ALLM97_M22 = 0.15052
ALLM97_M02, ALLM97_LAM2 = 0.31985, 0.065270
ALLM97_Q02 = 0.46017 + ALLM97_LAM2
ALLM97_XMP2 = 0.8802      # [XMP2] proton mass squared of the fit [GeV^2]


def allm97_F2(x, q2):
    """F2 of the proton from ALLM97 [Fortran ``F2ALLM(X,Q2)`` of newSFs.f 2021]."""
    w2 = q2 * (1. / x - 1.) + ALLM97_XMP2
    if q2 == 0.:
        xp = 1. / (1. + (w2 - ALLM97_XMP2) / (q2 + ALLM97_M12))
        f2p = ALLM97_S11 * pow(xp, ALLM97_A11)
        xr = 1. / (1. + (w2 - ALLM97_XMP2) / (q2 + ALLM97_M22))
        f2r = ALLM97_S21 * pow(xr, ALLM97_A21)
    else:
        s = log(log((q2 + ALLM97_Q02) / ALLM97_LAM2) / log(ALLM97_Q02 / ALLM97_LAM2))
        z = 1. - x
        xp = 1. / (1. + (w2 - ALLM97_XMP2) / (q2 + ALLM97_M12))
        ap = ALLM97_A11 + (ALLM97_A11 - ALLM97_A12) * (1. / (1. + pow(s, ALLM97_A13)) - 1.)
        bp = ALLM97_B11 + ALLM97_B12 * pow(s, ALLM97_B13)
        sp = ALLM97_S11 + (ALLM97_S11 - ALLM97_S12) * (1. / (1. + pow(s, ALLM97_S13)) - 1.)
        f2p = sp * pow(xp, ap) * pow(z, bp)
        xr = 1. / (1. + (w2 - ALLM97_XMP2) / (q2 + ALLM97_M22))
        ar = ALLM97_A21 + ALLM97_A22 * pow(s, ALLM97_A23)
        br = ALLM97_B21 + ALLM97_B22 * pow(s, ALLM97_B23)
        sr = ALLM97_S21 + ALLM97_S22 * pow(s, ALLM97_S23)
        f2r = sr * pow(xr, ar) * pow(z, br)
    return q2 / (q2 + ALLM97_M02) * (f2p + f2r)
