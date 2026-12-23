# christy_bosted09.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# Translated from: F1F209.f, f1f209_dr.f (Fortran RCSLACPOL, 2012 version);
#                  F1F207.f (F1F2IN07, F1F2QE07; S. Kuhn 2026)
#                  (M. E. Christy, P. E. Bosted)
#                  through the C++ translation (src/models/christy_bosted09.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Christy-Bosted (2009) fits of inclusive inelastic and quasi-elastic F1, F2 for p, n, d and nuclei.

Empirical fits to the inclusive electron cross sections in the resonance region and above
(W < 3 GeV, Q^2 < ~10 GeV^2): for the proton a sum of Breit-Wigner resonances (labelled in
the Fortran P33(1232), S11(1535), D13(1520), F15(1680), "S15(1650)", P11(1440) and a
4th-resonance-region state) plus a smooth non-resonant background, separately for sigma_T
and sigma_L; deuteron and neutron from Fermi-smeared nucleon fits; quasi-elastic and
nuclear (A > 2) contributions by superscaling.  The 2012 code uses them for F1, F2 in the
resonance region.

Port of ``F1F209.f`` (P.E. Bosted, M.E. Christy, V. Mamyan) and of its variant
``f1f209_dr.f``, which RCSLACPOL links side by side:

* proton: M.E. Christy, P.E. Bosted, Phys. Rev. C 81, 055213 (2010), arXiv:0712.3731;
* deuteron/neutron: P.E. Bosted, M.E. Christy, Phys. Rev. C 77, 065206 (2008), arXiv:0711.0159;
* nuclei A > 2: superscaling (Sick, Donnelly, Maieron, nucl-th/0109032), Bosted-Mamyan
  corrections (COMMON /PARCORR/), EMC-effect fit FITEMC.

The variant ``"dr"`` reproduces ``f1f209_dr.f``, which differs from ``F1F209.f`` in:

1. F1F2IN09: R_d corrected by (1 + rdcorr(W^2)) (E06-009); neutron R derived from it;
2. pind/resd: the fine 200-bin Fermi smearing is used up to W^2 = 4 (instead of 1.30);
3. RESMODD: F1 multiplied by (1 + 0.0009 W2^2.5);
4. F1F2QE09: W^2 stretched by 10 % around the q.e. peak (fac = 1.10) for the deuteron PWIA
   kinematics and F2, F1 scaled by sqrt(fac); new GMn correction and new GEp, GMp
   parametrizations (JRA fits "with Hall A data").

Internal names (christy507, resmod507, resmodd, pind, resd, mec2009, fitemc, ...) are those
of the published Fortran on purpose, so that the two can be compared.  Line numbers in the
comments refer to ``F1F209.f``.

Precision: the Fortran's single-precision literals, REAL*4 variables (PM in F1F2IN09, many
intermediates in F1F2QE09, FITEMC) and DATA tables are double precision here.  The side
effect of RESMODD writing the files ``nhd.tbl1``/``nhd.tbl2`` at its first call is not
reproduced.  The quantities of the resonance formulas that do not depend on W and Q^2
(masses, widths, momenta at the resonance mass) are computed once, with the same
expressions as the Fortran evaluates at every call.
"""
from math import exp as _exp, sqrt as _sqrt, pow as _mpow, log as _mlog
from .christy_bosted09_tables import (XVALD0, FYP99, XXP99, FYD200, AVP2_200, PARCORR, FYD20,
                                      AVPZ20, AVP2_20, XVAL0_RESMODD, XVAL_CHRISTY507)
from .r1998 import rdcorr
from ..fmath import sqrt, pow, exp, log, div, fint, sq as _sq, ipow3 as _ipow3, ipow4 as _ipow4, ipow5 as _ipow5

from .model_constants import PROTON_MAGNETIC_MOMENT, NEUTRON_MAGNETIC_MOMENT, DIPOLE_MASS2

STANDARD, DR = "standard", "dr"

# ---- constants of F1F209.f / f1f209_dr.f [Fortran name]; the values are the Fortran's,
# ---- which differ from the other models (defect B54)
PROTON_MASS = 0.9382727             # [mp] christy507, RESMOD507, RESMODD [GeV]
PROTON_MASS2 = PROTON_MASS * PROTON_MASS   # [mp2]
PION_MASS = 0.135                   # [mpi] pion mass (rounded pi0 mass): pi N channel
ETA_MASS = 0.547                    # [meta] eta mass: eta N channel
NUCLEON_MASS_SMEARING = 0.9383      # [am] pind, resd, mec, MEC2009
DEUTERON_MASS = 1.8756              # [amd] pind, resd, F1F2QE09
PROTON_MASS_F1F2 = 0.93828          # [PM, amp] F1F2IN09 (REAL*4 there), F1F2QE09
PI = 3.141593                       # [pi] RESMODD, christy507 (6 digits)
ALPHA = 1. / 137.036                # [alpha] fine-structure constant
HBARC2_MICROBARN = 0.3894e3         # (hbar c)^2 [GeV^2 microbarn]: sigma -> F1
HEIGHT_Q2_SCALE = 0.91              # Q^2 scale of the resonance heights [GeV^2]
LAMBDA_QCD = 0.330                  # scale of the log-log Q^2 variable t [GeV]
W2_MIN = 1.155                      # smallest W^2 of the nucleon fits [GeV^2]
W2_MIN_NUCLEAR = 1.159              # the same in the A > 2 smearing loop [GeV^2]


def _resonance_kinematics(m, m2):
    """Kinematics of the decay channels at mass (or W) m, m2 = its square as the caller has it.

    Returns (k_lab, k_cm, p_pi, p_2pi, p_eta) [kr/k, kcmr/kcm, ppicm, ppi2cm, petacm], as
    written in RESMODD and RESMOD507.
    """
    mp2, mpi, meta = PROTON_MASS2, PION_MASS, ETA_MASS
    k_lab = (m2 - mp2) / 2. / PROTON_MASS
    k_cm = (m2 - mp2) / 2. / m
    epicm = (m2 + mpi * mpi - mp2) / 2. / m
    p_pi = _sqrt(_max0(epicm * epicm - mpi * mpi))
    epi2cm = (m2 + _sq(2. * mpi) - mp2) / 2. / m
    p_2pi = _sqrt(_max0(epi2cm * epi2cm - _sq(2. * mpi)))
    eetacm = (m2 + meta * meta - mp2) / 2. / m
    p_eta = _sqrt(_max0(eetacm * eetacm - meta * meta))
    return k_lab, k_cm, p_pi, p_2pi, p_eta


def _f1_from_sigma_t(sigma_t, w2):
    """F1 from the transverse cross section [microbarn]: sigma (W^2-M^2)/(8 pi^2 alpha hbarc^2)."""
    return sigma_t * (w2 - PROTON_MASS2) / 8. / PI / PI / ALPHA / HBARC2_MICROBARN


def _energy_transfer(w2, q2, M):
    """nu = (W^2 - M^2 + Q^2)/(2M) for nucleon mass M [GeV]."""
    return (w2 - M * M + q2) / 2. / M


def _fermi_parameters(A):
    """Fermi momentum kf and separation energy Es [GeV] of nucleus A (the IF chain of
    F1F2IN09 and F1F2QE09; A = 2 is used only by F1F2QE09).  (0, 0) for A = 1."""
    kf = Es = 0.
    if A == 2:
        kf, Es = 0.085, 0.0022
    if A == 3:
        kf, Es = 0.115, 0.001
    if A > 3:
        kf, Es = 0.19, 0.017
    if A > 7:
        kf, Es = 0.228, 0.0165
    if A > 16:
        kf, Es = 0.230, 0.025
    if A > 25:
        kf, Es = 0.236, 0.018
    if A > 38:
        kf, Es = 0.241, 0.028
    if A > 55:
        kf, Es = 0.241, 0.023
    if A > 60:
        kf, Es = 0.245, 0.028
    if A > 55:
        Es = 0.018
    return kf, Es


def _fermi_parameters_in2007(A):
    """kf, Es of F1F2IN07 (F1F207.f, A >= 3; (0, 0) otherwise)."""
    kf = Es = 0.
    if A == 3:
        kf, Es = 0.100, 0.010
    if A == 4:
        kf, Es = 0.170, 0.015
    if A > 4:
        kf, Es = 0.165, 0.015
    if A > 7:
        kf, Es = 0.228, 0.020
    if A > 16:
        kf, Es = 0.230, 0.025
    if A > 25:
        kf, Es = 0.236, 0.018
    if A > 38:
        kf, Es = 0.241, 0.028
    if A > 55:
        kf, Es = 0.241, 0.023
    if A > 60:
        kf, Es = 0.245, 0.028
    if A > 60:
        Es = 0.018
    return kf, Es


def _fermi_parameters_qe2007(A):
    """kf, Es of F1F2QE07 (F1F207.f): as F1F2IN07, plus A = 2 and a different kf for A = 3."""
    kf, Es = _fermi_parameters_in2007(A)
    if A == 2:
        kf, Es = 0.085, 0.0022
    if A == 3:
        kf, Es = 0.120, 0.010
    return kf, Es


# Fermi smearing of F1F2IN07 over +-3 sigma (XX, fy; the fy sum to 1.000)
_XX07 = (-3.000, -2.571, -2.143, -1.714, -1.286, -0.857, -0.429, 0.000,
         0.429, 0.857, 1.286, 1.714, 2.143, 2.571, 3.000)
_FY07 = (0.0019, 0.0063, 0.0172, 0.0394, 0.0749, 0.1186, 0.1562, 0.1712,
         0.1562, 0.1186, 0.0749, 0.0394, 0.0172, 0.0063, 0.0019)


def partial_width(gamma0, p, p_r, x0, power, damp):
    """Energy-dependent partial width [pwid] (C++ cb09::partial_width; same operation order)."""
    return gamma0 * pow(p / p_r, power) * pow((_sq(p_r) + _sq(x0)) / (_sq(p) + _sq(x0)), damp)


def photon_width_factor(k, k_r, x0):
    """Photon-width factor [pgam / intwidth]: (k/k_r)^2 (k_r^2+x0^2)/(k^2+x0^2)."""
    return _sq(k / k_r) * (_sq(k_r) + _sq(x0)) / (_sq(k) + _sq(x0))


def breit_wigner(w2, m, width, pgam):
    """Breit-Wigner [width*pgam/((W^2-m^2)^2+(m width)^2)]."""
    return width * pgam / (_sq(w2 - _sq(m)) + _sq(m * width))


def _xvald0(i):
    return XVALD0[i - 1]


def _P(i):          # COMMON /PARCORR/ P(0:23)
    return PARCORR[i]


def _max0(x):
    return x if x > 0.0 else 0.0


def _powi(x, m):
    """x**m for a run-time integer m (libgcc __powidf2 multiplication order)."""
    n = -m if m < 0 else m
    y = x if n % 2 else 1.0
    n >>= 1
    while n:
        x = x * x
        if n % 2:
            y = y * x
        n >>= 1
    return 1.0 / y if m < 0 else y


class ChristyBosted09:
    """The Christy-Bosted 2009 fits, in the variant ``"standard"`` (F1F209.f) or ``"dr"`` (f1f209_dr.f)."""

    def __init__(self, variant=STANDARD):
        if variant not in (STANDARD, DR):
            raise ValueError(f"unknown Christy-Bosted variant {variant!r}")
        self.variant = variant
        self.pzmin = 0.0     # local of F1F2QE09 kept between calls (-fno-automatic semantics)
        self.pzmin07 = 0.0   # the same for F1F2QE07
        # parameter sets of christy507: sigma_T (xval1) and sigma_L (xvalL), 1-based
        xval1 = [0.0] + list(XVAL_CHRISTY507[0:50])
        xvalL = [0.0] + list(XVAL_CHRISTY507[50:100])
        for i in range(1, 13):
            xvalL[i] = xval1[i]
        xvalL[43] = xval1[47]
        xvalL[44] = xval1[48]
        xvalL[50] = xval1[50]
        self._xval1, self._xvalL = xval1, xvalL
        self._prep = {}
        self._christy507_memo = {}   # last evaluations of christy507 (see there)
        self._init_resmodd_table()

    # ------------------------------------------------------------------------------------
    # RESMODD first-call block (lines 970-1129): sigr(iw,i) for W = 0.001*(iw+0.5)
    # ------------------------------------------------------------------------------------
    def _init_resmodd_table(self):
        br1 = (0, 1.0, 0.5, 0.65, 0.65, 0.4, 0.65, 0.6)
        ang = (0, 1., 0., 2., 3., 0., 1., 3.)
        br = [[0.0, br1[i], 1. - br1[i]] for i in range(8)]
        x0 = [0.215] * 8
        x0[1] = 0.1446
        mass = [0.0] + list(XVAL0_RESMODD[0:6]) + [1.9341]
        intwidth = [0.0] + list(XVAL0_RESMODD[6:12]) + [0.380]
        res = []
        for i in range(1, 8):
            m = mass[i]
            kr, kcmr, ppicmr, ppi2cmr, petacmr = _resonance_kinematics(m, m * m)
            res.append((i, m, intwidth[i], kr, kcmr, ppicmr, ppi2cmr, petacmr, x0[i], ang[i], br[i][1], br[i][2]))
        table = [None] * 5001
        for iw in range(1073, 5001):
            w = 0.001 * (iw + 0.5)
            w2 = w * w
            k, kcm, ppicm, ppi2cm, petacm = _resonance_kinematics(w, w2)
            row = [0.0] * 8
            for (i, m, iw_i, kr, kcmr, ppicmr, ppi2cmr, petacmr, x0i, angi, b1, b2) in res:
                x02 = x0i * x0i
                pwid1 = iw_i * pow(ppicm / ppicmr, 2. * angi + 1.) * \
                    pow((ppicmr * ppicmr + x02) / (ppicm * ppicm + x02), angi)
                if i != 2:
                    pwid2 = iw_i * pow(ppi2cm / ppi2cmr, 2. * angi + 4.) * \
                        pow((ppi2cmr * ppi2cmr + x02) / (ppi2cm * ppi2cm + x02), angi + 2.) * w / m
                else:
                    pwid2 = intwidth[2] * pow(petacm / petacmr, 2. * angi + 1.) * \
                        pow((petacmr * petacmr + x02) / (petacm * petacm + x02), angi)
                pgam = _sq(kcm / kcmr) * (kcmr * kcmr + x02) / (kcm * kcm + x02)
                pgam = iw_i * pgam
                width = b1 * pwid1 + b2 * pwid2
                row[i] = width * pgam / (_sq(w2 - m * m) + _sq(m * width)) * kr / k * kcmr / kcm / iw_i
            table[iw] = row
        self._sigr = table
        # parameters of the per-call part
        self._rescoef_d = [[0.0] * 5] + [[0.0] + [_xvald0(12 + 4 * (i - 1) + j) for j in range(1, 5)]
                                         for i in range(1, 7)]
        self._nr_coef_d = [[0.0] * 5] + [[0.0] + [_xvald0(36 + 4 * (i - 1) + j) for j in range(1, 5)]
                                         for i in range(1, 3)]

    def resmodd(self, w2, q2):
        """RESMODD (lines 932-1226): F1 of the average free nucleon (deuteron fit XVALD0)."""
        mp, mpi = PROTON_MASS, PION_MASS
        if w2 < 1.07327 * 1.07327 or w2 > 25 or q2 < 0.0 or q2 > 11.0:
            print(f" error, q2 or w2 out of range{w2:8.3f}{q2:8.3f}")
            return 0.0
        rescoef, nr_coef = self._rescoef_d, self._nr_coef_d
        base = 1. + q2 / HEIGHT_Q2_SCALE
        height = [0.0] * 8
        for i in range(1, 7):
            rc = rescoef[i]
            height[i] = rc[1] * (1. + rc[2] * q2 / (1. + rc[3] * q2)) / pow(base, rc[4])
        dip = 1. / _sq(1. + q2 / HEIGHT_Q2_SCALE)
        height[7] = _xvald0(49) * dip
        iw = int(1000. * _sqrt(w2))
        sigr = self._sigr[iw]
        sig_res = 0.
        for i in range(1, 8):
            sig_res = sig_res + height[i] * height[i] * sigr[i]
        sig_res = sig_res * _sqrt(w2)
        sig_nr = 0.
        xpr = 1. + (w2 - _sq(mp + mpi)) / (q2 + 0.05)
        xpr = 1. / xpr
        w = _sqrt(w2)
        wdif = w - (mp + mpi)
        for i in (1, 2):
            nc = nr_coef[i]
            sig_nr = sig_nr + (nc[1] * pow(wdif, (2 * i + 1) / 2.)) / \
                pow(q2 + nc[2], nc[3] + nc[4] * q2 + _xvald0(44 + i) * (q2 * q2))
        sig_nr = sig_nr * xpr
        sig = sig_res + sig_nr
        F1 = _f1_from_sigma_t(sig, w2)
        if self.variant == DR:
            F1 = F1 * (1. + 0.0009 * w2 * w2 * _sqrt(w2))
        return F1

    def christy507(self, w2, q2):
        """christy507 (lines 1230-1290): free-proton (F1, R, sigma_T, sigma_L).

        The result depends only on (w2, q2).  The proton and the neutron fits evaluate it at
        the same point one after the other, so the last few results are kept and returned
        again for the same arguments: this saves time and changes no number.
        """
        memo = self._christy507_memo
        key = (w2, q2)
        r = memo.get(key)
        if r is None:
            r = self._christy507(w2, q2)
            if w2 > 0.0 and q2 > 0.0:   # positive arguments only: +0 and -0 would share a key
                if len(memo) >= 128:
                    memo.clear()
                memo[key] = r
        return r

    def _christy507(self, w2, q2):
        """The calculation of christy507 (without the memory of the last results)."""
        sigt = self.resmod507(1, w2, q2, self._xval1)
        sigl = self.resmod507(2, w2, q2, self._xvalL)
        F1 = _f1_from_sigma_t(sigt, w2)
        R = sigl / sigt
        return F1, R, sigt, sigl

    def _prepare507(self, sf, xval):
        """Parts of RESMOD507 that depend only on the parameters (lines 1292-1420)."""
        key = (sf, id(xval))
        p = self._prep.get(key)
        if p is not None and p[0] is xval:
            return p[1]
        br1 = (0, 1.0, 0.45, 0.65, 0.65, 0.4, 0.65, 0.50)
        br3 = (0, 0.0, 0.45, 0.0, 0.0, 0.1, 0.0, 0.0)
        ang = (0, 1., 0., 2., 3., 0., 1., 3.)
        x0 = [0.215] * 8
        x0[1] = xval[50]
        mass = [0.0] + [xval[i] for i in range(1, 7)]
        intwidth = [0.0] + [xval[i] for i in range(7, 13)]
        if sf == 2:
            mass.append(xval[43])
            intwidth.append(xval[44])
        else:
            mass.append(xval[47])
            intwidth.append(xval[48])
        res = []
        for i in range(1, 8):
            m = mass[i]
            kr, kcmr, ppicmr, ppi2cmr, petacmr = _resonance_kinematics(m, m * m)
            # the parts of the width and photon factors that depend only on the parameters
            # (same expressions as in _resmod507, evaluated once)
            x02 = x0[i] * x0[i]
            angi = ang[i]
            res.append((m, intwidth[i], kr, kcmr, ppicmr, ppi2cmr, petacmr, x02, angi,
                        2. * angi + 1., 2. * angi + 4., angi + 2,
                        ppicmr * ppicmr + x02, ppi2cmr * ppi2cmr + x02, petacmr * petacmr + x02,
                        kcmr * kcmr + x02, i == 2 or i == 5,
                        br1[i], 1. - br1[i] - br3[i], br3[i]))
        num = 12
        rescoef = [[0.0] * 5]
        for i in range(1, 7):
            rescoef.append([0.0] + [xval[num + j] for j in range(1, 5)])
            num += 4
        nr_coef = [[0.0] * 5]
        for i in range(1, 4):
            nr_coef.append([0.0] + [xval[num + j] for j in range(1, 5)])
            num += 4
        m0 = xval[49] if sf == 2 else 0.125
        prep = (res, rescoef, nr_coef, m0)
        self._prep[key] = (xval, prep)
        return prep

    def resmod507(self, sf, w2, q2, xval):
        """RESMOD507 (lines 1292-1577): sigma_T (sf = 1) or sigma_L (sf = 2) of the proton.

        ``xval`` is 1-based (``xval[1..50]``).

        Speed: the calculation is done with math.pow, math.exp and math.log, which raise an
        exception where gfortran returns an IEEE special value; in that case it is repeated
        with the fmath versions.  Both evaluations perform the same operations in the same
        order, so the result is in every case that of the fmath version.
        """
        try:
            return self._resmod507(sf, w2, q2, xval, _mpow, _exp, _mlog)
        except (ValueError, OverflowError):
            return self._resmod507(sf, w2, q2, xval, pow, exp, log)

    def _resmod507(self, sf, w2, q2, xval, pow, exp, log):
        """The calculation of resmod507 with the given pow, exp and log functions."""
        res, rescoef, nr_coef, m0 = self._prepare507(sf, xval)
        mp, mpi, mp2 = PROTON_MASS, PION_MASS, PROTON_MASS2
        w = _sqrt(w2)
        wdif1 = w - (mp + mpi)
        q20 = 0.05 if sf == 1 else 0.125
        xb = q2 / (q2 + w2 - mp2)
        xpr1 = 1. + (w2 - _sq(mp + mpi)) / (q2 + q20)
        xpr1 = 1. / xpr1
        t = log(log((q2 + m0) / (LAMBDA_QCD * LAMBDA_QCD)) / log(m0 / (LAMBDA_QCD * LAMBDA_QCD)))
        k, kcm, ppicm, ppi2cm, petacm = _resonance_kinematics(w, w2)
        # heights (squared)
        height = [0.0] * 8
        for i in range(1, 7):
            rc = rescoef[i]
            if sf == 1:
                h = rc[1] * (1. + rc[2] * q2 / (1. + rc[3] * q2)) / pow(1. + q2 / HEIGHT_Q2_SCALE, rc[4])
            else:
                h = rc[1] * q2 / (1. + rc[2] * q2) * exp(-1. * rc[3] * q2)
            height[i] = h * h
        if sf == 2:
            h = xval[45] * q2 / (1. + xval[46] * q2) * exp(-1. * xval[47] * q2)
        else:
            h = xval[49] / (1. + q2 / HEIGHT_Q2_SCALE)
        height[7] = h * h
        sig_res = 0.0
        for i, (m, iw_i, kr, kcmr, ppicmr, ppi2cmr, petacmr, x02, angi, e1, e2, angi2,
                num1, num2, num3, numg, has_eta, b1, b2, b3) in enumerate(res, 1):
            # e1 = 2*ang+1, e2 = 2*ang+4, angi2 = ang+2, num* = p_r^2 + x0^2 (see _prepare507)
            pwid1 = iw_i * pow(ppicm / ppicmr, e1) * pow(num1 / (ppicm * ppicm + x02), angi)
            pwid2 = iw_i * pow(ppi2cm / ppi2cmr, e2) * pow(num2 / (ppi2cm * ppi2cm + x02), angi2)
            pwid2 = w / m * pwid2
            pwid3 = 0.
            if has_eta:   # resonances 2 and 5
                pwid3 = iw_i * pow(petacm / petacmr, e1) * pow(num3 / (petacm * petacm + x02), angi)
            r = kcm / kcmr   # Fortran (kcm/kcmr)**2 = r*r (not pow: see fmath.sq)
            pgam = r * r * numg / (kcm * kcm + x02)
            pgam = iw_i * pgam
            width = b1 * pwid1 + b2 * pwid2 + b3 * pwid3
            d = w2 - m * m
            mw = m * width
            s = width * pgam / (d * d + mw * mw)
            s = height[i] * kr / k * kcmr / kcm * s / iw_i
            sig_res = sig_res + s
        sig_res = sig_res * w
        sig_nr = 0.
        if sf == 1:
            for i in (1, 2):
                nc = nr_coef[i]
                h_nr = nc[1] / pow(q2 + nc[2], nc[3] + nc[4] * q2 + xval[44 + i] * (q2 * q2))
                sig_nr = sig_nr + h_nr * pow(wdif1, (2 * i + 1) / 2.)
            sig_nr = sig_nr * xpr1
        elif sf == 2:
            nc = nr_coef[1]
            sig_nr = sig_nr + nc[1] * pow(1. - xpr1, nc[3] + nc[2] * t) / (1. - xb) / \
                (q2 + q20) * pow(q2 / (q2 + q20), nc[4]) * pow(xpr1, xval[41] + xval[42] * t)
        return sig_res + sig_nr

    def _deuteron_smearing_points(self, w2, q2):
        """Fermi smearing of a nucleon in the deuteron (pind, resd): yields (W'^2, f(y), norm)
        for each smearing point above W'^2 = 1.155; the caller adds value(W'^2) * f / norm.
        20 coarse points above W^2 = 1.30 (4.0 in the dr variant), 200 fine points below."""
        am, amd = NUCLEON_MASS_SMEARING, DEUTERON_MASS
        nu = _energy_transfer(w2, q2, am)
        qv = _sqrt(nu * nu + q2)
        thr = 4.0 if self.variant == DR else 1.30
        if w2 > thr:
            for ism in range(20):
                w2p = _sq(amd + nu - _sqrt(am * am + AVP2_20[ism])) - qv * qv + \
                    2. * qv * AVPZ20[ism] - AVP2_20[ism]
                if w2p > W2_MIN:
                    yield w2p, FYD20[ism], 10.
        else:
            for ism in range(1, 201):
                pz = -1. + 0.01 * (ism - 0.5)
                w2p = _sq(amd + nu - _sqrt(am * am + AVP2_200[ism - 1])) - qv * qv + \
                    2. * qv * pz - AVP2_200[ism - 1]
                if w2p > W2_MIN:
                    yield w2p, FYD200[ism - 1], 100.

    def pind(self, w2, q2):
        """pind (lines 667-771): Fermi-smeared proton in the deuteron, (F1, R, sigma_T, sigma_L)."""
        F1 = R = sigt = sigl = 0.
        for w2p, fy, norm in self._deuteron_smearing_points(w2, q2):
            F1p, Rp, sigtp, siglp = self.christy507(w2p, q2)
            sigt = sigt + sigtp * fy / norm
            sigl = sigl + siglp * fy / norm
            F1 = F1 + F1p * fy / norm
        if sigt != 0.:
            R = sigl / sigt
        return F1, R, sigt, sigl

    def mec_f1(self, q2, w2):
        """mec (lines 1665-1681): deuteron MEC term (only f1 is used)."""
        w = _sqrt(w2)
        nu = _energy_transfer(w2, q2, NUCLEON_MASS_SMEARING)
        return _xvald0(1) * exp(-_sq(w - _xvald0(2)) / _xvald0(3)) / \
            pow(1. + max(0.3, q2) / _xvald0(4), _xvald0(5)) * pow(nu, _xvald0(6))

    def resd(self, q2, w2):
        """resd (lines 774-880): deuteron F1 per nucleon (smeared resmodd + MEC)."""
        F1 = 0.
        for w2p, fy, norm in self._deuteron_smearing_points(w2, q2):
            F1 = F1 + self.resmodd(w2p, q2) * fy / norm
        return F1 + self.mec_f1(q2, w2)          # usemec = .true.

    def mec2009(self, z, a, q2, w2):
        """MEC2009 (lines 303-351): dip-region term for A > 2."""
        am = NUCLEON_MASS_SMEARING
        if w2 <= 0.0:
            return 0.0
        w = _sqrt(w2)
        nu = _energy_transfer(w2, q2, am)
        x = q2 / (2.0 * am * nu)
        if a < 2.5:
            return 0.0
        p18 = _P(18)
        if 2.5 < a < 3.5:
            p18 = 70
        if 3.5 < a < 4.5:
            p18 = 170.
        if a > 4.5:
            p18 = 215.
        if a > 20.:
            p18 = 235.
        if a > 50.:
            p18 = 230.
        f1 = _P(0) * exp(-_sq(w - _P(1)) / _P(2)) / pow(1.0 + max(0.3, q2) / _P(3), _P(4)) * \
            pow(nu, _P(5)) * (1.0 + p18 * pow(a, 1.0 + _P(19) * x))
        if f1 <= 1.0E-9:
            f1 = 0.0
        return f1

    @staticmethod
    def fitemc(X, A):
        """FITEMC (lines 1582-1663): EMC ratio fit, 1 for A < 2.5.  Returns (value, in_fit_range)."""
        ALPHA_COEF = (-6.98871401e-02, 2.18888887e+00, -2.46673765e+01, 1.45290967e+02, -4.97236711e+02,
                      1.01312929e+03, -1.20839250e+03, 7.75766802e+02, -2.05872410e+02)
        C_COEF = (1.69029097e-02, 1.80889367e-02, 5.04268396e-03)
        if A < 2.5:
            return 1., False
        if X > 0.70 or X < 0.0085:
            X_U = .0085 if X < 0.0085 else 0.70
            in_fit_range = False
        else:
            X_U = X
            in_fit_range = True
        LN_C = C_COEF[0]
        lx = log(X_U)
        for I in (1, 2):
            LN_C = LN_C + C_COEF[I] * _powi(lx, I)
        C = exp(LN_C)
        ALPHA = ALPHA_COEF[0]
        for I in range(1, 9):
            ALPHA = ALPHA + ALPHA_COEF[I] * _powi(X_U, I)
        return C * pow(A, ALPHA), in_fit_range

    def inelastic_F1F2(self, Z, A, qsq, wsq, rc=0.0):
        """F1F2IN09 (lines 92-300): inelastic F1, F2 per nucleus at (Q^2, W^2) [GeV^2].

        ``rc`` (= R) is in/out as in the Fortran: when no branch sets it (A < 2 and
        W^2 <= 1.155) the input value is returned unchanged.  Returns (F1, F2, rc).
        """
        PM = PROTON_MASS_F1F2
        IA = int(A)
        nu = _energy_transfer(wsq, qsq, PM)
        qv = _sqrt(nu * nu + qsq)
        W = sqrt(wsq)                       # NaN for wsq < 0, as in the Fortran
        x = div(qsq, 2.0 * PM * nu) if wsq > 0.0 else 0.0
        W1 = W2 = 0.
        fr = rdcorr(wsq, qsq) if self.variant == DR else 0.0
        if IA < 2 and wsq > W2_MIN:
            F1p, rc, sigt, sigl = self.christy507(wsq, qsq)
            if Z < 0.5:
                F1d = self.resmodd(wsq, qsq)
                if self.variant == DR:
                    F1n = F1d * 2.0 - F1p
                    rc = rc * (1. + fr) * (1. + F1n / F1p) - rc
                    rc = rc * F1p / F1n
                    F1p = F1n
                else:
                    F1p = F1d * 2.0 - F1p
            W1 = F1p / PM
            W2 = W1 * (1. + rc) / (1. + nu * nu / qsq)
        if IA == 2:
            F1c, rc, sigt, sigl = self.pind(wsq, qsq)
            if self.variant == DR:
                rc = rc * (1. + fr)
            F1d = self.resd(qsq, wsq)
            W1 = F1d / PM * 2.0
            W2 = W1 * (1. + rc) / (1. + nu * nu / qsq)
        if IA > 2:
            P = _P
            sigt = sigl = F1d = F1p = 0.
            kf, es = _fermi_parameters(IA)
            pf = 0.5 * kf
            DW2DPF = 2. * qv
            dw2des = 2. * (nu + PM)
            for ism in range(99):
                fyuse = FYP99[ism] / 100.
                wsqp = wsq + XXP99[ism] * pf * DW2DPF - es * dw2des
                if wsqp > W2_MIN_NUCLEAR:
                    F1pp, rc, sigtp, siglp = self.christy507(wsqp, qsq)
                    F1dp = self.resmodd(wsqp, qsq)
                    F1d = F1d + F1dp * fyuse
                    F1p = F1p + F1pp * fyuse
                    sigt = sigt + sigtp * fyuse
                    sigl = sigl + siglp * fyuse
            rc = sigl / sigt if sigt > 0. else 0.
            W1 = (2. * Z * F1d + (A - 2. * Z) * (2. * F1d - F1p)) / PM
            W1 = W1 * (1.0 + P(13) * x + P(14) * _sq(x) + P(15) * _ipow3(x) + P(16) * _ipow4(x) + P(17) * _ipow5(x))
            if W > 0.0:
                W1 = W1 * _sq(1.0 + (P(20) * W + P(21) * W * W) / (1.0 + P(22) * qsq))
            W1 = W1 + self.mec2009(Z, A, qsq, wsq)
            if wsq > 0.0:
                rc = rc * (1.0 + P(6) + P(23) * A)
            W2 = W1 * (1. + rc) / (1. + nu * nu / qsq)
        emcfac, _ = self.fitemc(div(qsq / 2. / PM, nu), float(A))
        return PM * W1 * emcfac, nu * W2 * emcfac, rc

    def inelastic_F1F2_2007(self, Z, A, qsq, wsq, rc=0.0):
        """F1F2IN07 (F1F207.f, model code 10): 2007 version of inelastic_F1F2.

        Identical to F1F2IN09 for A <= 2 (no W^2 threshold for A = 1, no DR variant); for
        A > 2 a 15-point Fermi smearing with the 2007 Fermi parameters, without MEC and the
        P(13..23) corrections.  Standard variant only.  Returns (F1, F2, rc).
        """
        if self.variant != STANDARD:
            raise ValueError("F1F2IN07 exists only for the standard variant")
        PM = PROTON_MASS_F1F2
        IA = int(A)
        nu = _energy_transfer(wsq, qsq, PM)
        qv = _sqrt(nu * nu + qsq)
        W1 = W2 = 0.
        if IA < 2:
            F1p, rc, sigt, sigl = self.christy507(wsq, qsq)
            if Z < 0.5:
                F1d = self.resmodd(wsq, qsq)
                F1p = F1d * 2.0 - F1p
            W1 = F1p / PM
            W2 = W1 * (1. + rc) / (1. + nu * nu / qsq)
        if IA == 2:
            F1c, rc, sigt, sigl = self.pind(wsq, qsq)
            F1d = self.resd(qsq, wsq)
            W1 = F1d / PM * 2.0
            W2 = W1 * (1. + rc) / (1. + nu * nu / qsq)
        if IA > 2:
            sigt = sigl = F1d = F1p = 0.
            kf, es = _fermi_parameters_in2007(IA)
            pf = 0.5 * kf
            DW2DPF = 2. * qv
            dw2des = 2. * (nu + PM)
            for ism in range(15):
                wsqp = wsq + _XX07[ism] * pf * DW2DPF - es * dw2des
                if wsqp > W2_MIN_NUCLEAR:
                    F1pp, rc, sigtp, siglp = self.christy507(wsqp, qsq)
                    F1dp = self.resmodd(wsqp, qsq)
                    F1d = F1d + F1dp * _FY07[ism]
                    F1p = F1p + F1pp * _FY07[ism]
                    sigt = sigt + sigtp * _FY07[ism]
                    sigl = sigl + siglp * _FY07[ism]
            rc = sigl / sigt if sigt > 0. else 0.
            W1 = (2. * Z * F1d + (A - 2. * Z) * (2. * F1d - F1p)) / PM
            W2 = W1 * (1. + rc) / (1. + nu * nu / qsq)
        emcfac, _ = self.fitemc(div(qsq / 2. / PM, nu), float(A))   # fitemc07 = FITEMC
        return PM * W1 * emcfac, nu * W2 * emcfac, rc

    def quasielastic_F1F2_2007(self, Z, A, qsq, wsq):
        """F1F2QE07 (F1F207.f): as F1F2QE09 but with the 2007 Fermi parameters, without the
        final A > 2 correction, F1 >= 0 clamp and R; own SAVEd pzmin.  Standard variant only."""
        if self.variant != STANDARD:
            raise ValueError("F1F2QE07 exists only for the standard variant")
        return self._quasielastic(Z, A, qsq, wsq, True)

    def quasielastic_F1F2(self, Z, A, qsq, wsq):
        """F1F2QE09 (lines 353-646): quasi-elastic F1, F2 per nucleus (zero for A = 1)."""
        return self._quasielastic(Z, A, qsq, wsq, False)

    def _quasielastic(self, Z, A, qsq, wsq, fit2007):
        """Body of F1F2QE09 / F1F2QE07 (fit2007 = True)."""
        amp, amd = PROTON_MASS_F1F2, DEUTERON_MASS
        RMUP, RMUN = PROTON_MAGNETIC_MOMENT, NEUTRON_MAGNETIC_MOMENT
        dr = self.variant == DR
        fac = 1.10
        IA = int(A)
        avgN = A - Z
        if IA == 1:
            return 0., 0.
        wsql = (wsq - amp * amp) * fac + amp * amp
        nu = _energy_transfer(wsq, qsq, amp)
        nuloc = (wsql - amp * amp + qsq) / 2. / amp if dr else nu
        if nu <= 0.0 or qsq < 0.:
            return 0., 0.
        TAU = qsq / 4.0 / (amp * amp)
        qv = _sqrt(nu * nu + qsq)
        qvl = _sqrt(nuloc * nuloc + qsq) if dr else qv
        Q = _sqrt(qsq)
        Q3 = qsq * Q
        Q4 = qsq * qsq
        GEP = 1. / (1. + 0.14 * Q + 3.01 * qsq + 0.02 * Q3 + 1.20 * Q4 + 0.32 * _ipow5(Q))
        GMP = RMUP * GEP
        GMN = RMUN / (1. - 1.74 * Q + 9.29 * qsq - 7.63 * Q3 + 4.63 * Q4)
        GEN = 1.25 * RMUN * TAU / (1. + 18.3 * TAU) / _sq(1. + qsq / DIPOLE_MASS2)
        if dr:
            GMN = (1. + 0.3321 * qsq * qsq / (qsq * qsq + 0.9937)) * (1. - 0.1038 * qsq) * GMN
            GMP = RMUP / (1. - 0.29940 * Q + 5.65622 * qsq - 5.57350 * Q3 + 6.31574 * Q4
                          - 1.77642 * Q4 * Q + 0.30100 * Q4 * qsq)
            GEP = 1. / (1. - 0.31453 * Q + 7.15389 * qsq - 14.42166 * Q3 + 23.33935 * Q4
                        - 14.67906 * Q4 * Q + 4.03066 * Q4 * qsq)
        kf, Es = _fermi_parameters_qe2007(IA) if fit2007 else _fermi_parameters(IA)
        if qv > 2. * kf or IA == 1:
            PAULI_SUP2 = 1.0
        else:
            PAULI_SUP2 = 0.75 * (qv / kf) * (1.0 - _sq(qv / kf) / 12.)
        PAULI_SUP1 = PAULI_SUP2
        kappa = qv / 2. / amp
        lam = nu / 2. / amp
        lamp = lam - Es / 2. / amp
        taup = kappa * kappa - lamp * lamp
        squigglef = _sqrt(1. + _sq(kf / amp)) - 1.
        if 1. + lamp <= 0.:
            return 0., 0.
        if taup * (1. + taup) <= 0.:
            return 0., 0.
        psi = (lam - TAU) / sqrt(squigglef) / sqrt((1. + lam) * TAU + kappa * sqrt(TAU * (1. + TAU)))
        psip = (lamp - taup) / sqrt(squigglef) / sqrt((1. + lamp) * taup + kappa * sqrt(taup * (1. + taup)))
        nuL = _sq(TAU / (kappa * kappa))
        nuT = TAU / 2. / (kappa * kappa)
        GM2bar = PAULI_SUP1 * (Z * GMP * GMP + avgN * GMN * GMN)
        GE2bar = PAULI_SUP2 * (Z * GEP * GEP + avgN * GEN * GEN)
        W2bar = (GE2bar + TAU * GM2bar) / (1. + TAU)
        Delta = squigglef * (1. - psi * psi) * (sqrt(TAU * (1. + TAU)) / kappa
                                                + squigglef / 3. * (1. - psi * psi) * TAU / (kappa * kappa))
        GL = kappa * kappa / TAU * (GE2bar + Delta * W2bar) / 2. / kappa / (1. + squigglef * (1. + psi * psi) / 2.)
        GT = (2. * TAU * GM2bar + Delta * W2bar) / 2. / kappa / (1. + squigglef * (1. + psi * psi) / 2.)
        GT = max(0., GT)
        FY = 1.5576 / (1. + 1.7720 * 1.7720 * _sq(psip + 0.3014)) / (1. + exp(-2.4291 * psip)) / kf
        if IA == 2:
            pzmin = self.pzmin07 if fit2007 else self.pzmin   # one SAVEd pzmin per routine
            pz = (qsq - 2. * amp * nuloc) / 2. / qvl
            izz = fint((pz + 1.0) / 0.01) + 1
            izz = min(200, max(1, izz))
            izznom = izz
            dpz = AVP2_200[izznom - 1] / 2. / qvl
            izdif = fint(dpz * 150.)
            dwmin = 1.E6
            izzmin = 0
            w2p = 0.
            iend = min(200, max(1, izznom + izdif))
            for izp in range(izznom, iend + 1):
                pz = -1. + 0.01 * (izp - 0.5)
                w2p = _sq(amd + nuloc - amp) - qvl * qvl + 2. * qvl * pz - AVP2_200[izp - 1]
                if abs(w2p - amp * amp) > dwmin:
                    break                                            # goto 11
                if abs(w2p - amp * amp) < dwmin:
                    dwmin = abs(w2p - amp * amp)
                    izzmin = izp
            izz = min(199, max(2, izzmin))
            pznom = -1. + 0.01 * (izz - 0.5)
            dwmin = 1.E6
            for izp in range(1, 20):
                pz = pznom - 0.01 + 0.001 * izp
                w2p = _sq(amd + nuloc - amp) - qvl * qvl + 2. * qvl * pz - AVP2_200[izz - 1]
                if abs(w2p - amp * amp) < dwmin:
                    dwmin = abs(w2p - amp * amp)
                    pzmin = pz
            if dwmin >= 1.e6 or abs(pznom - pzmin) > 0.01:
                print(f" error in dwmin,pzmin{izznom:4d}{izzmin:4d}{izz:4d}{qsq:7.3f}{wsq:7.3f}"
                      f"{w2p:7.3f}{dwmin / 1.e6:7.3f}{pzmin:7.3f}{pznom:7.3f}")
            if pzmin < pznom:
                FY = FYD200[izz - 1] - (FYD200[izz - 2] - FYD200[izz - 1]) * (pzmin - pznom) / 0.01
            else:
                FY = FYD200[izz - 1] + (FYD200[izz] - FYD200[izz - 1]) * (pzmin - pznom) / 0.01
            if fit2007:
                self.pzmin07 = pzmin
            else:
                self.pzmin = pzmin
        F2 = nuloc * FY * (nuL * GL + nuT * GT)
        F1 = amp * FY * GT / 2.
        if fit2007:
            return F1, F2           # F1F2QE07 ends here
        if dr:
            F2 = F2 * _sqrt(fac)
            F1 = F1 * _sqrt(fac)
        if F1 < 0.0:
            F1 = 0.
        if nuloc > 0. and F1 > 0.:
            R = (F2 / nuloc) / (F1 / amp) * (1. + nuloc * nuloc / qsq) - 1.0
        else:
            R = 0.4 / qsq
        if A > 2:
            P = _P
            y = (wsq - amp * amp) / qv
            if wsq > 0.0:
                F1 = F1 * (1.0 + P(7) + P(8) * y + P(9) * _sq(y) + P(10) * _ipow3(y) + P(11) * _ipow4(y))
                R = R * (1.0 + P(12))
                F2 = nu * F1 / amp * (1. + R) / (1. + nu * nu / qsq)
                if F1 < 0.0:
                    F1 = 0.0
        return F1, F2
