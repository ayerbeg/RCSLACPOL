# christy21.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# Translated from: f1f221redux.f (RESCSP21, RESCSN21, RESMODP21, RESMODN21, SF21;
#                  M. E. Christy et al., F1F221 v0.997, reduced by S. E. Kuhn)
#                  through the C++ translation (src/models/christy21.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Christy et al. 2021 resonance + continuum fits of the proton and neutron (SFchoice 23-25).

``sf21(w2, q2)`` returns F1, FL, F2 of the proton and of the neutron (Christy21SF).
"""
from collections import namedtuple

from ..fmath import sqrt, pow, exp, log, sq
from .christy_bosted09 import partial_width, photon_width_factor, breit_wigner
from .christy21_tables import XVALP_RESCSP21, XVALN_RESCSN21

PROTON_MASS = 0.9382727    # [mp] RESMODP21
NEUTRON_MASS = 0.939565    # [mp] RESMODN21
PION_MASS = 0.134977       # [mpi] pi0 mass
ETA_MASS = 0.547862        # [meta]
SF21_MASS = 0.938272       # [mp] SF21
SF21_PI = 3.14159          # [pi] SF21
SF21_ALPHA = 1. / 137.03599  # [alpha] SF21

Christy21SF = namedtuple("Christy21SF", "F1p FLp F2p F1n FLn F2n")


def _split(xv):
    """xval1, xvalL (1-based): RESCSP21/RESCSN21."""
    xval1 = [0.0] + list(xv[0:50])
    xvalL = [0.0] + list(xv[50:100])
    for i in range(1, 51):
        if i <= 12 or i in (47, 48):
            xvalL[i] = xval1[i]
    return xval1, xvalL


_P1, _PL = _split(XVALP_RESCSP21)
_N1, _NL = _split(XVALN_RESCSN21)


def _kinematics(m, m2, mn, mn2):
    k = (m2 - mn2) / 2. / mn
    kcm = (m2 - mn2) / 2. / m
    epi = (m2 + sq(PION_MASS) - mn2) / 2. / m
    ppi = sqrt(max(0.0, sq(epi) - sq(PION_MASS)))
    epi2 = (m2 + sq(2. * PION_MASS) - mn2) / 2. / m
    ppi2 = sqrt(max(0.0, sq(epi2) - sq(2. * PION_MASS)))
    eeta = (m2 + ETA_MASS * ETA_MASS - mn2) / 2. / m
    peta = sqrt(max(0.0, sq(eeta) - sq(ETA_MASS)))
    return k, kcm, ppi, ppi2, peta


def _resmod21(sf, w2, q2, xval, mp, mon_scale, t_offset):
    """RESMODP21 / RESMODN21: they differ only in mp, the monopole scale of mon (1.05/1.1)
    and the offset of the transverse background exponents (2.0/2.51) (checked by diff)."""
    mpi, meta = PION_MASS, ETA_MASS
    mp2 = mp * mp
    W = sqrt(w2)
    w = W
    wdif1 = w - (mp + mpi)
    q20 = xval[50]
    br1 = (0, 1.00, 0.45, 0.60, 0.65, 0.60, 0.65, 0.60)
    br3 = (0, 0.0, 0.40, 0.08, 0.0, 0.20, 0.0, 0.0)
    br2 = [0.0] + [1. - br1[i] - br3[i] for i in range(1, 8)]
    ang = (0, 1., 0., 2., 3., 0., 1., 3.)
    x0 = [0.178] * 8
    x0[1] = 0.142
    mon = 1. / (1. + q2 / mon_scale)
    xb = q2 / (q2 + w2 - mp2)
    xpr1 = 1. + (w2 - sq(mp + mpi)) / (q2 + q20)
    xpr1 = 1. / xpr1
    xpr2 = 1. + (w2 - sq(mp + meta)) / (q2 + q20)
    xpr2 = 1. / xpr2
    if w <= (mp + mpi):
        xpr1 = 1.0
    if w <= (mp + meta):
        xpr2 = 1.0
    k, kcm, ppi, ppi2, peta = _kinematics(w, w2, mp, mp2)
    mass = [0.0] + [xval[i] for i in range(1, 7)] + [xval[47]]
    intwidth = [0.0] + [xval[i] for i in range(7, 13)] + [xval[48]]
    width = [0.0] * 8
    kr = [0.0] * 8
    kcmr = [0.0] * 8
    pgam = [0.0] * 8
    for i in range(1, 8):
        r_k, r_kcm, r_ppi, r_ppi2, r_peta = _kinematics(mass[i], sq(mass[i]), mp, mp2)
        kr[i], kcmr[i] = r_k, r_kcm
        pwid1 = partial_width(intwidth[i], ppi, r_ppi, x0[i], 2. * ang[i] + 1., ang[i])
        pwid2 = partial_width(intwidth[i], ppi2, r_ppi2, x0[i], 2. * ang[i] + 4., ang[i] + 2)
        pwid2 = W / mass[i] * pwid2
        pwid3 = 0.
        if i == 2 or i == 5:
            pwid3 = partial_width(intwidth[i], peta, r_peta, x0[i], 2. * ang[i] + 1., ang[i])
        pgam[i] = photon_width_factor(kcm, kcmr[i], x0[i])
        pgam[i] = intwidth[i] * pgam[i]
        width[i] = br1[i] * pwid1 + br2[i] * pwid2 + br3[i] * pwid3
    height = [0.0] * 8
    num = 12
    for i in range(1, 7):
        rc = [0.0] + [xval[num + j] for j in range(1, 5)]
        num += 4
        if sf == 1:
            h = rc[1] * (1. + rc[2] * q2 / (1. + rc[3] * q2)) * pow(mon, rc[4])
        else:
            h = (rc[1] + rc[2] * q2) * exp(-1. * rc[3] * q2)
        height[i] = h * h
    if sf == 2:
        h = (xval[44] + xval[45] * q2) * exp(-1.0 * xval[46] * q2)
    else:
        h = xval[49] * mon
    height[7] = h * h
    sig_res = 0.0
    for i in range(1, 8):
        s = breit_wigner(w2, mass[i], width[i], pgam[i])
        s = height[i] * kr[i] / k * kcmr[i] / kcm * s / intwidth[i]
        sig_res = sig_res + s
    sig_res = sig_res * w
    if sf == 2:
        sig_res = sig_res * q2
    sig_nr = 0.
    if sf == 1 and xpr1 < 1.0:
        A0 = (1.0 + xval[44] * q2) / pow(1. + q2 / xval[42], xval[43])
        t1 = xval[38] * log(t_offset + q2 / xval[39])
        t2 = xval[40] * log(t_offset + q2 / xval[41]) + xval[45]
        if xpr1 <= 1.0:
            sig_nr = xval[37] * 389.4 * A0 * pow(1. - xpr1, t1) * pow(xpr1, t2)
        if xpr2 <= 1.0:
            sig_nr = sig_nr + xval[46] * 389.4 * A0 * pow(1. - xpr2, t1) * pow(xpr2, t2)
    elif sf == 2 and xpr1 < 1.0:
        t1 = xval[38] * log(1.001 + q2 / q20)
        t2 = xval[41] / pow(1.001 + q2 / xval[42], xval[43])
        if xpr1 <= 1.0:
            sig_nr = sig_nr + xval[37] * 389.4 * xb * pow(1. - xpr1, t1) * pow(xpr1, t2)
        sig_nr = sig_nr / log(1.001 + q2 / xval[39])
    sig = sig_res + sig_nr
    if (w - mp) < wdif1:      # as in the Fortran (true only through rounding)
        sig = 0.0
    return sig


def resmodp21(sf, w2, q2, xval):
    return _resmod21(sf, w2, q2, xval, PROTON_MASS, 1.05, 2.0)


def resmodn21(sf, w2, q2, xval):
    return _resmod21(sf, w2, q2, xval, NEUTRON_MASS, 1.1, 2.51)


def rescsp21(w2, q2):
    """RESCSP21: proton (sigma_T, sigma_L) [microbarn] (the DISP blend above W^2 = 36 is
    commented out in the Fortran)."""
    return resmodp21(1, w2, q2, _P1), resmodp21(2, w2, q2, _PL)


def rescsn21(w2, q2):
    """RESCSN21: neutron (sigma_T, sigma_L) [microbarn]."""
    return resmodn21(1, w2, q2, _N1), resmodn21(2, w2, q2, _NL)


def sf21(w2, q2):
    """SF21: F1, FL, F2 of proton and neutron at (W^2, Q^2)."""
    mp = SF21_MASS
    mp2 = mp * mp
    pi2 = SF21_PI * SF21_PI
    alpha = SF21_ALPHA
    x = q2 / (q2 + w2 - mp2)
    sigTp, sigLp = rescsp21(w2, q2)
    sigTn, sigLn = rescsn21(w2, q2)
    F1p = sigTp / 0.3894e3 / pi2 / alpha / 8.0 * abs(w2 - mp2)
    F1n = sigTn / 0.3894e3 / pi2 / alpha / 8.0 * abs(w2 - mp2)
    FLp = sigLp * 2.0 * x / 0.3894e3 / pi2 / alpha / 8.0 * abs(w2 - mp2)
    FLn = sigLn * 2.0 * x / 0.3894e3 / pi2 / alpha / 8.0 * abs(w2 - mp2)
    F2p = (2. * x * F1p + FLp) / (1. + 4. * mp2 * x * x / q2)
    F2n = (2. * x * F1n + FLn) / (1. + 4. * mp2 * x * x / q2)
    return Christy21SF(F1p, FLp, F2p, F1n, FLn, F2n)
