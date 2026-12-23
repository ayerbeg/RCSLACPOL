# christy_kalantarians14.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# Translated from: newSFs.f (version of 1/19/2026, S. E. Kuhn): RESCSP, RESCSN, RESMODP,
#                  RESMODN, DISP (fit of M. E. Christy and N. Kalantarians, 2014)
#                  through the C++ translation (src/models/christy_kalantarians14.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Christy-Kalantarians 2014 resonance fits of the proton and the neutron (SFchoice 20-22).

``rescsp`` / ``rescsn`` return sigma_T, sigma_L [microbarn] at (W^2, Q^2).  The proton uses
RESMOD507 of the 2009 fit with its own parameters (RESMODP = RESMOD507 + a cut below
W^2 = 1.159) and, above W^2 = 9, the DIS form DISP (ALLM97 F2 + R1990).  The neutron
uses RESMODN (neutron mass, different longitudinal background).
"""
from ..fmath import sqrt, pow, exp, log, sq
from .allm07 import allm97_F2
from .r1998 import r1990
from .christy_bosted09 import (ChristyBosted09, PION_MASS, ETA_MASS, HEIGHT_Q2_SCALE, LAMBDA_QCD,
                               partial_width, photon_width_factor, breit_wigner)
from .christy_kalantarians14_tables import XVALP_RESCSP, XVALN_F1F2NEW

NEUTRON_MASS = 0.939565       # [mp] RESMODN
DISP_PROTON_MASS = 0.938272   # [mp2 = 0.938272**2] DISP
DISP_PI = 3.14159             # [pi] DISP
DISP_ALPHA = 1. / 137.03599   # [alpha] DISP
W2_DIS = 9.0                  # RESCSP: DISP above this W^2
W2_CUT_PROTON = 1.159         # RESMODP: sigma = 0 below this W^2


def _split(xv):
    """xval1 (transverse) and xvalL (longitudinal), 1-based (RESCSP/RESCSN)."""
    xval1 = [0.0] + list(xv[0:50])
    xvalL = [0.0] + list(xv[50:100])
    for i in range(1, 13):
        xvalL[i] = xval1[i]
    xvalL[43] = xval1[47]
    xvalL[44] = xval1[48]
    xvalL[50] = xval1[50]
    return xval1, xvalL


def _kinematics(m, m2, mn, mn2):
    """k_lab, k_cm, p_pi, p_2pi, p_eta for a nucleon of mass mn (RESMODN)."""
    k_lab = (m2 - mn2) / 2. / mn
    k_cm = (m2 - mn2) / 2. / m
    e_pi = (m2 + sq(PION_MASS) - mn2) / 2. / m
    p_pi = sqrt(max(0.0, sq(e_pi) - sq(PION_MASS)))
    e_2pi = (m2 + sq(2. * PION_MASS) - mn2) / 2. / m
    p_2pi = sqrt(max(0.0, sq(e_2pi) - sq(2. * PION_MASS)))
    e_eta = (m2 + ETA_MASS * ETA_MASS - mn2) / 2. / m
    p_eta = sqrt(max(0.0, sq(e_eta) - sq(ETA_MASS)))
    return k_lab, k_cm, p_pi, p_2pi, p_eta


class ChristyKalantarians14:
    """rescsp, rescsn (+ resmodp, resmodn, disp) of newSFs.f 2021."""

    def __init__(self):
        self._cb = ChristyBosted09()
        self._p1, self._pL = _split(XVALP_RESCSP)
        self._n1, self._nL = _split(XVALN_F1F2NEW)
        self._split_cache = {}

    @staticmethod
    def f1f2new_xvaln():
        """The neutron parameters of F1F2new (DATA xvaln)."""
        return XVALN_F1F2NEW

    def rescsp(self, w2, q2):
        """RESCSP: proton (sigma_T, sigma_L).  The Fortran also calls DISP below W^2 = 9 and
        discards the result (no side effect): omitted."""
        sigt = self.resmodp(1, w2, q2, self._p1)
        sigl = self.resmodp(2, w2, q2, self._pL)
        if w2 > W2_DIS:
            sigt, sigl = self.disp(w2, q2)
        return sigt, sigl

    def rescsn(self, w2, q2, xvaln=None):
        """RESCSN: neutron (sigma_T, sigma_L); default parameters: xvaln of F1F2new."""
        if xvaln is None:
            x1, xL = self._n1, self._nL
        else:
            x1, xL = _split(xvaln)
        return self.resmodn(1, w2, q2, x1), self.resmodn(2, w2, q2, xL)

    def resmodp(self, sf, w2, q2, xval):
        """RESMODP = RESMOD507 of F1F209.f + sigma = 0 below W^2 = 1.159 (checked by diff)."""
        sig = self._cb.resmod507(sf, w2, q2, xval)
        if w2 < W2_CUT_PROTON:
            sig = 0.0
        return sig

    @staticmethod
    def disp(w2, q2):
        """DISP: DIS sigma_T, sigma_L of the proton from ALLM97 F2 and R1990."""
        mp2 = DISP_PROTON_MASS
        mp2 = mp2 * mp2
        pi2 = DISP_PI * DISP_PI
        alpha = DISP_ALPHA
        x = q2 / (w2 + q2 - mp2)
        f2 = allm97_F2(x, q2)
        r = r1990(x, q2).R
        f1 = f2 / 2. / x / (r + 1.0) * (1.0 + 4.0 * mp2 * x * x / q2)
        sigt = 0.3894e3 * f1 * pi2 * alpha * 8.0 / abs(w2 - mp2)
        return sigt, r * sigt

    @staticmethod
    def resmodn(sf, w2, q2, xval):
        """RESMODN: as RESMOD507 but neutron mass, wdif(1), xpr(1) = 0 below the pion
        threshold, a different longitudinal background, |sig_res|, |sig_nr|, sigma = 0
        below the pion threshold.  ``xval`` is 1-based."""
        mp = NEUTRON_MASS
        mp2 = mp * mp
        W = sqrt(w2)
        w = W
        wdif1 = w - (mp + PION_MASS)
        if w < (mp + PION_MASS):
            wdif1 = 0.0
        m0 = xval[49] if sf == 2 else 0.125
        q20 = 0.05 if sf == 1 else 0.125
        br1 = (0, 1.0, 0.45, 0.65, 0.65, 0.4, 0.65, 0.50)
        br3 = (0, 0.0, 0.45, 0.0, 0.0, 0.1, 0.0, 0.0)
        br2 = [0.0] + [1. - br1[i] - br3[i] for i in range(1, 8)]
        ang = (0, 1., 0., 2., 3., 0., 1., 3.)
        x0 = [0.215] * 8
        x0[1] = xval[50]
        xb = q2 / (q2 + w2 - mp2)
        xpr1 = 1. + (w2 - sq(mp + PION_MASS)) / (q2 + q20)
        xpr1 = 1. / xpr1
        if w < (mp + PION_MASS):
            xpr1 = 0.0
        t = log(log((q2 + m0) / (LAMBDA_QCD * LAMBDA_QCD)) / log(m0 / (LAMBDA_QCD * LAMBDA_QCD)))
        k, kcm, ppi, ppi2, peta = _kinematics(w, w2, mp, mp2)
        mass = [0.0] + [xval[i] for i in range(1, 7)]
        intwidth = [0.0] + [xval[i] for i in range(7, 13)]
        if sf == 2:
            mass.append(xval[43])
            intwidth.append(xval[44])
        else:
            mass.append(xval[47])
            intwidth.append(xval[48])
        num = 12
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
        for i in range(1, 7):
            rc = [0.0] + [xval[num + j] for j in range(1, 5)]
            num += 4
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
        nr = [[0.0] * 5]
        for i in range(1, 4):
            nr.append([0.0] + [xval[num + j] for j in range(1, 5)])
            num += 4
        sig_res = 0.0
        for i in range(1, 8):
            s = breit_wigner(w2, mass[i], width[i], pgam[i])
            s = height[i] * kr[i] / k * kcmr[i] / kcm * s / intwidth[i]
            sig_res = sig_res + s
        sig_res = sig_res * w
        sig_nr = 0.
        if sf == 1:
            for i in (1, 2):
                h_nr = nr[i][1] / pow(q2 + nr[i][2], nr[i][3] + nr[i][4] * q2 + xval[44 + i] * sq(q2))
                sig_nr = sig_nr + h_nr * pow(wdif1, (2 * i + 1) / 2.)
            sig_nr = sig_nr * xpr1
        elif sf == 2:
            # (1-xb)**(nr_coef(1,2)+0.0*t): the 0.0*t is kept (propagates a NaN t as the Fortran)
            sig_nr = sig_nr + nr[1][1] * pow(1. - xb, nr[1][2] + 0.0 * t) * \
                pow(xb, xval[41] + xval[42] * t) * pow(1. / (1. + q2 / nr[1][3]), nr[1][4])
        sig_res = abs(sig_res)
        sig_nr = abs(sig_nr)
        sig = sig_res + sig_nr
        if w < (mp + PION_MASS):
            sig = 0.0
        return sig
