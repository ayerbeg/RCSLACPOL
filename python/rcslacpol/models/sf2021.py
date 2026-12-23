# sf2021.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# Translated from: newSFs.f (version of 1/19/2026: F1F2new, A1new), sek_2021.f
#                  (S. E. Kuhn; received 2026-12-22), with the fixes of defects B55, B56
#                  agreed with S. Kuhn (fortran/, 2021 build)
#                  through the C++ translation (src/models/sf2021.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The 2021 RCSLACPOL structure-function model set: the 2012 set with the newer unpolarized
resonance fits and the 2021 proton A1 fit.

The default model set since December 2026 (models.model_set; StructureFunctions2012 stays
selectable).  Validated against the Fortran package (fortran/, the 2021 build: newSFs.f of
1/19/2026 with the fixes of defects B19, B55, B56).  A 2021 neutron A1 fit does not exist:
IA1 = 7..9 give A1 = 0 for everything but the proton.

Changes with respect to StructureFunctions2012 (newSFs.f 2012 -> 1/19/2026):

* unpolarized_F1F2 [F1F2new]: model codes 10..25 (SFchoice): 10 Christy-Bosted 2007
  (F1F207.f); 11..19 as in 2012; 20..22 Christy-Kalantarians 2014 (p and n only);
  23..25 Christy et al. 2021 (SF21; p and n only).  Error variants: +F2 error for
  12/15/18/21/24, R shifted for 13/16/19/22/25.  Resonance region blended into DIS over
  8 < Q^2 < 12, 6 < W^2 < 10 GeV^2 (16..32 / 16..32 for 23..25); the 2009 "dr" variant is
  blended into the standard one over 2.1 < W < 2.414 GeV.
* dis_A1 [A1new]: IA1 4..6 sek_me (as 2012), 7..9 sek_2021 (proton only).
* polarized_g1g2: defect B02 fixed in the 2021 file (set in the constructor).
* deuteron: the 2012 hook (DSFs/Yoni) is kept, as agreed with S. Kuhn (B56).
* above Q^2 = 11 GeV^2 the 2007/2009 deuteron resonance fits vanish (B55):
  ``old_fits_above_Q2_limit`` = "dis_only" (default, agreed fix) or "unprotected" (the
  2021 file as received); further behaviours: override ``old_resonance_fits_usable``.
"""
from math import cos, sin, atan, fabs, sqrt as _sqrt, log as _log

from .. import constants
from ..fmath import pow, fint
from ..io.list_directed import ListDirectedReader
from .christy_bosted09 import W2_MIN
from .christy_kalantarians14 import ChristyKalantarians14
from .christy21 import sf21
from .r1998 import r1998
from .sf2012 import (StructureFunctions2012, MODEL_NUCLEON_MASS, SEKME_PROTON_MASS, SEKME_TWO_PROTON_MASS,
                     R_TABLE_Q2_ORIGIN, R_TABLE_Q2_FIRST, TABLE_BINS_PER_DECADE, _interpolate, _F1_from_F2)

nucleon_mass = constants.nucleon_mass
nucleon_mass2 = constants.nucleon_mass2
_LOG10 = _log(10.0)

F1F2NEW_PI = 3.1415927        # [pival = 3.1415927, REAL*4] F1F2new 2021
Q2_MAX = 2.0e4                # [2.0D4] F1F2new 2021 kinematic limit (2012: 1.0D4)
OLD_FITS_Q2_LIMIT = 11.0      # [11.0] RESMODD, resmodd07: zero above this Q^2
DIS_A1_2021_N_PARAMS = 9      # [NUMP] sek_2021 proton fit
DIS_ONLY, UNPROTECTED = "dis_only", "unprotected"


def _shift_R_by_error_2021(sf_choice, R, dR):
    """SFchoice 13, 16, 19, 22, 25: R moved by its error, away from zero [F1F2new 2021]."""
    if sf_choice in (13, 16, 19, 22, 25):
        return R + dR if R < dR else R - dR
    return R


_PLUS_ERROR_CHOICES = (12, 15, 18, 21, 24)


class StructureFunctions2021(StructureFunctions2012):
    """The 2021 model set (see the module docstring)."""

    def __init__(self, ctx, data_dir=".", old_fits_above_Q2_limit=DIS_ONLY, old_fits_Q2_limit=OLD_FITS_Q2_LIMIT):
        super().__init__(ctx, data_dir)
        if old_fits_above_Q2_limit not in (DIS_ONLY, UNPROTECTED):
            raise ValueError(f"old_fits_above_Q2_limit: {old_fits_above_Q2_limit!r} (allowed: dis_only, unprotected)")
        self.old_fits_above_Q2_limit = old_fits_above_Q2_limit
        self.old_fits_Q2_limit = old_fits_Q2_limit
        self.christy_kalantarians = ChristyKalantarians14()
        self.last_Rtemp = 0.0    # static local Rtemp of F1F2new
        self.last_delA1 = 0.0    # static local delA1 of A1new (stale for sek_2021, targets != 'P')
        self._dis_A1p_2021_loaded = False
        self._A1p_2021_par = [0.0] * (DIS_A1_2021_N_PARAMS + 1)
        self._A1p_2021_err = [[0.0] * (DIS_A1_2021_N_PARAMS + 1) for _ in range(DIS_A1_2021_N_PARAMS + 1)]
        # G1G2new of the 2021 file scales A2p and A2n once each below the grid (B02 fixed)
        ctx.fixes.b02_a2n_lowq2_scaling = True

    def old_resonance_fits_usable(self, sf_choice, Q2):
        """Whether the 2007/2009 resonance fits may be used at this Q^2 (hook of defect B55)."""
        if self.old_fits_above_Q2_limit == UNPROTECTED:
            return True
        return not (sf_choice <= 19 and Q2 >= self.old_fits_Q2_limit)

    # ------------------------------------------------------------------------------------
    # unpolarized_F1F2 [F1F2new 2021]
    # ------------------------------------------------------------------------------------
    def unpolarized_F1F2(self, x, Q2, target, suppress=False):
        """[F1F2new 2021] Returns (F1, F2, sigma_n_over_p); see StructureFunctions2012.

        As in the 2012 class the last results are remembered (the result does not depend on
        the saved R or Rtemp, which F1F2IN07/09 overwrite on every path reached); the saved
        last_R and last_Rtemp are restored with them.
        """
        memo = self._F1F2_memo
        key = (x, Q2, target, suppress, self.ctx.flags.unpolarized_sf_choice)
        r = memo.get(key)
        if r is not None:
            self.last_R, self.last_Rtemp = r[3], r[4]
            return r[0], r[1], r[2]
        F1, F2, sigma_n_over_p = self._unpolarized_F1F2_2021(x, Q2, target, suppress)
        if x > 0.0 and Q2 > 0.0:
            if len(memo) >= 128:
                memo.clear()
            memo[key] = (F1, F2, sigma_n_over_p, self.last_R, self.last_Rtemp)
        return F1, F2, sigma_n_over_p

    def _unpolarized_F1F2_2021(self, x, Q2, target, suppress):
        sf_choice = self.ctx.flags.unpolarized_sf_choice
        pival = F1F2NEW_PI
        alpha = constants.alpha
        F1 = F2 = 0.0
        sigma_n_over_p = 0.0
        if x <= 0.0:
            return F1, F2, sigma_n_over_p
        nu = Q2 / (2.0 * nucleon_mass * x)
        W2 = nucleon_mass2 + 2.0 * nucleon_mass * nu - Q2
        if W2 <= 0.0 or Q2 <= 0.0 or Q2 > Q2_MAX:
            return F1, F2, sigma_n_over_p
        if not self._resonance_R_loaded:
            self._resonance_R_loaded = True
            self._load_resonance_R_table()
        blend_old_new = False
        if sf_choice < 10 or sf_choice > 25:
            return F1, F2, sigma_n_over_p
        if target == 'P':
            Z_nucleus, A_nucleus = 1.0, 1.0
        elif target == 'D':
            Z_nucleus, A_nucleus = 1.0, 2.0
        elif target == 'N':
            Z_nucleus, A_nucleus = 0.0, 1.0
        elif target == '3':
            Z_nucleus, A_nucleus = 2.0, 3.0
        else:
            return F1, F2, sigma_n_over_p
        if fabs(A_nucleus - 1.0) > 1.0e-5 and sf_choice > 19:   # latest models only for p and n
            return F1, F2, sigma_n_over_p
        if sf_choice > 22:
            q2lo, q2hi, w2lo, w2hi = 16.0, 32.0, 16.0, 32.0
        else:
            q2lo, q2hi, w2lo, w2hi = 8.0, 12.0, 6.0, 10.0
        do_resonance = Q2 < q2hi and W2 < w2hi and not suppress
        if not self.old_resonance_fits_usable(sf_choice, Q2):   # B55
            do_resonance = False
        do_dis = (not do_resonance) or W2 > w2lo or Q2 > q2lo
        R = self.last_R
        dR = 0.0
        F1_res = F2_res = 0.0
        cb, cb_dr = self.christy_bosted, self.christy_bosted_dr

        if do_resonance:
            W = _sqrt(W2)
            if W2 <= W2_MIN and A_nucleus < 1.5:
                return F1, F2, sigma_n_over_p
            frac_old = frac_new = R_new = 0.0
            if sf_choice > 22:   # Christy et al. 2021 (SF21); goto 444
                s = sf21(W2, Q2)
                FL = s.FLp if Z_nucleus >= 0.99 else s.FLn
                F1 = s.F1p if Z_nucleus >= 0.99 else s.F1n
                F2 = s.F2p if Z_nucleus >= 0.99 else s.F2n
                R = FL / (2.0 * F1 * x) if (F1 * x) > 0.0 else 0.0
                dR = 0.1 * fabs(R) + 0.02
            else:
                if W2 <= 4.0:
                    Q2_old = 0.08 * (W2 - 2.0)
                    Q2_new = 0.08 * W2
                else:
                    Q2_old, Q2_new = 0.16, 0.32
                if sf_choice > 19 and Q2 > Q2_old:   # Christy-Kalantarians 2014
                    blend_old_new = Q2 <= Q2_new
                    if Z_nucleus >= 0.99:
                        sigtp, siglp = self.christy_kalantarians.rescsp(W2, Q2)
                        f2pm = sigtp + siglp
                        f2pm = f2pm * 2.0 * x * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3
                        f2pm = f2pm / (1.0 + 4.0 * nucleon_mass2 * x * x / Q2)
                        f1pm = sigtp * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3
                        R_new = 0.0
                        if sigtp > 0.0:
                            R_new = siglp / sigtp
                        F1_new, F2_new = f1pm, f2pm
                    else:
                        sigt, sigl = self.christy_kalantarians.rescsn(W2, Q2)
                        f2nm = sigt + sigl
                        rn = sigl / sigt
                        f2nm = f2nm * 2.0 * x * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3
                        f2nm = f2nm / (1.0 + 4.0 * nucleon_mass2 * x * x / Q2)
                        f1nm = sigt * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3
                        R_new = rn
                        F1_new, F2_new = f1nm, f2nm
                    if blend_old_new:
                        F1_old, F2_old, R = cb.inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, R)
                        frac_old = (Q2_new - Q2) / (Q2_new - Q2_old)
                        frac_new = (Q2 - Q2_old) / (Q2_new - Q2_old)
                        F1 = F1_old * frac_old + F1_new * frac_new
                        F2 = F2_old * frac_old + F2_new * frac_new
                        R = R * frac_old + R_new * frac_new
                    else:
                        F1, F2, R = F1_new, F2_new, R_new
                elif sf_choice > 16:   # 2009 "dr", blended into the standard one above W = 2.1
                    if W > 2.414159265:
                        F1, F2, R = cb.inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, R)
                    else:
                        F1, F2, R = cb_dr.inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, R)
                        if W > 2.1:
                            F1_std, F2_std, self.last_Rtemp = cb.inelastic_F1F2(
                                Z_nucleus, A_nucleus, Q2, W2, self.last_Rtemp)
                            Rt = self.last_Rtemp
                            F1 = F1_std + 0.5 * (F1 - F1_std) * (1.0 + cos(10.0 * (W - 2.1)))
                            F2 = F2_std + 0.5 * (F2 - F2_std) * (1.0 + cos(10.0 * (W - 2.1)))
                            R = Rt + 0.5 * (R - Rt) * (1.0 + cos(10.0 * (W - 2.1)))
                elif sf_choice == 10:
                    F1, F2, R = cb.inelastic_F1F2_2007(Z_nucleus, A_nucleus, Q2, W2, R)
                else:
                    F1, F2, R = cb.inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, R)

                self.last_Rtemp = R
                dR_default = 0.1 * fabs(R) + 0.02
                iW = fint(W * 1.0e2 - 0.5)
                dR = dR_default
                if iW >= 107 and (sf_choice < 14 or blend_old_new) and iW <= 202:
                    tdR, tR = self._resonance_R_table[1], self._resonance_R_table[2]
                    R = 0.0
                    dR = 0.0
                    frac_W_hi = W * 1.0e2 - 0.5 - iW
                    frac_W_lo = 1.0 - frac_W_hi
                    frac_Q2_hi = (_log(Q2 / R_TABLE_Q2_ORIGIN) / _LOG10) * TABLE_BINS_PER_DECADE
                    frac_Q2_lo = 0.0
                    iQ2 = 0
                    done = False
                    if frac_Q2_hi >= 1.0:
                        iQ2 = fint(frac_Q2_hi)
                        frac_Q2_hi = frac_Q2_hi - iQ2
                        frac_Q2_lo = 1.0 - frac_Q2_hi
                        if iQ2 > 39:
                            r = r1998(x, Q2)
                            R, dR = r.R, r.dR
                            done = True
                    else:
                        R = (frac_W_lo * tR[1][iW] + frac_W_hi * tR[1][iW + 1]) * Q2 / R_TABLE_Q2_FIRST
                        dR = (frac_W_lo * tdR[1][iW] + frac_W_hi * tdR[1][iW + 1]) * Q2 / R_TABLE_Q2_FIRST
                        dR = fabs(R - dR) + 0.1 * fabs(R) + 0.02
                        done = True
                    if not done:
                        R = _interpolate(tR, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi)
                        if blend_old_new:
                            R = frac_old * R + frac_new * R_new
                        dR = _interpolate(tdR, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi)
                        dR = 0.5 * fabs(R - dR) + 0.1 * fabs(R) + 0.02
            # label 444
            if R < 0.0:
                R = 0.0
            if R < 0.02 and R < Q2:   # minimum R to avoid A2(Soffer) = 0
                R = Q2 if Q2 < 0.02 else 0.02
            R = _shift_R_by_error_2021(sf_choice, R, dR)
            F1 = _F1_from_F2(x, Q2, F2, R)
            if A_nucleus > 1.5:
                if 10 < sf_choice < 17:
                    F1qe, F2qe = cb.quasielastic_F1F2(Z_nucleus, A_nucleus, Q2, W2)
                elif sf_choice == 10:
                    F1qe, F2qe = cb.quasielastic_F1F2_2007(Z_nucleus, A_nucleus, Q2, W2)
                else:
                    F1qe, F2qe = cb_dr.quasielastic_F1F2(Z_nucleus, A_nucleus, Q2, W2)
                if F1qe > 0.0:
                    F1 = F1 + F1qe
                if F2qe > 0.0:
                    F2 = F2 + F2qe
            if sf_choice in _PLUS_ERROR_CHOICES:
                F1 = F1 * 1.03
                F2 = F2 * 1.03
            F1_res, F2_res = F1, F2
            self.last_R = R

        if do_dis:   # unchanged from 2012 except the error-variant lists and the blending limits
            allm = self.allm07.evaluate(x, Q2, W2, 1)
            W2 = allm.W2   # SIGMATOT_PARAM overwrites its W2 argument (flag=1)
            F2 = allm.F2
            if W2 <= 1.4:
                c1155 = 1.155 ** 0.25
                c140 = 1.40 ** 0.25
                F2 = F2 * (pow(W2, 0.25) - c1155) / (c140 - c1155)
                if F2 < 0.0:
                    F2 = 0.0
            if sf_choice in _PLUS_ERROR_CHOICES:
                F2 = F2 + allm.F2_error
            if target != 'P':
                x_eff, Q2_eff = x, Q2
                if Q2_eff < 0.4:
                    if Q2_eff < 0.0001:
                        return F1, F2, sigma_n_over_p
                    Q2_eff = 0.4
                    x_eff = x * (1.0 + 0.2715 / Q2) / 1.67875
                    if x_eff >= 1.0:
                        return F1, F2, sigma_n_over_p
                x_eff2 = x_eff * x_eff
                x_eff3 = x_eff2 * x_eff
                x_linear = x_eff if self.ctx.fixes.b26_signp_xeff else x   # defect B26 (also in 2021)
                ratio_a = 0.979 - 1.692 * x_linear + 2.797 * x_eff2 - 4.313 * x_eff3 + 3.075 * x_eff3 * x_linear
                ratio_b = (-.171) * x_eff2 + .244 * x_eff3
                sigma_n_over_p = ratio_a * (1 + x_eff2 / Q2_eff) * pow(Q2_eff / 20., ratio_b)
                if sigma_n_over_p <= 0.0:
                    sigma_n_over_p = 0.0
                if sigma_n_over_p >= 1.0:
                    sigma_n_over_p = 1.0
                if target == 'N':
                    F2 = F2 * sigma_n_over_p
                if target == 'D':
                    F2 = F2 * (1.0 + sigma_n_over_p)
                if target == '3':
                    F2 = F2 * (2.0 + sigma_n_over_p)
            r = r1998(x, Q2)
            R, dR = r.R, r.dR
            R = _shift_R_by_error_2021(sf_choice, R, dR)
            self.last_R = R
            F1 = _F1_from_F2(x, Q2, F2, R)
            if do_resonance and Q2 < q2hi and W2 < w2hi:
                blend_angle = 0.0
                if Q2 > q2lo:
                    blend_angle = (Q2 - q2lo) / (q2hi - q2lo)
                if W2 > w2lo:
                    blend_angle = blend_angle + (1.0 - blend_angle) * (W2 - w2lo) / (w2hi - w2lo)
                blend_angle = blend_angle * 1.570796327   # pi/2
                s, c = sin(blend_angle), cos(blend_angle)
                F1 = F1 * (s * s) + F1_res * (c * c)
                F2 = F2 * (s * s) + F2_res * (c * c)
        self.last_R = R
        return F1, F2, sigma_n_over_p

    # ------------------------------------------------------------------------------------
    # dis_A1 [A1new 2021]
    # ------------------------------------------------------------------------------------
    def dis_A1(self, x, Q2, target, sigma_n_over_p):
        """Returns (sigma_n_over_p, A1): IA1 4..6 sek_me, 7..9 sek_2021."""
        A1_model = self.ctx.flags.dis_A1_model_code
        A1 = 0.0
        if x >= 0.000001:
            W2 = MODEL_NUCLEON_MASS * MODEL_NUCLEON_MASS + Q2 * (1.0 / x - 1.0)
        else:
            W2 = x   # "cludge to be able to handle real photons" (Fortran comment)
        if 4 <= A1_model <= 6:
            sigma_n_over_p, A1, self.last_delA1 = self.dis_A1_fit(W2, Q2, target, sigma_n_over_p)
            if A1_model == 5:
                A1 = A1 + self.last_delA1
            if A1_model == 6:
                A1 = A1 - self.last_delA1
        elif 7 <= A1_model <= 9:
            A1, self.last_delA1 = self.dis_A1_fit_2021(W2, Q2, target, A1, self.last_delA1)
            if A1_model == 8:
                A1 = A1 + self.last_delA1
            if A1_model == 9:
                A1 = A1 - self.last_delA1
        else:
            print("  \n ***** ERROR:  invalid value for parameter IA1 !\n  ")
        return sigma_n_over_p, A1

    # ------------------------------------------------------------------------------------
    # dis_A1_fit_2021 [sek_2021]: proton only (the n/d/3He branches are unreachable)
    # ------------------------------------------------------------------------------------
    def _load_dis_A1_fit_2021(self):
        n = DIS_A1_2021_N_PARAMS
        reader = ListDirectedReader(self.path("disa1p_2021.dat"))
        for i in range(1, n + 1):
            v = reader.read(1)
            if v is None:
                raise RuntimeError("End of file reading " + reader.path + " (sek_2021 needs 9 parameters)")
            self._A1p_2021_par[i] = v[0]
        reader = ListDirectedReader(self.path("disa1p_err_2021.dat"))
        for i in range(1, n + 1):
            row = reader.read(n)
            if row is None:
                raise RuntimeError("End of file reading " + reader.path + " (sek_2021 needs a 9x9 error matrix)")
            self._A1p_2021_err[i][1:] = list(row)

    def dis_A1_fit_2021(self, W2, Q2, target, A1, A1_error):
        """[sek_2021] 2021 DIS A1 fit of the proton and its 1-sigma uncertainty:
        A1 = xi^(p1 + p2 atan(p3^2 Q2)) (1 + (p4 + p5 atan(p6^2 Q2)) sin(pi xi^(p7^2))
        + p8 (1 - xi)^(p9^2)).  For targets other than 'P' A1 and A1_error are returned
        unchanged ("awaiting new fit").  Returns (A1, A1_error)."""
        if target != 'P':
            return A1, A1_error
        if not self._dis_A1p_2021_loaded:
            self._load_dis_A1_fit_2021()
            self._dis_A1p_2021_loaded = True
        py = constants.pi   # [py = 3.141592654]
        A1, A1_error = 0.0, 1.0
        photon_point_Q2 = 0.27150
        Mp = SEKME_PROTON_MASS
        nu = (W2 - Mp * Mp + Q2) / SEKME_TWO_PROTON_MASS
        if nu > 0.0 and Q2 >= 0.0:
            xi = (Q2 + photon_point_Q2) / Mp / (nu + _sqrt(nu * nu + Q2))
        else:
            print(f" Bad nu, Wsq or Qsq! {nu:25.16E} {W2:25.16E} {Q2:25.16E}")
            return A1, A1_error
        p = self._A1p_2021_par
        a = p[1] + p[2] * atan(p[3] * p[3] * Q2)
        b = p[4] + p[5] * atan(p[6] * p[6] * Q2)
        c = sin(py * pow(xi, p[7] * p[7]))
        d = p[8] * pow(1.0 - xi, p[9] * p[9])
        A1p = pow(xi, a) * (1.0 + b * c + d)
        der = [0.0] * 10
        der[1] = _log(xi) * A1p
        der[2] = der[1] * atan(p[3] * p[3] * Q2)
        der[3] = der[1] * 2.0 * p[2] * p[3] * Q2 / (p[3] * p[3] * p[3] * p[3] * Q2 * Q2 + 1.0)
        der[4] = pow(xi, a) * c
        der[5] = der[4] * atan(p[6] * p[6] * Q2)
        der[6] = der[4] * 2.0 * p[5] * p[6] * Q2 / (p[6] * p[6] * p[6] * p[6] * Q2 * Q2 + 1)
        der[7] = (2.0 * py * p[7] * pow(xi, p[7] * p[7]) * cos(py * pow(xi, p[7] * p[7]))
                  * pow(xi, a) * b * _log(xi))
        der[8] = pow(xi, a) * pow(1.0 - xi, p[9] * p[9])
        der[9] = pow(xi, a) * p[8] * 2.0 * p[9] * pow(1.0 - xi, p[9] * p[9]) * _log(1.0 - xi)
        variance = 0.0
        err = self._A1p_2021_err
        for j in range(1, DIS_A1_2021_N_PARAMS + 1):
            for k in range(1, DIS_A1_2021_N_PARAMS + 1):
                variance = variance + err[j][k] * der[j] * der[k]
        return A1p, _sqrt(variance)
