# sf2012.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: newSFs.f, DSFs.f, Yoni.f, sek_me.f (Fortran RCSLACPOL, 2012 version)
#                  L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen
#                  S. E. Kuhn (smearing after W. Melnitchouk and Y. Kahn);
#                  A1 fit: D. Teama, N. Guler, S. E. Kuhn
#                  through the C++ translation (src/models/sf2012.cpp, sf2012_deuteron.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The 2012 RCSLACPOL structure-function model set (S.E. Kuhn et al.).

What the model is
-----------------
A patchwork of fits that covers the whole (x, Q^2) plane needed by the radiative tails, from
the elastic peak to deep-inelastic scattering:

* unpolarized F1, F2 (:meth:`StructureFunctions2012.unpolarized_F1F2`):
  resonance region (W^2 < 9, Q^2 < 10 GeV^2): Christy-Bosted 2009 fits (F1F209);
  DIS: F2 from ALLM07 (proton), neutron/deuteron/3He from a sigma_n/sigma_p
  parametrization, and R = sigma_L/sigma_T from R1998; smooth sin^2/cos^2 blending over
  6 < W^2 < 9 GeV^2 and 4 < Q^2 < 10 GeV^2; in the resonance region an ad-hoc table of R
  (resaR_fit_final.dat) can replace the Christy-Bosted R.
* polarized g1, g2 (:meth:`~StructureFunctions2012.polarized_g1g2`):
  resonance region (W < 2.005 GeV): tables of A1, A2 for p and n on a (Q^2, W) grid
  (resa{1,2}{p,n}_fit_final.dat, EG1-based "Kuhn" model); DIS (W > 2.035 GeV): A1 from
  the Teama/Guler/Kuhn fit (dis_A1_fit, file sek_me.f) and g2 from the model chosen by
  g2_model (dis_g1g2); linear blending in between;
  g1 = F1 (A1 + gamma A2)/(1 + gamma^2), g2 = F1 (A2/gamma - A1)/(1 + gamma^2).
* deuteron: convolution of the free p and n with the Melnitchouk/Kahn smearing functions
  (deuteron_structure_functions, smeared_nucleon; Yoni.f, DSFs.f);
* 3He: p and n with effective polarizations P_n = 0.87, P_p = -0.027;
* elastic and quasi-elastic peaks: nucleon, deuteron and 3He form factors
  (form_factors.py) with Pauli suppression (pauli_suppression).

Fortran correspondence (routines that the 2012 executable reaches)

* newSFs.f: A1new = dis_A1, ELASnew = elastic_structure_functions, F1F2new =
  unpolarized_F1F2, G1G2DIS = dis_g1g2, G1G2new = polarized_g1g2, G2TW3new = g2_twist3,
  INELnew = inelastic_structure_functions, PAULI_SUPPnew = pauli_suppression,
  Q_E_VANORDENnew = van_orden_suppression (+ENTRY Q_E_VANORDEN_INITnew = van_orden_init);
* DSFs.f = deuteron_structure_functions, Yoni.f = smeared_nucleon;
* sek_me.f = dis_A1_fit (Teama/Guler/Kuhn 2007 fit of A1p, A1n with error band).

Old/models.f is linked by the 2012 Makefile but unreachable; it is not ported.

Model choices (``context.flags``):

* unpolarized_sf_choice 11..19 (SFchoice): 11 nominal; 12/15/18 F2 + its error (x1.03 in
  the resonance region); 13/16/19 R shifted by its error; 14-16 drop the ad-hoc R table;
  17-19 use the "dr" variant of Christy-Bosted (R_d correction, E06-009).  Any other value
  -> F1 = F2 = 0 silently (defect B05).
* resonance_asymmetry_choice 11..15 (AsymChoice): which of the three model columns of the
  resonance tables is used: 11/12/13 -> A1 from column 3/2/1 (A2 column 3); 14/15 -> A2
  from column 2/1 (A1 column 3); other values -> A1 = A2 = 0 (B06).
* g2_model_code (IPOL, dis_g1g2): 1 A1 fit and g2 = g2^WW; 2, 3 g2 = g2^WW + twist-3 fit
  (E155x); 4 g2 = 0; 5 A2 = 0; 6 A_perp = 0 (angle bug B03); 7 A2 at the Soffer limit.
* dis_A1_model_code (IA1, dis_A1): 4 fit nominal, 5 fit + error, 6 fit - error.

Extending: unpolarized_F1F2, dis_A1, polarized_g1g2 and dis_g1g2 can be overridden in a
subclass to plug in a new unpolarized model, a new A1 fit, etc., while keeping the rest of
the 2012 machinery (see the Developer manual).

State: the Fortran SAVE (static) variables are attributes: data tables read on first use
(lazily, exactly when the Fortran reads them), and the few local variables whose previous
value leaks into a later call (last_R, last_A1p, ...).

Interface convention of this port: the Fortran output arguments are returned as tuples;
arguments that are in/out in the Fortran (and whose input value matters) are parameters
*and* part of the returned tuple.  Fortran names are given in [brackets]; line numbers
refer to the original newSFs.f, Yoni.f, DSFs.f and sek_me.f.
"""
import math
import os
import sys
from math import sin, cos, atan, fabs, asin, tan, sqrt as _sqrt, log as _log
from types import SimpleNamespace

from .. import constants
from ..fmath import sqrt, pow, log, fint, sq, ipow3, ipow4
from ..io.list_directed import ListDirectedReader
from .allm07 import Allm07
from .christy_bosted09 import ChristyBosted09, STANDARD, DR, W2_MIN
from .form_factors import nucleon_form_factors, deuteron_form_factors, he3_form_factors
from .r1998 import r1998
from .structure_function_model import StructureFunctionModel

nucleon_mass = constants.nucleon_mass      # 0.938272 (radcon.inc): F1F2new, kinematics
nucleon_mass2 = constants.nucleon_mass2
_LOG10 = _log(10.0)

# ---- constants of newSFs.f, Yoni.f, DSFs.f and sek_me.f [Fortran value or name].  Some
# ---- masses differ from radcon.inc and from each other: kept, see defect B54.
MODEL_NUCLEON_MASS = 0.939          # [0.939] A1new, G1G2DIS, G1G2new, Yoni.f, DSFs.f [GeV]
SEKME_PROTON_MASS = 0.93827         # [0.93827] sek_me.f (defect B29) [GeV]
SEKME_TWO_PROTON_MASS = 1.87654     # [1.87654] 2 x 0.93827 as written in sek_me.f [GeV]
AMU_MEV = 931.5                     # [931.5] atomic mass unit, Van Orden model [MeV]
HE3_NEUTRON_POLARIZATION = 0.87     # [0.87] effective P_n in 3He: G1G2new, sek_me
HE3_PROTON_POLARIZATION = 0.027     # [0.027] |P_p| in 3He (enters with a minus sign)
HE3_ELASTIC_NEUTRON_POLARIZATION = 0.86     # [0.86] P_n in ELASnew (defect B51)
HE3_ELASTIC_PROTON_POLARIZATION = -0.028    # [-0.028] P_p in ELASnew (defects B51, B52)
DEUTERON_POLARIZATION_FACTOR = 0.925        # [0.925] 1 - 1.5 w_D, w_D = 0.05: G1G2new
DEUTERON_D_STATE_PROBABILITY = 0.05         # [0.05] w_D in sek_me
ASYM_TABLE_Q2_MIN = 0.0100786       # [0.0100786] lowest Q^2 of the resa?? tables [GeV^2]
R_TABLE_Q2_ORIGIN = 0.0084427       # [0.0084427] Q^2 origin of the resaR binning [GeV^2]
R_TABLE_Q2_FIRST = 0.01008          # [0.01008] first Q^2 node of the resaR table [GeV^2]
TABLE_BINS_PER_DECADE = 13.0        # [13.0] log10(Q^2) bins per decade of the tables
VAN_ORDEN_MU_P2 = 7.784             # [7.784] mu_p^2 in the Van Orden model
VAN_ORDEN_MU_N2 = 3.648             # [3.648] mu_n^2 in the Van Orden model
VAN_ORDEN_DIPOLE_MEV = 855.0        # [855.0] dipole mass of the Van Orden model [MeV]
STEIN_HBARC = .197328               # [.197328] hbar c in the Stein Pauli suppression [GeV fm]


# ---- building blocks written out several times in newSFs.f (same order of operations) ----
def _interpolate(t, iQ2, iW, w_lo, w_hi, q_lo, q_hi):
    """Bilinear interpolation in a (Q^2 bin, W bin) table column t[iq2][iw] [F1F2new, G1G2new]."""
    return (w_lo * q_lo * t[iQ2][iW] + w_hi * q_lo * t[iQ2][iW + 1]
            + w_lo * q_hi * t[iQ2 + 1][iW] + w_hi * q_hi * t[iQ2 + 1][iW + 1])


def _interpolate_top(t, iQ2, iW, w_lo, w_hi, q_lo, q_hi, above):
    """The same in the last Q^2 bin, where the upper neighbour is the DIS value ``above``."""
    return w_lo * q_lo * t[iQ2][iW] + w_hi * q_lo * t[iQ2][iW + 1] + q_hi * above


def _he3_asymmetry(A_n, A_p, F1n, F1p):
    """3He asymmetry from the nucleon ones: (P_n F1n A_n + 2 P_p F1p A_p)/(F1n + 2 F1p),
    P_n = 0.87, P_p = -0.027 [G1G2new]."""
    return (HE3_NEUTRON_POLARIZATION * A_n * F1n - 2.0 * HE3_PROTON_POLARIZATION * A_p * F1p) / (2.0 * F1p + F1n)


def _deuteron_asymmetry(A_p, A_n, F1p, F1n):
    """Deuteron asymmetry: 0.925 (F1p A_p + F1n A_n)/(F1p + F1n) [G1G2new]."""
    return DEUTERON_POLARIZATION_FACTOR * (F1p * A_p + F1n * A_n) / (F1p + F1n)


def _F1_from_F2(x, Q2, F2, R):
    """F1 = (1 + 4 M^2 x^2/Q^2) F2 / (2x (1 + R)) [F1F2new]."""
    return (4.0 * nucleon_mass * nucleon_mass * x * x / Q2 + 1.0) * F2 / 2.0 / x / (1 + R)


def _shift_R_by_error(sf_choice, R, dR):
    """SFchoice 13, 16, 19: R moved by its error, away from zero [F1F2new]."""
    if sf_choice in (13, 16, 19):
        return R + dR if R < dR else R - dR
    return R


def _elastic_G1(GE, GM, tau, M):
    """Elastic G1 of one nucleon (or nucleus) from G_E, G_M [ELASnew]."""
    return GM * (GE + tau * GM) / (M * (1.0 + tau))


def _elastic_G2(GE, GM, tau, M):
    """Elastic G2 of one nucleon (or nucleus) from G_E, G_M [ELASnew]."""
    return GM * (GE - GM) / (2.0 * M * (1.0 + tau))


def _new_table(n_q2=40, n_w=203):
    """Zero table addressed [iq2][iw] with Fortran 1-based indices."""
    return [[0.0] * (n_w + 1) for _ in range(n_q2 + 1)]


class _SmearingTables:
    """Melnitchouk/Kahn smearing functions f_ij(gamma, y) and derived bins (Yoni.f SAVEd arrays).

    The Fortran names f??in, f??sum, pol??sum are kept (they follow the files f??.ful);
    arrays are 1-based like the Fortran ones, addressed [i][j] with i = 1..21 (gamma bin)
    and j = 1..1000 (y bin).  f00: F2, f90/f99: F_L, f11/f12: g1, f21/f22: g2.
    """
    NG, NY, NB = 21, 1000, 19   # gamma bins, y bins (dy = 0.002), integration bins

    def __init__(self):
        NG, NY, NB = self.NG, self.NY, self.NB
        self.first_call = True

        def grid():
            return [[0.0] * (NY + 1) for _ in range(NG + 1)]

        def bins():
            return [[0.0] * (NB + 1) for _ in range(NG + 1)]
        for name in ("f00in", "f11in", "f12in", "f21in", "f22in", "f90in", "f99in",
                     "f00sum", "f11sum", "f12sum", "f21sum", "f22sum", "f90sum", "f99sum"):
            setattr(self, name, grid())
        # [sum, censum] cumulative f00 probability at the upper edge / centre of the 19 bins
        # (DATA sum: single-precision literals in a REAL*8 array; double here)
        self.bin_edge_cdf = [0.0, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.27, 0.35, 0.45, 0.55,
                             0.65, 0.73, 0.8, 0.85, 0.9, 0.93, 0.96, 0.98, 1.0]
        self.bin_center_cdf = [0.0] * (NB + 1)
        self.norm_f00 = [0.0] * (NG + 1)       # [tot]
        self.norm_f11 = [0.0] * (NG + 1)       # [totpol11]
        self.bin_centroid_y = bins()           # [centroid]
        self.bin_upper_y = bins()              # [upedge]
        for name in ("pol90sum", "pol99sum", "pol11sum", "pol12sum", "pol21sum", "pol22sum"):
            setattr(self, name, bins())
        self.y_elastic_table = [[0.0] * 32 for _ in range(41)]   # [yelvsx](Q2 bin, x bin)
        self.x_grid_y_elastic = [0.0] * 32                        # [xforyel]


class StructureFunctions2012(StructureFunctionModel):
    """The 2012 model set.

    Parameters
    ----------
    ctx : rcslacpol.context.Context
        shared run-time state (flags are read; polarized_g1g2() writes
        polarized_resonance_code = 1 and elastic_structure_functions() writes
        form_factor_model, as in the Fortran)
    data_dir : str
        directory with the data files (resaR_fit_final.dat, resa?? tables, f??.ful,
        yelas.dat, disa1?_fit_*.dat, F2ALLM07.inp?)
    """

    def __init__(self, ctx, data_dir="."):
        self.ctx = ctx
        self.data_dir = str(data_dir)
        self.christy_bosted = ChristyBosted09(STANDARD)        # F1F209.f
        self.christy_bosted_dr = ChristyBosted09(DR)           # f1f209_dr.f
        self.allm07 = Allm07(self.data_dir)
        self.smearing_log = None   # file-like: diagnostics the Fortran writes to Yoni.out / fort.66
        # unpolarized_F1F2 state
        self._resonance_R_loaded = False
        self._resonance_R_table = None   # ResR(40,203,2) as [j][iq2][iw], j = 1 dR, 2 R
        self.last_R = 0.0                # static local R of F1F2new (in/out argument of F1F2IN09)
        self._F1F2_memo = {}             # last results of unpolarized_F1F2 (see there)
        # polarized_g1g2 state
        self._resonance_asym_loaded = False
        self._res_A1p = self._res_A1n = self._res_A2p = self._res_A2n = None   # [col][iq2][iw]
        self.last_A1p = self.last_A2p = self.last_A1n = self.last_A2n = 0.0
        # dis_g1g2 state
        self.g2_integral = [0.0] * 1001   # I(1000) of G1G2DIS, 1-based
        # inelastic_structure_functions state (defect B27)
        self._suppress_resonances = False
        # dis_A1_fit state
        self._dis_A1p_fit_loaded = self._dis_A1n_fit_loaded = False
        self._A1p_par = [0.0] * 8
        self._A1n_par = [0.0] * 8
        self._A1p_err = [[0.0] * 8 for _ in range(8)]
        self._A1n_err = [[0.0] * 8 for _ in range(8)]
        # Van Orden model constants (set by van_orden_init) and its static locals.  Units MeV.
        self.van_orden = SimpleNamespace(option=0, Z=0., A=0., k_fermi=0., k_fermi3=0., alpha_over_pi=0.,
                                         target_mass_MeV=0., factor=0., N=0., proton_mass2=0.,
                                         target_mass_ZN_MeV=0., E_fermi=0., target_mass_over_4pi=0.,
                                         omega_min=0., omega_max=0., sin2_half_theta=0., tan2_half_theta=0.,
                                         mott_factor=0., Q2=0., R_L=0., R_T=0.)
        self._smearing = None

    def path(self, f):
        return os.path.join(self.data_dir, f) if self.data_dir else f

    # ------------------------------------------------------------------------------------
    # dis_A1 [A1new] (lines 10-56): DIS A1 from the Teama/Guler/Kuhn fit or +- its error
    # ------------------------------------------------------------------------------------
    def dis_A1(self, x, Q2, target, sigma_n_over_p):
        """Returns (sigma_n_over_p, A1); sigma_n_over_p is in/out (the fit sets it for '3')."""
        A1_model = self.ctx.flags.dis_A1_model_code
        A1 = 0.0
        if 4 <= A1_model <= 6 and x > 0.0:
            W2 = MODEL_NUCLEON_MASS * MODEL_NUCLEON_MASS + Q2 * (1.0 / x - 1.0)
            sigma_n_over_p, A1, A1_error = self.dis_A1_fit(W2, Q2, target, sigma_n_over_p)
            if A1_model == 5:
                A1 = A1 + A1_error
            if A1_model == 6:
                A1 = A1 - A1_error
        else:
            print("  \n ***** ERROR:  invalid value for parameter IA1 !\n  ")   # defect B07: at every call
        return sigma_n_over_p, A1

    # ------------------------------------------------------------------------------------
    # elastic_structure_functions [ELASnew] (lines 61-161)
    # ------------------------------------------------------------------------------------
    def elastic_structure_functions(self, form_factor_model, pauli_model, Q2, E_beam, target, tail_type, M,
                                    W1=0.0, W2=0.0, G1=0.0, G2=0.0):
        """W1, W2, G1, G2 of the elastic peak.

        tail_type 2: incoherent sum over the Z protons and N neutrons (quasi-elastic, or the
        free proton), Pauli-suppressed; the spin part uses the polarized nucleons only (3He:
        P_p = -0.028, P_n = 0.86 here).  tail_type 1: coherent nucleus (d, 3He).
        Returns (form_factor_model, W1, W2, G1, G2).
        """
        Z = N = 0.0
        if target == "NH3":
            Z = 1.0
        elif target in ("ND3", "LID"):
            Z, N = 1.0, 1.0
        elif target == "HE3":
            Z, N = 2.0, 1.0
        elif target == "NEU":
            Z, N = 0.0, 1.0
        tau = Q2 / (4.0 * M * M)
        sW1 = sW2 = 1.0
        if target == "ND3":
            sW1, sW2 = self.pauli_suppression(pauli_model, 2, Q2, E_beam)
        if target == "LID":
            sW1, sW2 = self.pauli_suppression(pauli_model, 2, Q2, E_beam)
        if target == "HE3":
            sW1, sW2 = self.pauli_suppression(pauli_model, 3, Q2, E_beam)

        if tail_type == 2:   # elastic proton or quasi-elastic
            form_factor_model = 22   # defect B04: input ignored and overwritten
            ff = nucleon_form_factors(form_factor_model, Q2)
            W1 = 2.0 * sW1 * M * tau * (ff.GMp * ff.GMp * Z + ff.GMn * ff.GMn * N)
            W2 = 2.0 * sW2 * M * (ff.GEp * ff.GEp * Z + ff.GEn * ff.GEn * N
                                  + tau * (ff.GMp * ff.GMp * Z + ff.GMn * ff.GMn * N)) / (1.0 + tau)
            form_factor_model = 21
            ff = nucleon_form_factors(form_factor_model, Q2)
            if target == "HE3":   # effective nucleon polarizations in 3He (B51)
                Z, N = HE3_ELASTIC_PROTON_POLARIZATION, HE3_ELASTIC_NEUTRON_POLARIZATION
            # form factors scaled by sqrt(|P| x suppression): the sign of a negative
            # polarization is lost here (defect B52)
            scale_p = sqrt((-Z if Z < 0 else Z) * sW2)
            scale_n = sqrt((-N if N < 0 else N) * sW2)
            GMp, GEp = ff.GMp * scale_p, ff.GEp * scale_p
            GMn, GEn = ff.GMn * scale_n, ff.GEn * scale_n
            G1 = _elastic_G1(GEp, GMp, tau, M) + _elastic_G1(GEn, GMn, tau, M)
            G2 = _elastic_G2(GEp, GMp, tau, M) + _elastic_G2(GEn, GMn, tau, M)

        if tail_type == 1:   # elastic nuclear (not proton)
            GE = GM = 0.0
            if target == "HE3":
                GE, GM = he3_form_factors(Q2)
            elif target in ("ND3", "LID"):
                GE, GM = deuteron_form_factors(Q2)
            W1 = 2.0 * M * tau * GM * GM
            W2 = 2.0 * M * (GE * GE + tau * GM * GM) / (1.0 + tau)
            G1 = _elastic_G1(GE, GM, tau, M)
            G2 = _elastic_G2(GE, GM, tau, M)
        return form_factor_model, W1, W2, G1, G2

    # ------------------------------------------------------------------------------------
    # unpolarized_F1F2 [F1F2new] (lines 321-568)
    # ------------------------------------------------------------------------------------
    def _load_resonance_R_table(self):
        tab = [_new_table(), _new_table(), _new_table()]
        reader = ListDirectedReader(self.path("resaR_fit_final.dat"))
        for _ in range(3840):
            row = reader.read(4)
            if row is None:
                raise RuntimeError("End of file reading " + reader.path)
            iQ2, iW = int(row[0]), int(row[1])
            if 1 <= iQ2 <= 40 and 108 <= iW <= 203:
                tab[1][iQ2][iW] = row[2]
                tab[2][iQ2][iW] = row[3]
        self._resonance_R_table = tab

    def unpolarized_F1F2(self, x, Q2, target, suppress=False):
        """[F1F2new] unpolarized F1, F2 per nucleus for target 'P', 'N', 'D', '3' at (x, Q2).

        Resonance region from Christy-Bosted (with the optional ad-hoc R table), DIS from
        ALLM07 + sigma_n/sigma_p + R1998, blended.  sigma_n_over_p (sigma_n/sigma_p of the DIS
        parametrization) is set only in the DIS (ALLM) branch, else 0.  suppress = True
        removes the resonance part.  Returns (F1, F2, sigma_n_over_p); on the early exits of
        the DIS branch the partial values are returned, as the Fortran leaves them.

        The result depends only on the arguments and on the model choice: the saved R
        (last_R) enters only F1F2IN09, which overwrites it on every path reached from here.
        polarized_g1g2() and inelastic_structure_functions() ask several times for the same
        point, so the last few results are kept and returned again (with the R they left in
        last_R): this saves time and changes no number.
        """
        memo = self._F1F2_memo
        key = (x, Q2, target, suppress, self.ctx.flags.unpolarized_sf_choice)
        r = memo.get(key)
        if r is not None:
            self.last_R = r[3]
            return r[0], r[1], r[2]
        F1, F2, sigma_n_over_p = self._unpolarized_F1F2(x, Q2, target, suppress)
        if x > 0.0 and Q2 > 0.0:   # positive arguments only: +0 and -0 would share a key
            if len(memo) >= 128:
                memo.clear()
            memo[key] = (F1, F2, sigma_n_over_p, self.last_R)
        return F1, F2, sigma_n_over_p

    def _unpolarized_F1F2(self, x, Q2, target, suppress):
        """The calculation of unpolarized_F1F2 (without the memory of the last results)."""
        sf_choice = self.ctx.flags.unpolarized_sf_choice
        F1 = F2 = 0.0
        sigma_n_over_p = 0.0
        if x <= 0.0:
            return F1, F2, sigma_n_over_p
        nu = Q2 / (2.0 * nucleon_mass * x)
        W2 = nucleon_mass2 + 2.0 * nucleon_mass * nu - Q2
        if W2 <= 0.0 or Q2 <= 0.0 or Q2 > 1.0e4:
            return F1, F2, sigma_n_over_p
        if not self._resonance_R_loaded:
            self._resonance_R_loaded = True
            self._load_resonance_R_table()
        if sf_choice < 11 or sf_choice > 19:   # defect B05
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

        do_resonance = Q2 < 10.0 and W2 < 9.0 and not suppress
        do_dis = (not do_resonance) or W2 > 6.0 or Q2 > 4.0
        R = self.last_R
        dR = 0.0
        F1_res = F2_res = 0.0

        if do_resonance:
            if W2 <= W2_MIN and A_nucleus < 1.5:
                return F1, F2, sigma_n_over_p
            cb = self.christy_bosted if sf_choice < 17 else self.christy_bosted_dr
            F1, F2, R = cb.inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, R)
            dR_default = 0.1 * fabs(R) + 0.02
            W = _sqrt(W2)
            iW = fint(W * 1.0e2 - 0.5)
            dR = dR_default
            if iW >= 107 and sf_choice < 14 and iW <= 202:   # ad-hoc R table (sf_choice 11-13)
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
                    dR = _interpolate(tdR, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi)
                    dR = 0.5 * fabs(R - dR) + 0.1 * fabs(R) + 0.02
            # label 444
            if R < 0.0:
                R = 0.0
            if R < 0.02 and R < Q2:   # minimum R to avoid A2(Soffer) = 0
                R = Q2 if Q2 < 0.02 else 0.02
            R = _shift_R_by_error(sf_choice, R, dR)
            F1 = _F1_from_F2(x, Q2, F2, R)
            if A_nucleus > 1.5:
                F1qe, F2qe = cb.quasielastic_F1F2(Z_nucleus, A_nucleus, Q2, W2)
                if F1qe > 0.0:
                    F1 = F1 + F1qe
                if F2qe > 0.0:
                    F2 = F2 + F2qe
            if sf_choice in (12, 15, 18):
                F1 = F1 * 1.03
                F2 = F2 * 1.03
            F1_res, F2_res = F1, F2
            self.last_R = R

        if do_dis:
            allm = self.allm07.evaluate(x, Q2, W2, 1)
            W2 = allm.W2   # SIGMATOT_PARAM overwrites its W2 argument (flag=1)
            F2 = allm.F2
            if W2 <= 1.4:
                # 1.155**0.25 and 1.40**0.25 (REAL*4 constant expressions in the Fortran)
                c1155 = 1.155 ** 0.25
                c140 = 1.40 ** 0.25
                F2 = F2 * (pow(W2, 0.25) - c1155) / (c140 - c1155)
                if F2 < 0.0:
                    F2 = 0.0
            if sf_choice in (12, 15, 18):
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
                x_linear = x_eff if self.ctx.fixes.b26_signp_xeff else x   # defect B26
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
            R = _shift_R_by_error(sf_choice, R, dR)
            self.last_R = R
            F1 = _F1_from_F2(x, Q2, F2, R)
            if do_resonance:
                blend_angle = 0.0
                if Q2 > 4.0:
                    blend_angle = (Q2 - 4.0) / 6.0
                if W2 > 6.0:
                    blend_angle = blend_angle + (1.0 - blend_angle) * (W2 - 6.0) / (9.0 - 6.0)
                blend_angle = blend_angle * 1.570796327   # pi/2
                s, c = sin(blend_angle), cos(blend_angle)
                F1 = F1 * (s * s) + F1_res * (c * c)
                F2 = F2 * (s * s) + F2_res * (c * c)
        return F1, F2, sigma_n_over_p

    # ------------------------------------------------------------------------------------
    # dis_g1g2 [G1G2DIS] (lines 572-750)
    # ------------------------------------------------------------------------------------
    def dis_g1g2(self, x, Q2, theta_deg, target, A1, A2):
        """g1, g2 in the DIS region from A1 and the g2 model selected by g2_model_code.

        A1 and A2 are in/out: A2 on input = A2 at W = 2 GeV, used as the boundary condition
        of the g2^WW integral (E143 tech. note 82, L. Stuart), solved on a log(x) grid from
        x_max (W = 2 GeV) down to x.  Returns (g1, g2, A1, A2, g1_over_F1, integral_at_x),
        with g1_over_F1 = g1/F1 and integral_at_x = I(x) of the g2^WW equation.
        """
        flags = self.ctx.flags
        g2_model = flags.g2_model_code
        M = MODEL_NUCLEON_MASS
        suppress = False
        integral = self.g2_integral
        g1 = g2 = g1_over_F1 = integral_at_x = 0.0
        sigma_n_over_p = 0.0
        # W = dsqrt(M**2 + Q2*(1/x-1)) is computed in the Fortran but never used.
        steps_per_unit_x = 20
        if not flags.internal_peaking or not flags.external_peaking:
            steps_per_unit_x = 10
        n_steps = max(2, fint((1.0 - x) * steps_per_unit_x))
        if Q2 < 10.0 and A2 != 0.0:
            x_max = Q2 / (4.0 - M * M + Q2)
        else:
            x_max = 1.0
        dlog_x = (_log(x_max) - _log(x)) / float(n_steps)
        j_last = n_steps + 1
        integral[j_last] = 0.0
        if A2 != 0.0 and x_max < 1.0:
            F1, F2, sigma_n_over_p = self.unpolarized_F1F2(x_max, Q2, target, suppress)
            tau = Q2 / 4.0 / (M * M) / (x_max * x_max)
            integral[j_last] = _sqrt(tau) * F1 * A2
        g2_bar = 0.0
        gamma2_over_x2 = 4.0 * M * M / Q2
        # g1 and g2^WW from A1 (differential equation), integration on a logarithmic grid
        if g2_model <= 3:
            for j in range(n_steps, 0, -1):
                x_j = x * math.exp((float(j) - 0.5) * dlog_x)
                gamma2 = gamma2_over_x2 * x_j * x_j
                tau = 1 / gamma2
                F1, F2, sigma_n_over_p = self.unpolarized_F1F2(x_j, Q2, target, suppress)
                sigma_n_over_p, A1 = self.dis_A1(x_j, Q2, target, sigma_n_over_p)
                if g2_model == 2 or g2_model == 3:
                    g2_bar = self.g2_twist3(x_j, Q2, target, g2_model - 1, g2_bar)
                d = dlog_x / (1.0 + tau)
                integral[j] = (integral[j_last] * (1.0 + 0.5 * d) + (g2_bar + tau * A1 * F1) * d) / (1.0 - 0.5 * d)
                j_last = j

        gamma2 = gamma2_over_x2 * x * x
        gamma = _sqrt(gamma2)
        F1, F2, sigma_n_over_p = self.unpolarized_F1F2(x, Q2, target, suppress)
        sigma_n_over_p, A1 = self.dis_A1(x, Q2, target, sigma_n_over_p)
        dR = r1998(x, Q2).dR   # used for DR only
        if x * F1 > 0.0:
            R = F2 / F1 / 2.0 / x * (1 + gamma2) - 1.0
        else:
            R = 0.0
        inv_F1 = 1.0 / F1 if F1 > 0.0 else 0.0

        if g2_model <= 3:
            integral_at_x = integral[1]
            if g2_model == 2 or g2_model == 3:
                g2_bar = self.g2_twist3(x, Q2, target, g2_model - 1, g2_bar)
                integral[1] = integral[1] + g2_bar
            g1 = (A1 * F1 + gamma2 * integral[1]) / (1.0 + gamma2)
            g2 = -g1 + integral[1]
            g1_over_F1 = g1 * inv_F1
            A2 = gamma * inv_F1 * (g1 + g2)
        elif g2_model == 4:
            g2 = 0.0
            g1 = F1 * A1
            A2 = gamma * inv_F1 * (g1 + g2)
            g1_over_F1 = A1
            integral_at_x = 0.0
        elif g2_model == 5:
            A2 = 0.0
            g1 = F1 * A1 / (1.0 + gamma2)
            g2 = -g1
            g1_over_F1 = g1 * inv_F1
            integral_at_x = 0.0
        elif g2_model == 6:
            # defect B03: the Fortran multiplies the angle TH by 25.0 instead of RADCON
            if self.ctx.fixes.b03_ipol6_angle:
                arg = theta_deg * constants.deg_to_rad / 2.0
            else:
                arg = theta_deg * 25.0 / 2.0
            s = sin(arg)
            sin2_half_theta = s * s
            tan2_half_theta = sin2_half_theta / (1.0 - sin2_half_theta)
            Q = _sqrt(Q2)
            nu = Q2 / (2.0 * M * x)
            E_beam = 0.5 * (nu + _sqrt(nu * nu + Q2 / sin2_half_theta))
            E_prime = E_beam - nu
            epsilon = 1.0 / (1.0 + 2.0 * tan2_half_theta * (1.0 + nu * nu / Q2))
            eta = epsilon * Q / (E_beam - E_prime * epsilon)
            zeta = eta * (1.0 + epsilon) / (2.0 * epsilon)
            g1 = F1 * A1 * (1.0 + gamma * zeta) / (1.0 + gamma2)
            g2 = F1 * A1 * (zeta / gamma - 1.0) / (1.0 + gamma2)
            g1_over_F1 = g1 * inv_F1
            A2 = gamma * inv_F1 * (g1 + g2)
            integral_at_x = 0.0
        elif g2_model == 7:
            A2 = sqrt(0.5 * (A1 + 1.0) * R)   # Soffer limit
            g1_over_F1 = 1.0 / (1.0 + gamma2) * (A1 + gamma * A2)
            g1 = g1_over_F1 * F1
            g2 = F1 / (1.0 + gamma2) * (A2 / gamma - A1)
            integral_at_x = g1 + g2
        else:
            A1 = A2 = g1 = g2 = g1_over_F1 = integral_at_x = 0.0
        # At low Q2 < 0.5 A2 can get too big. Constrain.
        A2_limit = sqrt(R + dR)
        if fabs(A2) > A2_limit:
            if A2 > A2_limit:
                A2 = A2_limit
            if A2 < -A2_limit:
                A2 = -A2_limit
            g1 = F1 * (A1 + gamma * A2) / (1.0 + gamma2)
            g2 = F1 * (A2 / gamma - A1) / (1.0 + gamma2)
            g1_over_F1 = g1 * inv_F1
            integral_at_x = g2 + g1
        return g1, g2, A1, A2, g1_over_F1, integral_at_x

    # ------------------------------------------------------------------------------------
    # polarized_g1g2 [G1G2new] (lines 754-1056)
    # ------------------------------------------------------------------------------------
    def _load_resonance_asymmetry_tables(self):
        tables = []
        for name in ("resa1p_fit_final.dat", "resa1n_fit_final.dat", "resa2p_fit_final.dat", "resa2n_fit_final.dat"):
            tables.append(([None] + [_new_table() for _ in range(3)], ListDirectedReader(self.path(name))))
        for _ in range(3840):
            for tab, reader in tables:
                row = reader.read(5)
                if row is None:
                    raise RuntimeError("End of file reading " + reader.path)
                iQ2, iW = int(row[0]), int(row[1])
                if 1 <= iQ2 <= 40 and 108 <= iW <= 203:
                    for j in (1, 2, 3):
                        tab[j][iQ2][iW] = row[1 + j]
        (a1p, _), (a1n, _), (a2p, _), (a2n, _) = tables
        for i in range(1, 41):
            for j in (1, 2, 3):
                a1p[j][i][107] = 1.0
                a1n[j][i][107] = 1.0
                a2p[j][i][107] = 0.0
                a2n[j][i][107] = 0.0
        self._res_A1p, self._res_A1n, self._res_A2p, self._res_A2n = a1p, a1n, a2p, a2n

    def polarized_g1g2(self, x, Q2, theta_deg, target):
        """[G1G2new] g1, g2, A1, A2 everywhere: resonance tables on a (log Q2, W) grid for
        W < 2.005 GeV, dis_g1g2 above 2.035 GeV, linear blending in between.
        Returns (g1, g2, A1, A2)."""
        M = MODEL_NUCLEON_MASS
        proton, neutron = 'P', 'N'
        suppress = False
        F2 = F1p = F1n = dummy = 0.0
        flags = self.ctx.flags
        flags.polarized_resonance_code = 1   # "I dont know why I have to say this here explicitely"
        asym_choice = flags.resonance_asymmetry_choice
        A1 = A2 = g1 = g2 = 0.0
        if asym_choice < 11:   # defect B06
            return g1, g2, A1, A2
        if asym_choice < 14:
            column_A1, column_A2 = 14 - asym_choice, 3
        elif asym_choice <= 15:
            column_A1, column_A2 = 3, 16 - asym_choice
        else:
            return g1, g2, A1, A2
        if not self._resonance_asym_loaded and flags.polarized_resonance_code == 1:
            self._resonance_asym_loaded = True
            self._load_resonance_asymmetry_tables()
        tA1p = self._res_A1p[column_A1]
        tA1n = self._res_A1n[column_A1]
        tA2p = self._res_A2p[column_A2]
        tA2n = self._res_A2n[column_A2]

        W2 = M * M + Q2 * (1.0 / x - 1.0)
        W = sqrt(W2)
        iW = fint(W * 1.0e2 - 0.5)
        if iW < 107:
            A1 = 1.0
            return g1, g2, A1, A2
        frac_W_hi = W * 1.0e2 - 0.5 - iW
        frac_W_lo = 1.0 - frac_W_hi
        frac_Q2_hi = (_log(Q2 / ASYM_TABLE_Q2_MIN) / _LOG10) * TABLE_BINS_PER_DECADE
        below_Q2_grid = frac_Q2_hi < 0.0
        if below_Q2_grid:
            iQ2 = 1
            frac_Q2_hi = 0.0
            frac_Q2_lo = 1.0
        else:
            iQ2 = fint(frac_Q2_hi + 1)
            frac_Q2_hi = frac_Q2_hi - (iQ2 - 1.0)
            frac_Q2_lo = 1.0 - frac_Q2_hi
        if iQ2 > 40:
            g1, g2, A1, A2, _, _ = self.dis_g1g2(x, Q2, theta_deg, target, A1, A2)
            return g1, g2, A1, A2

        # Transition region W > 2.005 GeV: DIS values at the same kinematics.
        if iW > 199:
            iW_edge = 199
            w_lo = w_hi = 0.5
            if iQ2 > 39:
                A2 = 0.0
                A2p_edge = _interpolate_top(tA2p, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi, A2)
                A2n_edge = _interpolate_top(tA2n, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi, A2)
            else:
                A2p_edge = _interpolate(tA2p, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi)
                A2n_edge = _interpolate(tA2n, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi)
                if below_Q2_grid:
                    A2p_edge = A2p_edge * _sqrt(Q2 / ASYM_TABLE_Q2_MIN)
                    A2n_edge = A2n_edge * _sqrt(Q2 / ASYM_TABLE_Q2_MIN)
            x_max = Q2 / (4.0 - M * M + Q2)   # limit of W = 2
            F1p, F2, dummy = self.unpolarized_F1F2(x_max, Q2, proton, suppress)
            F1n, F2, dummy = self.unpolarized_F1F2(x_max, Q2, neutron, suppress)
            if target == 'P':
                A2 = A2p_edge
            elif target == 'N':
                A2 = A2n_edge
            elif target == '3':
                A2 = _he3_asymmetry(A2n_edge, A2p_edge, F1n, F1p)
            else:
                A2 = _deuteron_asymmetry(A2p_edge, A2n_edge, F1p, F1n)
            # A2 at W=2 is the boundary condition of the g2^WW integral in dis_g1g2
            g1, g2, self.last_A1p, self.last_A2p, _, dummy = self.dis_g1g2(x, Q2, theta_deg, proton,
                                                                           self.last_A1p, A2p_edge)
            g1, g2, self.last_A1n, self.last_A2n, _, dummy = self.dis_g1g2(x, Q2, theta_deg, neutron,
                                                                           self.last_A1n, A2n_edge)

        F1p, F2, dummy = self.unpolarized_F1F2(x, Q2, proton, suppress)
        F1n, F2, dummy = self.unpolarized_F1F2(x, Q2, neutron, suppress)
        A1p, A2p, A1n, A2n = self.last_A1p, self.last_A2p, self.last_A1n, self.last_A2n

        if iW > 202:   # pure DIS
            if target == 'P':
                A2, A1 = A2p, A1p
            elif target == 'N':
                A2, A1 = A2n, A1n
            elif target == '3':
                A2 = _he3_asymmetry(A2n, A2p, F1n, F1p)
                A1 = _he3_asymmetry(A1n, A1p, F1n, F1p)
            else:
                A2 = _deuteron_asymmetry(A2p, A2n, F1p, F1n)
                A1 = _deuteron_asymmetry(A1p, A1n, F1p, F1n)
            g1, g2 = self._g1g2_from_asymmetries(x, Q2, target, A1, A2)
            return g1, g2, A1, A2

        A2 = 0.0
        if iQ2 > 39:
            g1, g2, A1, A2, _, dummy = self.dis_g1g2(x, Q2, theta_deg, proton, A1, A2)
            A1p_res = _interpolate_top(tA1p, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A1)
            A2p_res = _interpolate_top(tA2p, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A2)
            A2 = 0.0
            g1, g2, A1, A2, _, dummy = self.dis_g1g2(x, Q2, theta_deg, neutron, A1, A2)
            A1n_res = _interpolate_top(tA1n, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A1)
            A2n_res = _interpolate_top(tA2n, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A2)
        else:
            A1p_res = _interpolate(tA1p, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi)
            A2p_res = _interpolate(tA2p, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi)
            A1n_res = _interpolate(tA1n, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi)
            A2n_res = _interpolate(tA2n, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi)
        if below_Q2_grid:
            A2p_res = A2p_res * _sqrt(Q2 / ASYM_TABLE_Q2_MIN)
            if self.ctx.fixes.b02_a2n_lowq2_scaling:
                A2n_res = A2n_res * _sqrt(Q2 / ASYM_TABLE_Q2_MIN)
            else:
                A2p_res = A2p_res * _sqrt(Q2 / ASYM_TABLE_Q2_MIN)   # defect B02

        if iW > 199:   # linear blending RR -> DIS over 2.005 < W < 2.035
            w_hi = (W - 2.005) / 0.030
            if w_hi > 1.0:
                w_hi = 1.0
            if w_hi < 0.0:
                w_hi = 0.0
            w_lo = 1.0 - w_hi
            A1p = w_lo * A1p_res + w_hi * A1p
            A1n = w_lo * A1n_res + w_hi * A1n
            A2p = w_lo * A2p_res + w_hi * A2p
            A2n = w_lo * A2n_res + w_hi * A2n
        else:
            A1p, A1n, A2p, A2n = A1p_res, A1n_res, A2p_res, A2n_res
        self.last_A1p, self.last_A2p, self.last_A1n, self.last_A2n = A1p, A2p, A1n, A2n

        if target == 'P':
            A2, A1 = A2p, A1p
        elif target == 'N':
            A2, A1 = A2n, A1n
        elif target == '3':
            if self.ctx.fixes.b18_he3_rr_weighting:
                # A(3He) = (P_n F1n A_n + 2 P_p F1p A_p)/(F1n + 2 F1p), P_n = 0.87, P_p = -0.027.
                # Below the pion threshold F1p = F1n = 0 (then g1 = g2 = 0): avoid 0/0.
                weight_sum = 2.0 * F1p + F1n
                if weight_sum > 0.0:
                    A2 = _he3_asymmetry(A2n, A2p, F1n, F1p)
                    A1 = _he3_asymmetry(A1n, A1p, F1n, F1p)
                else:
                    A2 = A1 = 0.0
            else:   # defect B18: `dummy` = whatever the last call left there instead of F1n/F1p
                Pn, Pp = HE3_NEUTRON_POLARIZATION, HE3_PROTON_POLARIZATION
                A2 = (Pn * A2n * dummy - 2.0 * Pp * A2p) / (2.0 + dummy)
                A1 = (Pn * A1n * dummy - 2.0 * Pp * A1p) / (2.0 + dummy)
        else:
            A2 = _deuteron_asymmetry(A2p, A2n, F1p, F1n)
            A1 = _deuteron_asymmetry(A1p, A1n, F1p, F1n)
        g1, g2 = self._g1g2_from_asymmetries(x, Q2, target, A1, A2)
        return g1, g2, A1, A2

    def _g1g2_from_asymmetries(self, x, Q2, target, A1, A2):
        """g1 = F1 (A1 + gamma A2)/(1 + gamma^2), g2 = F1 (A2/gamma - A1)/(1 + gamma^2), with
        F1 of unpolarized_F1F2 at (x, Q2) [end of G1G2new].  Returns (g1, g2)."""
        nu = Q2 / (2.0 * MODEL_NUCLEON_MASS * x)
        gamma2 = Q2 / (nu * nu)
        gamma = _sqrt(gamma2)
        one_plus_gamma2 = 1.0 + gamma2
        F1, F2, dummy = self.unpolarized_F1F2(x, Q2, target, False)
        g1 = F1 * (A1 + gamma * A2) / one_plus_gamma2
        g2 = F1 * (A2 / gamma - A1) / one_plus_gamma2
        return g1, g2

    # ------------------------------------------------------------------------------------
    # g2_twist3 [G2TW3new] (lines 1061-1093)
    # ------------------------------------------------------------------------------------
    @staticmethod
    def g2_twist3(x, Q2, target, variant, g2_bar):
        """Twist-3 part g2_bar of g2: variant 1, 2 fits to E155x data (2: times sqrt(3/Q2));
        variant 3 alternative form.  g2_bar is returned unchanged if no branch applies."""
        if variant <= 2:   # fits to E155x data
            c3 = ipow3(1.0 - x)
            if target == 'P':
                g2_bar = 0.137 * log(4.582 * x) * c3
            if target == 'D':
                g2_bar = 0.0943 * log(6.827 * x) * c3
            if target in ('N', '3'):
                g2_bar = 0.0943 * log(6.827 * x) * c3 - 0.137 * log(4.582 * x) * c3
            if variant == 2:
                g2_bar = g2_bar * _sqrt(3.0 / Q2)
        elif variant == 3:
            if target == 'P':
                g2_bar = ipow3(1.0 - x) * pow(x, 1.037) * (-0.682 + 3.510 * x - 4.089 * (x * x))
            if target == 'D':
                g2_bar = ipow3(1.0 - x) * pow(x, 2.779) * (-21.726 + 88.233 * x - 82.085 * (x * x))
        return g2_bar

    # ------------------------------------------------------------------------------------
    # inelastic_structure_functions [INELnew] (lines 1097-1170)
    # ------------------------------------------------------------------------------------
    def inelastic_structure_functions(self, E_beam, E_prime, theta_deg, target):
        """The K&S W1, W2, G1, G2 from F1, F2 (unpolarized_F1F2 or the deuteron smearing)
        and g1, g2 (polarized_g1g2).  The proton returns zero below W^2 = 1.15 GeV^2."""
        flags = self.ctx.flags
        W1 = W2 = G1 = G2 = 0.0
        s = sin(theta_deg * constants.deg_to_rad / 2.0)
        sin2_half_theta = s * s
        Q2 = 4.0 * E_beam * E_prime * sin2_half_theta
        nu = E_beam - E_prime
        x = Q2 / (2.0 * nucleon_mass * nu)
        W_squared = nucleon_mass2 + 2.0 * nucleon_mass * nu - Q2
        if W_squared < 1.15 and target == 'P':
            return W1, W2, G1, G2
        F1 = F2 = g1 = g2 = 0.0
        have_deuteron = False
        if not (flags.do_polarized and not flags.do_unpolarized):
            self._suppress_resonances = bool(flags.suppress_resonances)
            if target != 'D':
                F1, F2, _ = self.unpolarized_F1F2(x, Q2, target, self._suppress_resonances)
            else:
                F1, F2, _, g1, g2, _, _ = self.deuteron_structure_functions(x, Q2, 2, self._suppress_resonances)
                have_deuteron = True
            W1 = F1 / nucleon_mass
            W2 = F2 / nu
        if flags.do_polarized:
            if target != 'D':
                g1, g2, _, _ = self.polarized_g1g2(x, Q2, theta_deg, target)
            elif not have_deuteron:   # the Fortran calls DSFs again with identical arguments; DSFs is pure
                F1, F2, _, g1, g2, _, _ = self.deuteron_structure_functions(x, Q2, 2, self._suppress_resonances)
            G1 = g1 / (nucleon_mass * nucleon_mass * nu)
            G2 = g2 / (nucleon_mass * nu * nu)
        return W1, W2, G1, G2

    # ------------------------------------------------------------------------------------
    # pauli_suppression [PAULI_SUPPnew] (lines 1234-1296)
    # ------------------------------------------------------------------------------------
    def pauli_suppression(self, pauli_model, A, Q2, E_beam):
        """Suppression factors of the quasi-elastic W1 and W2 for a nucleus of mass number A:
        1 Stein et al., 2 Tsai RMP 46 (1974) Eq. B54, 3 De Forest-Walecka, 4 Van Orden
        Fermi gas.  Returns (suppression_W1, suppression_W2)."""
        k_fermi = self.ctx.run_constants.fermi_momentum
        sW1 = sW2 = 1.0
        if pauli_model == 1:   # Stein
            form_factor = 0.0
            if A == 2 and Q2 <= 8.:
                q_fm = _sqrt(Q2 / (STEIN_HBARC * STEIN_HBARC))
                form_factor = 1.58 / q_fm * (atan(q_fm / 0.93) - 2.0 * atan(q_fm / 3.19) + atan(q_fm / 5.45))
                if form_factor <= 0.:
                    form_factor = 0.0
            if A == 3:
                GE, GM = he3_form_factors(Q2)
                tau = Q2 / (4.0 * (constants.he3_mass * constants.he3_mass))
                W1 = tau * (GM * GM)
                W2 = (GE * GE + W1) / (1.0 + tau)
                form_factor = sqrt(W2) / 2.0   # iZ of 3He
            sW2 = 1.0 - form_factor * form_factor
        elif pauli_model == 2:   # Tsai, RMP 46, 816 (1974) eq. B54
            tau = Q2 / (4.0 * (nucleon_mass * nucleon_mass))
            q = _sqrt(Q2 * tau + Q2)
            if q < 2.0 * k_fermi:
                q_over_kf = q / k_fermi
                sW2 = 3.0 * q * (1.0 - 0.08333 * (q_over_kf * q_over_kf)) / (4.0 * k_fermi)
                sW1 = sW2
        elif pauli_model == 3:   # De Forest and Walecka, Adv. Phys. 15, 1 (1966)
            q = _sqrt(Q2) / k_fermi
            if q < 2.0:
                sW2 = 0.75 * q - q * q * q / 16.0
                sW1 = sW2
        elif pauli_model == 4:   # Van Orden
            sW2 = self.van_orden_suppression(Q2, E_beam)
            sW1 = sW2
        return sW1, sW2

    # ------------------------------------------------------------------------------------
    # van_orden_suppression [Q_E_VANORDENnew] + van_orden_init [ENTRY Q_E_VANORDEN_INITnew]
    # (lines 1300-1441): Fermi-gas quasi-elastic response integrated over the energy
    # transfer omega and divided by the free elastic cross section.  Internal units MeV.
    # ------------------------------------------------------------------------------------
    def van_orden_init(self, Z, A, k_fermi_GeV, option):
        vo = self.van_orden
        vo.Z = Z
        vo.A = A
        vo.k_fermi = 1000.0 * k_fermi_GeV
        vo.k_fermi3 = ipow3(vo.k_fermi)
        vo.option = option
        vo.alpha_over_pi = constants.alpha / constants.pi
        vo.target_mass_MeV = vo.A * AMU_MEV
        vo.factor = 4.0 * constants.pi / vo.target_mass_MeV * 1.0e33
        vo.N = vo.A - vo.Z
        proton_mass_MeV = nucleon_mass * 1000.0
        vo.proton_mass2 = proton_mass_MeV * proton_mass_MeV
        vo.target_mass_ZN_MeV = AMU_MEV * (vo.Z + vo.N)
        vo.E_fermi = _sqrt(vo.k_fermi * vo.k_fermi + vo.proton_mass2)
        vo.target_mass_over_4pi = vo.target_mass_ZN_MeV / 4.0 / constants.pi

    def van_orden_suppression(self, Q2_elastic_GeV2, E_beam_GeV):
        """[Q_E_VANORDENnew] Van Orden Fermi-gas suppression (slow numerical integration)."""
        vo = self.van_orden
        mu_p2, mu_n2 = VAN_ORDEN_MU_P2, VAN_ORDEN_MU_N2
        binding_energy, omega_step = 1.0, 2.0   # [MeV]

        def dipole2(Q2_MeV2):
            """Squared dipole form factor G_D^2 = (1 + Q^2/0.855^2)^-4, Q^2 in MeV^2."""
            d = 1.0 + Q2_MeV2 / (VAN_ORDEN_DIPOLE_MEV * VAN_ORDEN_DIPOLE_MEV)
            return 1.0 / ipow4(d)
        E_beam_MeV = 1000.0 * E_beam_GeV
        Q2_elastic = 1.0e6 * Q2_elastic_GeV2
        proton_mass_MeV = nucleon_mass * 1000.0
        proton_mass2, k_fermi, k_fermi3, E_fermi, Z, N = (vo.proton_mass2, vo.k_fermi, vo.k_fermi3, vo.E_fermi,
                                                          vo.Z, vo.N)
        integral = 0.0
        if vo.option == 1:
            while True:
                E_prime_elastic = E_beam_MeV - Q2_elastic / (2.0 * proton_mass_MeV)
                if E_prime_elastic > 0:
                    break
                E_beam_MeV = E_beam_MeV + 5.0
            vo.sin2_half_theta = Q2_elastic / (4.0 * E_beam_MeV * E_prime_elastic)
            theta = 2.0 * asin(_sqrt(vo.sin2_half_theta))
            c = cos(theta / 2.0)
            mott = (constants.alpha * constants.alpha * (c * c) / 4.0 / vo.sin2_half_theta / vo.sin2_half_theta
                    * constants.hbarc2 * 1.0e-24)
            vo.mott_factor = mott / (E_beam_MeV * E_beam_MeV)
            t = tan(theta / 2.0)
            vo.tan2_half_theta = t * t
            q_elastic = _sqrt(Q2_elastic * Q2_elastic / (4.0 * proton_mass2) + Q2_elastic)
            if q_elastic > 2.0 * k_fermi:
                return 1.0
            vo.omega_min = max(E_beam_MeV - (E_prime_elastic + 2.0 * k_fermi), 2.0)
            vo.omega_max = max(E_beam_MeV - (E_prime_elastic - 2.0 * k_fermi), 0.0)
        vo.R_L = 0.0
        vo.R_T = 0.0
        ratio = 1.0
        omega = vo.omega_min
        i_first = fint(vo.omega_min / omega_step)
        i_last = fint(vo.omega_max / omega_step)
        for _ in range(i_first, i_last + 1):
            omega_bar = omega - binding_energy
            if not (omega_bar <= 0.):
                if vo.option == 1:
                    vo.Q2 = 4.0 * E_beam_MeV * (E_beam_MeV - omega) * vo.sin2_half_theta
                Q2 = vo.Q2
                omega2 = omega * omega
                q_vec2 = Q2 + omega2
                q_vec = _sqrt(q_vec2)
                Q2_bar = q_vec2 - omega_bar * omega_bar
                E_min = _sqrt(q_vec2 * proton_mass2 / Q2_bar + q_vec2 / 4.0) - omega_bar / 2.0
                if E_fermi < E_min:   # GO TO 18
                    omega = omega + omega_step
                    continue
                ratio = Q2 / (Q2 + omega2)
                G_dipole2 = dipole2(Q2)
                tau_p = Q2 / (4.0 * proton_mass2)
                one_plus_tau_p = 1.0 + tau_p
                T1 = G_dipole2 * Q2 / 2.0 * (mu_p2 + N / Z * mu_n2)
                T2 = 2.0 * proton_mass2 * G_dipole2 * ((1.0 + mu_p2 * tau_p) / one_plus_tau_p
                                                       + N / Z * (0.0 + mu_n2 * tau_p) / one_plus_tau_p)
                E_max = E_fermi - omega_bar
                E_low = E_min
                if E_max > E_min:
                    E_low = E_max
                vo.R_L = (.75 * Z / (k_fermi3 * q_vec)) * (
                    T2 * ((ipow3(E_fermi) - ipow3(E_low)) / 3.0 + omega * (E_fermi * E_fermi - E_low * E_low) / 2.0
                          + omega2 * (E_fermi - E_low) / 4.0) / proton_mass2
                    - q_vec2 * T1 * (E_fermi - E_low) / Q2)
                vo.R_T = (.75 * Z / (k_fermi3 * q_vec)) * (
                    2.0 * T1 * (E_fermi - E_low)
                    + T2 * (Q2_bar * (ipow3(E_fermi) - ipow3(E_low)) / (3.0 * q_vec2)
                            + Q2_bar * omega_bar * (E_fermi * E_fermi - E_low * E_low) / (2.0 * q_vec2)
                            - (Q2_bar * Q2_bar / (4.0 * q_vec2) + proton_mass2) * (E_fermi - E_low)) / proton_mass2)
            # label 15
            S_L = vo.R_L * vo.target_mass_over_4pi
            S_T = vo.R_T * vo.target_mass_over_4pi
            response = ratio * ratio * S_L + (0.5 * ratio + vo.tan2_half_theta) * S_T
            sigma = vo.factor * vo.mott_factor * response
            if not (S_L == 0 and S_T == 0.):
                if vo.option == 1:
                    integral = integral + sigma * omega_step
            omega = omega + omega_step   # label 18
        G_dipole2 = dipole2(Q2_elastic)
        tau_p = Q2_elastic / (4.0 * proton_mass2)
        one_plus_tau_p = 1.0 + tau_p
        sigma_elastic = vo.mott_factor * G_dipole2 * 1.0e33 * (
            Z * ((1.0 + mu_p2 * tau_p) / one_plus_tau_p + 2.0 * vo.tan2_half_theta * mu_p2 * tau_p)
            + N * ((0.0 + mu_n2 * tau_p) / one_plus_tau_p + 2.0 * vo.tan2_half_theta * mu_n2 * tau_p))
        return integral / sigma_elastic

    # ====================================================================================
    # Deuteron model [DSFs.f, Yoni.f, S.E. Kuhn 2009]: "Implementation of Wally
    # Melnitchouk/Yoni Kahn smearing to calculate F2d and g1d" (Fortran comment).  Each
    # nucleon structure function is folded with a smearing function f(y, gamma) of the
    # light-cone momentum fraction y of the bound nucleon, tabulated in 21 bins of
    # gamma = sqrt(1 + 4 M^2 x^2/Q^2) and 1000 bins of y (files f00 for F2, f90/f99 for F_L,
    # f11/f12 for g1, f21/f22 for g2).  The inelastic part sums the nucleon structure
    # functions at x/y over 19 bins of the cumulative f00 distribution; the quasi-elastic
    # part uses the nucleon form factors at the elastic y(x, Q2) (table yelas.dat).
    # ====================================================================================
    def _log(self, text):
        if self.smearing_log is not None:
            self.smearing_log.write(text)

    def _load_smearing_tables(self):
        """[Yoni.f initialisation, lines 37-193]: read f??.ful and yelas.dat, build the
        cumulative distributions and the 19 y bins per gamma bin.  Returns False on error."""
        t = self._smearing
        NG, NY, NB = t.NG, t.NY, t.NB
        self._log(" Yoni first called!\n")   # goes to fort.66 in the Fortran
        t.first_call = False
        t.bin_center_cdf[1] = t.bin_edge_cdf[1] / 2.0
        for i in range(2, NB + 1):
            t.bin_center_cdf[i] = (t.bin_edge_cdf[i] + t.bin_edge_cdf[i - 1]) / 2.0
        readers = {k: ListDirectedReader(self.path(f"f{k}.ful")) for k in ("99", "90", "00", "11", "12", "21", "22")}
        in_yelas = ListDirectedReader(self.path("yelas.dat"))

        def fail():
            self._log(" Unexpected initialization error\n")
            return False

        def read_row(tag, tab, ig, j):
            v = readers[tag].read(3)
            if v is None:
                return False
            gamma, y = v[0], v[1]
            tab[ig][j] = v[2]
            if fabs(gamma * 10.0 - 9.0 - ig) > 0.01 or fabs(y * 5.0e2 - j) > 0.01:
                self._log(f" Wrong {tag} input: {ig} {gamma} {j} {y}\n")
            if y < 0.3 or (y / gamma) >= 1.5:
                tab[ig][j] = 0.0
            return True

        for ig in range(1, NG + 1):
            t.norm_f00[ig] = 0.0
            t.norm_f11[ig] = 0.0
            for j in range(1, NY + 1):
                if not read_row("99", t.f99in, ig, j):
                    return fail()
                if not read_row("90", t.f90in, ig, j):
                    return fail()
                if not read_row("00", t.f00in, ig, j):
                    return fail()
                t.norm_f00[ig] = t.norm_f00[ig] + t.f00in[ig][j] * 0.002
                if not read_row("11", t.f11in, ig, j):
                    return fail()
                t.norm_f11[ig] = t.norm_f11[ig] + t.f11in[ig][j] * 0.002
                if not read_row("12", t.f12in, ig, j):
                    return fail()
                if not read_row("21", t.f21in, ig, j):
                    return fail()
                if not read_row("22", t.f22in, ig, j):
                    return fail()
            self._log(f" Pol. Integral for I={ig} is {t.norm_f11[ig]}\n")
            n00 = t.norm_f00[ig]
            f00in, f90in, f99in, f11in, f12in, f21in, f22in = (t.f00in[ig], t.f90in[ig], t.f99in[ig], t.f11in[ig],
                                                               t.f12in[ig], t.f21in[ig], t.f22in[ig])
            f00s, f90s, f99s, f11s, f12s, f21s, f22s = (t.f00sum[ig], t.f90sum[ig], t.f99sum[ig], t.f11sum[ig],
                                                        t.f12sum[ig], t.f21sum[ig], t.f22sum[ig])
            f00s[1] = f00in[1] * 0.001 / n00
            f90s[1] = f90in[1] * 0.001
            f99s[1] = f99in[1] * 0.001
            f11s[1] = f11in[1] * 0.001
            f12s[1] = f12in[1] * 0.001
            f21s[1] = f21in[1] * 0.001
            f22s[1] = f22in[1] * 0.001
            fix_b25 = self.ctx.fixes.b25_yoni_f90sum
            for j in range(2, NY + 1):
                a = j - 1
                f00s[j] = f00s[a] + (f00in[a] + f00in[j]) * 0.001 / n00
                f99s[j] = f99s[a] + (f99in[a] + f99in[j]) * 0.001
                if fix_b25:
                    f90s[j] = f90s[a] + (f90in[a] + f90in[j]) * 0.001
                # else defect B25: the Fortran assigns this to f12sum(I,J), overwritten below,
                # so f90sum(I,J>=2) keeps its initial value 0.
                f11s[j] = f11s[a] + (f11in[a] + f11in[j]) * 0.001
                f12s[j] = f12s[a] + (f12in[a] + f12in[j]) * 0.001
                f21s[j] = f21s[a] + (f21in[a] + f21in[j]) * 0.001
                f22s[j] = f22s[a] + (f22in[a] + f22in[j]) * 0.001
        # defect B24: the Fortran closes units 2,3,4,5,7,8,9 here and unit 10 below (test.out!)
        # instead of its own units 62-70.  Not reproduced.
        for ig in range(1, NG + 1):
            f00s = t.f00sum[ig]
            iy = 2
            for j in range(1, NB + 1):
                while t.bin_center_cdf[j] > f00s[iy]:
                    iy += 1
                    if iy > 999:
                        self._log(f"Cant find centroid {ig} {j} {iy}\n")
                        return False
                rupper = f00s[iy] - t.bin_center_cdf[j]
                rlower = t.bin_center_cdf[j] - f00s[iy - 1]
                t.bin_centroid_y[ig][j] = (float(iy - 1) * rlower + float(iy - 2) * rupper) * 0.002 / (rupper + rlower)
                if j < NB:
                    while t.bin_edge_cdf[j] > f00s[iy]:
                        iy += 1
                        if iy > 999:
                            self._log(f" Cant find up end! {ig} {j} {iy}\n")
                            return False
                    rupper = f00s[iy] - t.bin_edge_cdf[j]
                    rlower = t.bin_edge_cdf[j] - f00s[iy - 1]
                    den = rupper + rlower
                    t.bin_upper_y[ig][j] = (float(iy - 1) * rlower + float(iy - 2) * rupper) * 0.002 / den
                    for name in ("90", "99", "11", "12", "21", "22"):
                        s = getattr(t, f"f{name}sum")[ig]
                        getattr(t, f"pol{name}sum")[ig][j] = (s[iy] * rlower + s[iy - 1] * rupper) / den
                else:
                    t.bin_upper_y[ig][j] = 2.0
                    for name in ("90", "99", "11", "12", "21", "22"):
                        getattr(t, f"pol{name}sum")[ig][j] = getattr(t, f"f{name}sum")[ig][1000]
        row = in_yelas.read(31)
        if row is None:
            return fail()
        t.x_grid_y_elastic[1:32] = row
        for j in range(1, 41):
            row = in_yelas.read(31)
            if row is None:
                return fail()
            t.y_elastic_table[j][1:32] = row
        return True

    def smeared_nucleon(self, x, Q2, nucleon, parts, suppress=False):
        """[Yoni, lines 1-352] one nucleon ('P' or 'N') in the deuteron, smeared with the
        Melnitchouk/Kahn functions: quasi-elastic part (parts <= 2) + inelastic part
        (parts >= 2); F1, R, A1, A2 from the smeared F2, F_L, g1, g2.
        Returns (F1, F2, R, g1, g2, A1, A2).

        On an initialisation error the Fortran returns at once (outputs not set) and never
        retries; this port raises RuntimeError instead (a broken data directory).
        """
        M = MODEL_NUCLEON_MASS
        if self._smearing is None:
            self._smearing = _SmearingTables()
        t = self._smearing
        if t.first_call and not self._load_smearing_tables():
            raise RuntimeError("initialisation of the deuteron smearing tables (Yoni) failed; "
                               "check f??.ful and yelas.dat in " + self.data_dir)
        F1 = F2 = FL = g1 = g2 = 0.0
        A1, A2, R = 1.0, 0.0, 0.0
        ix = fint(x / 0.002)
        if x <= 0.0 or ix > 999:
            return F1, F2, R, g1, g2, A1, A2
        tau = Q2 / 4.0 / M / M / x / x
        gamma = _sqrt(1.0 + 1 / tau)
        ig = fint((gamma - 0.85) * 10.0)
        if ig < 1:
            return F1, F2, R, g1, g2, A1, A2
        high_gamma = ig > 21
        if high_gamma:
            ig = 21
        iQ2 = fint(27 + 13.0 * (_log(Q2 / 0.91883882) / _LOG10))
        if iQ2 < 1:
            iQ2 = 1
        if iQ2 > 40:
            iQ2 = 40
        x_index = (x - 1.0 / 30.0) * 15.0 + 2.0
        ix_el = fint(x_index)
        if ix_el < 2:
            ix_el = 1
            x_index = x * 30.0 + 1.0
        elif ix_el > 30:
            ix_el = 30
            x_index = ix_el + 0.5
        rupper = x_index - ix_el
        rlower = 1.0 - rupper
        y_elastic = t.y_elastic_table[iQ2][ix_el] * rlower + t.y_elastic_table[iQ2][ix_el + 1] * rupper

        # ---- quasi-elastic part ----------------------------------------------------------
        while True:
            if parts > 2:
                break
            if y_elastic < 0.0001:
                break
            x_star_el = x / y_elastic
            if x_star_el < 0.01:
                break
            M_star2 = M * M + (1.0 - 1.0 / x_star_el) * Q2
            if M_star2 < 0.1:
                break
            tau_el = Q2 / 4.0 / M_star2 / x_star_el / x_star_el
            y_el_scaled = 0.0
            if high_gamma:
                y_el_scaled = (y_elastic - 1.0) * 3.0 / gamma + 1.0
                iy_el = fint(y_el_scaled / 0.002)
                rupper = (iy_el + 1) - y_el_scaled / 0.002
            else:
                iy_el = fint(y_elastic / 0.002)
                rupper = (iy_el + 1) - y_elastic / 0.002
            if iy_el < 1 or iy_el > 999:
                break
            rlower = 1.0 - rupper
            a, b = iy_el, iy_el + 1
            ff = nucleon_form_factors(22, Q2)
            f00, f99, f90 = t.f00in[ig], t.f99in[ig], t.f90in[ig]
            F2 = rupper * f00[a] + rlower * f00[b]
            FLloop = rupper * f99[a] + rlower * f99[b]
            F2loop = rupper * f90[a] + rlower * f90[b]
            if high_gamma:
                F2 = F2 * 3.0 / gamma
                FLloop = FLloop * 3.0 / gamma * y_elastic * y_elastic / y_el_scaled / y_el_scaled
                F2loop = F2loop * gamma / 3.0
            if nucleon == 'P':
                FL = y_elastic * (F2loop * (ff.GEp * ff.GEp + tau_el * ff.GMp * ff.GMp) / (1.0 + tau_el)
                                  + FLloop * ff.GEp * ff.GEp / tau_el)
                F2 = y_elastic * F2 * (ff.GEp * ff.GEp + tau_el * ff.GMp * ff.GMp) / (1.0 + tau_el)
            else:
                F2 = y_elastic * F2 * (ff.GEn * ff.GEn + tau_el * ff.GMn * ff.GMn) / (1.0 + tau_el)
                FL = y_elastic * (F2loop * (ff.GEn * ff.GEn + tau_el * ff.GMn * ff.GMn) / (1.0 + tau_el)
                                  + FLloop * ff.GEn * ff.GEn / tau_el)
            ff = nucleon_form_factors(21, Q2)
            if nucleon == 'P':
                GE, GM = ff.GEp, ff.GMp
            else:
                GE, GM = ff.GEn, ff.GMn
            G1loop = rupper * t.f11in[ig][a] + rlower * t.f11in[ig][b]
            G2loop = rupper * t.f12in[ig][a] + rlower * t.f12in[ig][b]
            if high_gamma:
                G1loop = G1loop * 3.0 / gamma
            g1 = 0.5 / x_star_el / (1.0 + tau_el) * (G1loop * (GE * GM + tau_el * GM * GM)
                                                     + G2loop * tau_el * (GE * GM - GM * GM))
            G1loop = rupper * t.f21in[ig][a] + rlower * t.f21in[ig][b]
            G2loop = rupper * t.f22in[ig][a] + rlower * t.f22in[ig][b]
            if high_gamma:
                G1loop = G1loop * 9.0 / gamma / gamma
                G2loop = G2loop * 3.0 / gamma
            g2 = 0.5 / x_star_el / (1.0 + tau_el) * (G1loop * (GE * GM + tau_el * GM * GM)
                                                     + G2loop * tau_el * (GE * GM - GM * GM))
            break

        # ---- inelastic part (label 1789) -------------------------------------------------
        if not (parts < 2 or high_gamma):
            xthr = Q2 / (1.07 * 1.07 - M * M + Q2)
            ythr = x / xthr
            cent = t.bin_centroid_y[ig]
            edge = t.bin_edge_cdf
            p90, p99, p11, p12, p21, p22 = (t.pol90sum[ig], t.pol99sum[ig], t.pol11sum[ig], t.pol12sum[ig],
                                            t.pol21sum[ig], t.pol22sum[ig])
            for ib in range(1, t.NB + 1):
                y = cent[ib]
                if y <= ythr:
                    continue
                xOVy = x / y
                if ib == 1:
                    dF00, dF90, dF99, dF11, dF12, dF21, dF22 = (edge[1], p90[1], p99[1], p11[1], p12[1],
                                                                p21[1], p22[1])
                else:
                    k = ib - 1
                    dF00 = edge[ib] - edge[k]
                    dF90 = p90[ib] - p90[k]
                    dF99 = p99[ib] - p99[k]
                    dF11 = p11[ib] - p11[k]
                    dF12 = p12[ib] - p12[k]
                    dF21 = p21[ib] - p21[k]
                    dF22 = p22[ib] - p22[k]
                F1loop, F2loop, _ = self.unpolarized_F1F2(xOVy, Q2, nucleon, suppress)
                theta_deg = 25.0   # arbitrary, not really needed
                G1loop, G2loop, _, _ = self.polarized_g1g2(xOVy, Q2, theta_deg, nucleon)
                FLloop = gamma * gamma * F2loop - 2.0 * xOVy * F1loop
                F2 = F2 + dF00 * F2loop
                FL = FL + dF90 * F2loop + dF99 * FLloop
                g1 = g1 + dF11 * G1loop / y + dF12 * G2loop / y
                g2 = g2 + dF21 * G1loop / y + dF22 * G2loop / y

        # label 451
        F1 = (gamma * gamma * F2 - FL) / 2.0 / x
        if F1 > 0.0 and x > 0.0 and Q2 > 0.0:
            R = FL / F1 / 2.0 / x
            A1 = (g1 - (gamma * gamma - 1.0) * g2) / F1
            A2 = _sqrt(gamma * gamma - 1.0) * (g1 + g2) / F1
        else:
            R = A1 = A2 = 0.0
        return F1, F2, R, g1, g2, A1, A2

    def deuteron_structure_functions(self, x, Q2, parts, suppress=False):
        """[DSFs] deuteron = smeared proton + smeared neutron (per nucleus).
        parts: <= 2 includes the quasi-elastic part, >= 2 the inelastic part (2 = both).
        Returns (F1, F2, R, g1, g2, A1, A2)."""
        F1p, F2p, R, g1p, g2p, A1, A2 = self.smeared_nucleon(x, Q2, 'P', parts, suppress)
        F1n, F2n, R, g1n, g2n, A1, A2 = self.smeared_nucleon(x, Q2, 'N', parts, suppress)
        F1 = F1p + F1n
        F2 = F2p + F2n
        g1 = g1p + g1n
        g2 = g2p + g2n
        if F1 > 0. and Q2 > 0.:
            # Q_over_nu holds gamma^2 = (Q/nu)^2 = 4 M^2 x^2/Q^2 first, then Q/nu
            Q_over_nu = 4.0 * MODEL_NUCLEON_MASS * MODEL_NUCLEON_MASS * x * x / Q2
            R = F2 / F1 / 2.0 / x * (1 + Q_over_nu) - 1.0
            A1 = (g1 - Q_over_nu * g2) / F1
            Q_over_nu = _sqrt(Q_over_nu)
            A2 = Q_over_nu * (g1 + g2) / F1
        else:
            A1 = A2 = R = 0.0
        return F1, F2, R, g1, g2, A1, A2

    # ====================================================================================
    # DIS A1 fit [sek_me.f]: "Millenium Edition" fit by D. Teama, N. Guler and S.E. Kuhn
    # (2006-2007) to ELSA photon, E143/E155, EMC/SMC, HERMES and EG1a/b data, with the error
    # estimated from the MINUIT error matrix (Fortran comments).
    # ====================================================================================
    def _load_dis_A1_fit(self, nucleon):
        """The Fortran reads the four files at the first call of SEK_ME and stops if one is
        incomplete.  Here each nucleon's files are read when its fit is first needed.  The
        archived neutron fit is incomplete (6 parameters instead of 7, defect B21).  For a
        proton target (NH3) the neutron fit is evaluated in the DIS region but never enters
        the result, so in that case an incomplete neutron file is replaced by NaN with a
        warning instead of stopping the run.  For every other target the run stops, as in
        the Fortran.  No number changes."""
        if nucleon == 'P':
            reader = ListDirectedReader(self.path("disa1p_fit_param.dat"))
            for n in range(1, 8):
                v = reader.read(1)
                if v is None:
                    raise RuntimeError("End of file reading " + reader.path + " (sek_me)")
                self._A1p_par[n] = v[0]
            reader = ListDirectedReader(self.path("disa1p_fit_error.dat"))
            for n in range(1, 8):
                v = reader.read(7)
                if v is None:
                    raise RuntimeError("End of file reading " + reader.path + " (sek_me)")
                self._A1p_err[n][1:8] = v
            return
        problem = ""
        reader = ListDirectedReader(self.path("disa1n_fit_param.dat"))
        for n in range(1, 8):
            v = reader.read(1)
            if v is None:
                problem = "End of file reading " + reader.path + " (the DIS A1 fit needs 7 parameters)"
                break
            self._A1n_par[n] = v[0]
        if not problem:
            reader = ListDirectedReader(self.path("disa1n_fit_error.dat"))
            for n in range(1, 8):
                v = reader.read(7)
                if v is None:
                    problem = "End of file reading " + reader.path + " (the DIS A1 fit needs a 7x7 error matrix)"
                    break
                self._A1n_err[n][1:8] = v
        if not problem:
            return
        if self.ctx.flags.target != "NH3":
            raise RuntimeError(problem + "; the neutron DIS A1 fit is required for this target "
                               "(data/README.md, defect B21)")
        nan = math.nan
        self._A1n_par = [nan] * 8
        self._A1n_err = [[nan] * 8 for _ in range(8)]
        sys.stderr.write(f" WARNING: {problem}.\n WARNING: neutron DIS A1 fit unavailable (defect B21); "
                         "it does not enter proton (NH3) results.\n")

    def dis_A1_fit(self, W2, Q2, target, sigma_n_over_p):
        """[sek_me] DIS A1 fit with its 1-sigma uncertainty, from W2 [GeV^2] and Q2:
        A1 = xi^(p1 + p2 atan(p3^2 Q2)) (1 + (p4 + p5 atan(p6^2 Q2)) sin(pi xi^p7)),
        xi = (Q2 + 0.2715)/(M (nu + sqrt(nu^2 + Q2))); parameters and error matrix from
        disa1{p,n}_fit_{param,error}.dat.  Deuteron = F1-weighted average times (1 - 1.5 w_D)
        with w_D = 0.05; 3He with effective polarizations 0.87, -0.027.
        Returns (sigma_n_over_p, A1, A1_error)."""
        pi_local = constants.pi   # 3.141592654 written out in sek_me
        d_state_factor = 1.0 - 1.5 * DEUTERON_D_STATE_PROBABILITY   # F1F2 puts F1d, F2d as per nucleUS!
        A1, A1_error = 0.0, 1.0
        photon_point_Q2 = 0.27150   # extrapolates smoothly to the photon point
        Mp = SEKME_PROTON_MASS   # differs from 0.939 of A1new (defect B29)
        nu = (W2 - Mp * Mp + Q2) / SEKME_TWO_PROTON_MASS
        if nu > 0.0 and Q2 >= 0.0:
            xi = (Q2 + photon_point_Q2) / Mp / (nu + _sqrt(nu * nu + Q2))
            x = Q2 / 2.0 / Mp / nu
        else:
            print(f" Bad nu, Wsq or Qsq! {nu:25.16E} {W2:25.16E} {Q2:25.16E}")
            return sigma_n_over_p, A1, A1_error

        def fit(par, err):
            a3 = atan(par[3] * par[3] * Q2)
            a6 = atan(par[6] * par[6] * Q2)
            exponent = par[1] + par[2] * a3
            amplitude = par[4] + par[5] * a6
            xi7 = pow(xi, par[7])
            sine_term = sin(pi_local * xi7)
            xie = pow(xi, exponent)
            value = xie * (1.0 + amplitude * sine_term)
            lxi = _log(xi)
            d = [0.0] * 8
            d[1] = lxi * value
            d[2] = d[1] * a3
            d[3] = d[1] * 2 * par[2] * par[3] * Q2 / (par[3] * par[3] * par[3] * par[3] * Q2 * Q2 + 1)
            d[4] = xie * sine_term
            d[5] = d[4] * a6
            d[6] = d[4] * 2 * par[5] * par[6] * Q2 / (par[6] * par[6] * par[6] * par[6] * Q2 * Q2 + 1)
            d[7] = pi_local * xi7 * cos(pi_local * xi7) * xie * amplitude * lxi
            variance = 0.0
            for j in range(1, 8):
                ej, dj = err[j], d[j]
                for k in range(1, 8):
                    variance = variance + ej[k] * dj * d[k]
            return value, variance

        # The Fortran keeps A1p, A1n, delA1p, delA1n as static locals.
        A1p = A1n = var_p = var_n = 0.0
        if target in ('P', 'D', '3'):
            if not self._dis_A1p_fit_loaded:
                self._load_dis_A1_fit('P')
                self._dis_A1p_fit_loaded = True
            A1p, var_p = fit(self._A1p_par, self._A1p_err)
        if target in ('N', 'D', '3'):
            if not self._dis_A1n_fit_loaded:
                self._load_dis_A1_fit('N')
                self._dis_A1n_fit_loaded = True
            A1n, var_n = fit(self._A1n_par, self._A1n_err)
        fixes = self.ctx.fixes
        if target == 'P':
            A1, A1_error = A1p, sqrt(var_p)
        elif target == 'N':
            A1, A1_error = A1n, sqrt(var_n)
        elif target == 'D':
            suppress = (nucleon_mass2 - Q2 + Q2 / x) < 4.0   # sek_me only called for DIS (0.938272^2 written out)
            F1p, _, _ = self.unpolarized_F1F2(x, Q2, 'P', suppress)
            F1n, _, _ = self.unpolarized_F1F2(x, Q2, 'N', suppress)
            if F1p == 0.0 and F1n == 0.0:
                A1 = 0.0
            else:
                A1 = d_state_factor * (F1p * A1p + F1n * A1n) / (F1p + F1n)
                if fixes.b22_b23_sekme_errors:
                    A1_error = d_state_factor / (F1p + F1n) * sqrt(F1p * F1p * var_p + F1n * F1n * var_n)
                else:   # defect B22: variances squared again
                    A1_error = d_state_factor / (F1p + F1n) * sqrt(F1p * F1p * var_p * var_p + F1n * F1n * var_n * var_n)
        elif target == '3':
            _, _, sigma_n_over_p = self.unpolarized_F1F2(x, Q2, '3', False)
            if fixes.b28_sekme_he3_signp:   # sigma_n/sigma_p from F1n/F1p (defect B28)
                F1p, _, _ = self.unpolarized_F1F2(x, Q2, 'P', False)
                F1n, _, _ = self.unpolarized_F1F2(x, Q2, 'N', False)
                sigma_n_over_p = F1n / F1p if F1p > 0.0 else 0.0
            Pn, Pp = HE3_NEUTRON_POLARIZATION, HE3_PROTON_POLARIZATION
            A1 = (Pn * A1n * sigma_n_over_p - 2.0 * Pp * A1p) / (sigma_n_over_p + 2.0)
            if fixes.b22_b23_sekme_errors:
                A1_error = sqrt(sq(Pn * sigma_n_over_p) * var_n + sq(2.0 * Pp) * var_p) / (sigma_n_over_p + 2.0)
            else:   # defect B23
                A1_error = Pn * var_n * sigma_n_over_p / (sigma_n_over_p + 2.0)
        else:
            print(f"%%%%%% illegal Target in SEK_ME: >{target}< !!!")
        return sigma_n_over_p, A1, A1_error
