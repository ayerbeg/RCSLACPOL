# internal_rc.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: sigmarNEW.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/rc/internal_rc.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Internal radiative correction to inclusive polarized and unpolarized lepton-nucleon
(nucleus) scattering, after Kukhto & Shumeiko, Nucl. Phys. B219, 412 (1983) ("K&S").
Port of sigmarNEW.f (L. Stuart 1993-97, 2012 version).

The internally radiated cross section at one point (E_s, E_p, theta) is::

    sigma_rad = sigma_Born (1 + delta_VR) + sigma_inelastic_tail
                + sigma_elastic_tail + sigma_quasielastic_tail

(or the multi-soft-photon form, K&S Eq. 39, with multi_soft_photons), with

* delta_VR: vertex correction, lepton and hadron vacuum polarization and the infrared-finite
  soft-photon part (K&S Eq. 33), :meth:`InternalRC.vertex_correction`;
* inelastic tail: hard photon emission with the hadronic final state of mass M_X^2 between
  the pion threshold and W^2; double integral over M_X^2 and t (K&S Eq. 14),
  :meth:`~InternalRC.inelastic_tail`, or single integral in the peaking approximation
  (K&S Eq. 27), :meth:`~InternalRC.inelastic_tail_peaking`;
* elastic tails: M_X = M (nucleus elastic, "tail 1") or M_X = nucleon mass (quasi-elastic,
  "tail 2"), single integral over t (K&S Eq. 19), :meth:`~InternalRC.elastic_tail`.

Polarized ("pol", the spin-dependent part, Delta sigma) and unpolarized ("unpol") parts are
computed separately.  Equation numbers are those quoted in the comments of the original code.

Notation (K&S): S = 2 k1.p1, X = 2 k2.p1, Y = Q^2, Sx = S - X, Sp = S + X, m = lepton mass,
M = target mass; t = momentum transfer to the hadronic system squared; the auxiliary
functions I, A, AA, ... of set_integration_variables() are those of the K&S appendix.  These
short names are kept on purpose so that the code can be compared with the paper.  4-vectors
are lists [0..4] (index 0 unused), component 4 = energy, metric (+,+,+,-) as in the Fortran
DOT, so dot4(q,q) = Q^2.

Fortran correspondence: SIGMAR = sigma_radiated, DELTAVR = vertex_correction, GETREADY =
set_kinematics, RR = radiative_kernel, SIG0 = born_cross_section, SIGRF/SIGRF_FAST =
inelastic_tail/inelastic_tail_peaking, SRFA/SRFP, RFA/RFP, RFPEAKA/RFPEAKP = integrands,
SIGRN = elastic_tail, RNA/RNP = its integrands, VARDEF = set_integration_variables.
COMMON blocks: /RADVARFIX2,3/ = PointKinematics, /RADVAR/ = IntegrationVariables,
/PRINPLOT/ = PointResults, /INFO/ = in_external_rc + slot, /TAIL/ = tail_type.

Faithful details: the integrands remember their last argument and value (Fortran SAVEd
locals) and return the stored value when called again with the same argument; this is
reproduced because it changes the numbers slightly.  The arithmetic is transcribed
operation by operation in the Fortran evaluation order.  Dead code not ported: the OLDR1R2
branch of RR (approximate formulas A.11-A.14 behind a DATA-initialised .FALSE.) and
commented-out ODEINT calls.

Python note: a division by zero raises ZeroDivisionError where the Fortran would continue
with Inf/NaN; none occurs for the validation inputs.
"""
import math

from .. import constants as C
from ..fmath import sqrt, log, pow, exp, div, sq
from ..numerics import adaptive_simpson

_sin, _cos = math.sin, math.cos
nucleon_mass = C.nucleon_mass

# ---- constants of sigmarNEW.f [Fortran value]
MX2_EDGE = 1.0e-8   # [1.D-8] the M_X^2 integrals stop this far below W^2 [GeV^2]
# Hadronic vacuum polarization (H. Burkhardt, TASSO note 192):
# delta_vac^had = -2 (A + B ln(1 + C Q^2)) / (alpha/pi), one (A, B, C) per Q^2 range.
HADRONIC_VP_Q2_LIMIT = (1.0, 64.0)   # range boundaries [GeV^2]
HADRONIC_VP = (
    (-1.345e-9, -2.302e-3, 4.091),        # Q^2 < 1 GeV^2 (C is a REAL*4 literal in the Fortran; double here)
    (-1.512e-3, -2.822e-3, 1.218),        # 1 <= Q^2 < 64 GeV^2 (C as above)
    (-1.1344e-3, -3.0680e-3, 9.9992e-1),  # Q^2 >= 64 GeV^2
)


def _W2_at_x_cut(Q2, x_cut):
    """W^2 at Bjorken x = x_cut for momentum transfer Q2 (nucleon mass)."""
    return nucleon_mass * nucleon_mass + (1.0 / x_cut - 1.0) * Q2


def _peaking_kinematics(kin, MX2, alpha_over_pi):
    """Kinematics of the peaking approximation at M_X^2 (RFPEAKA/RFPEAKP): nu = W^2 - M_X^2,
    nu1, incident (s) and scattered (p) lepton momentum fractions z1, z2 and the p-peak
    weight.  Returns (nu, nu1, z1, z2, weight_p)."""
    nu = kin.W2 - MX2
    nu1 = nu / (kin.S - kin.Y)
    nu2 = nu / (kin.X + kin.Y)
    z1 = 1.0 - nu1
    z2 = 1.0 + nu2
    weight_p = alpha_over_pi * (0.5 * (1.0 + 1.0 / (z2 * z2)) * kin.log_Q2_over_m2 - 1.0 / z2)
    return nu, nu1, z1, z2, weight_p


def _target_letter(target, prev):
    """One-letter target code passed to the structure-function model; keeps the previous
    value for an unknown target, as the SAVEd Fortran variable TGT."""
    if target == "NH3":
        prev = 'P'
    if target == "HE3":
        prev = '3'
    if target == "ND3":
        prev = 'D'
    if target == "LID":
        prev = 'D'
    if target == "NEU":
        prev = 'N'
    return prev


def dot4(v1, v2):
    """Scalar product with metric (+,+,+,-) of two 1-based 4-vectors (Fortran DOT)."""
    d = 0.0
    d = d + 1.0 * v1[1] * v2[1]
    d = d + 1.0 * v1[2] * v2[2]
    d = d + 1.0 * v1[3] * v2[3]
    d = d + -1.0 * v1[4] * v2[4]
    return d


def spence(x, pi2):
    """Dilogarithm Li_2(x) = -int_0^x ln(1-u)/u du by its power series for |x| < 1 and the
    inversion formula for |x| > 1 (Tsai SLAC-PUB-848 pp. 14-15); series stopped at a
    relative term size 1e-9.  pi2 = pi^2 as set by set_kinematics()."""
    if x == 1.0:
        return pi2 / 6.0
    if x == -1.0:
        return (-pi2) / 12.0
    Y = 0.0
    if math.fabs(x) < 1.0:
        Y = x
    if math.fabs(x) > 1.0:
        Y = 1.0 / x
    term = Y
    total = Y
    I = 2
    while math.fabs(term) > math.fabs(Y * 1.0e-9):
        term = term * Y * float((I - 1) * (I - 1)) / float(I * I)
        total = total + term
        I = I + 1
    if math.fabs(x) < 1.0:
        return total
    if x > 1.0:
        return (-0.5) * sq(log(math.fabs(x))) + pi2 / 3.0 - total
    if x < -1.0:
        return (-0.5) * sq(log(math.fabs(x))) - pi2 / 6.0 - total
    return 0.0


class PointKinematics:
    """Kinematics and invariants fixed for one point (Fortran /RADVARFIX2/, /RADVARFIX3/).
    Filled by the driver (beam, target, polarizations, x_cut) and by set_kinematics()."""

    def __init__(self):
        # --- set by the driver ---
        self.polarization_type = "    "   # [POLTYPE] 'LONG', 'TRAN' or 'ARBI'
        self.lepton = "    "              # [LEPTON] 'ELEC' or 'MUON'
        self.target = "   "               # [TARG] 'NH3', 'ND3', 'LID', 'HE3' or 'NEU'
        self.lepton_polarization = 0.0    # [PL] degree of longitudinal lepton polarization
        self.target_polarization = 0.0    # [PN] degree of target polarization
        self.x_cut = 0.0                  # [XCUT] with tails off: inelastic tail only above this x
        self.target_spin_theta = 0.0      # [TS_ALPHA] polar angle of the target spin [rad]
        self.target_spin_phi = 0.0        # [TS_BETA] azimuthal angle of the target spin [rad]
        self.scattering_phi = 0.0         # [SCAT_PHIR] azimuthal angle of the scattered lepton [rad]
        # --- the point ---
        self.E_beam = self.E_prime = self.theta_deg = self.theta_rad = 0.0   # [E, EP, THETAD, THETAR]
        # --- 4-vectors (lab frame, z = beam) [K1, K2, P1, XI, ETA, Q] ---
        self.k1 = [0.0] * 5
        self.k2 = [0.0] * 5
        self.p1 = [0.0] * 5
        self.xi = [0.0] * 5
        self.eta = [0.0] * 5
        self.q = [0.0] * 5
        # --- scalar products (Fortran xDOTy) ---
        self.q_dot_xi = self.q_dot_eta = self.xi_dot_eta = self.p1_dot_eta = self.p1_dot_xi = 0.0
        self.p1_dot_q = self.k1_dot_eta = self.k2_dot_eta = self.k2_dot_xi = 0.0
        # --- DIS variables [Q2, XS, YS, W2] ---
        self.Q2 = self.x_bjorken = self.y_bjorken = self.W2 = 0.0
        # --- K&S invariants (see the C++ header / Physics manual for definitions) ---
        self.S = self.X = self.Y = self.Sx = self.Sp = 0.0
        self.lambda_S = self.sqrt_lambda_S = self.lambda_X = self.sqrt_lambda_X = 0.0
        self.flux_factor = 0.0           # [NN] 2 alpha^2 / sqrt(lambda_S)
        self.lambda_m = self.sqrt_lambda_m = self.Y_m = self.L_m = self.L_m_tau = 0.0
        self.log_Q2_over_m2 = 0.0        # [LITLM]
        self.t_r = 0.0                   # [TR] (alpha/pi)(ln(Q^2/m^2) - 1)
        self.J0 = self.S_prime = self.X_prime = self.nu_max = 0.0
        self.lambda_S_prime = self.lambda_X_prime = self.sqrt_lambda_S_prime = self.sqrt_lambda_X_prime = 0.0
        self.L_S_prime = self.L_X_prime = 0.0
        self.lambda_Q = self.Delta = self.C1 = self.C2 = self.C1_hat = self.C2_hat = 0.0
        # --- Born cross section at the point (units of the integrals) [SIG0KIN, ..A, ..P] ---
        self.sigma_born = self.sigma_born_unpol = self.sigma_born_pol = 0.0


class IntegrationVariables:
    """Quantities depending on the integration variables t and M_X^2 (Fortran /RADVAR/).
    Index conventions follow the Fortran: I(-1:2) -> I[n+1]; A(2,6) -> A[n][k] (1-based);
    AA(0:2,3) -> AA[n][k] (n from 0)."""
    __slots__ = ("t", "MX2", "tt", "td", "u", "B_z", "C_z", "B_z_hat", "C_z_hat", "I", "I_hat", "A", "A_hat",
                 "AA", "AA_hat", "t_plus", "t_minus", "I_d", "A_d", "AA_d", "F_IR", "t_m", "Y_d", "A0", "A0_hat",
                 "A0_d")

    def __init__(self):
        self.t = self.MX2 = self.tt = self.td = self.u = 0.0
        self.B_z = self.C_z = self.B_z_hat = self.C_z_hat = 0.0
        self.I = [0.0] * 4
        self.I_hat = [0.0] * 4
        self.A = [[0.0] * 7 for _ in range(3)]
        self.A_hat = [[0.0] * 7 for _ in range(3)]
        self.AA = [[0.0] * 4 for _ in range(3)]
        self.AA_hat = [[0.0] * 4 for _ in range(3)]
        self.t_plus = self.t_minus = self.I_d = self.F_IR = self.t_m = self.Y_d = self.A0_d = 0.0
        self.A_d = [0.0] * 7
        self.AA_d = [0.0] * 7
        self.A0 = [0.0] * 3
        self.A0_hat = [0.0] * 3


_RESULT_COLUMNS = (
    "born_unpol", "born_pol",                                   # [SIGA, SIGP] Born
    "elastic_tail_unpol", "elastic_tail_pol",                   # [SIGELTAIL*] nucleus (or proton for NH3)
    "quasielastic_tail_unpol", "quasielastic_tail_pol",         # [SIGQTAIL*]
    "inelastic_tail_unpol", "inelastic_tail_pol",               # [SIGINTAIL*]
    "radiated_unpol", "radiated_pol",                           # [SIGRADA, SIGRADP]
    "radiated_unpol_no_tails",                                  # [SIGRADANOTAIL]
    "delta_vr",                                                 # [DVR] (fraction)
    "delta_internal_unpol", "delta_internal_pol",               # [DELTA_I, DELTP_I] %
    "delta_external_unpol", "delta_external_pol",               # [DELTA_E, DELTP_E] %
    "x", "y",                                                   # [X, Y]
    "asym_born",                                                # [A0]
    "asym_radiated_internal", "asym_radiated_external",         # [ARAD_I, ARAD_E]
    "ratio_born_over_radiated_internal", "ratio_born_over_radiated_external",   # [RAT1_I, RAT1_E]
    "tail_fraction_unpol", "tail_fraction_pol",                 # [RAT2, RAT3] %
    "asym_difference_internal", "asym_difference_external",     # [ADIFF_I, ADIFF_E] x 100
    "f_rc_internal", "A_rc_internal",                           # [FRC_I, ARC_I]
    "f_rc_external", "A_rc_external",                           # [FRC_E, ARC_E]
)


class PointResults:
    """Results per kinematic point (Fortran /PRINPLOT/), filled by sigma_radiated() and the
    target integration.  Columns are lists indexed by the point number 1..499; index 500 is
    scratch for the external-RC calls.  Cross sections in nb/(sr GeV), deltas in %.
    "unpol" = spin-averaged sigma, "pol" = spin-dependent part.  Column names: see
    ``PointResults.COLUMNS`` (Fortran names in the comments of the source)."""
    MAX_POINTS = 500
    COLUMNS = _RESULT_COLUMNS

    def __init__(self):
        for c in self.COLUMNS:
            setattr(self, c, [0.0] * (self.MAX_POINTS + 1))


class InternalRC:
    """Internal radiative correction at one kinematic point (see the module docstring).

    Parameters
    ----------
    ctx : Context
        shared run state (flags, constants: read and partly written)
    sf : StructureFunctionModel
        structure-function model giving W1, W2, G1, G2
    """

    def __init__(self, ctx, sf):
        self.ctx = ctx
        self.sf_model = sf
        self.point = PointKinematics()
        self.iv = IntegrationVariables()
        self.results = PointResults()
        self.in_external_rc = False    # [/INFO/ EXTERNAL] True while called from the external RC
        self.slot = 0                  # [/INFO/ NEXT] row of `results` written by sigma_radiated()
        # last argument and value of each integrand (Fortran SAVEd MX2LAST/TLAST, LASTRESULT)
        self._memo = {k: [0.0, 0.0] for k in ("srfa", "srfp", "rfa", "rfp", "peaka", "peakp", "rna", "rnp")}
        self.tail_type = 0             # [/TAIL/ ITL] tail being integrated by elastic_tail()
        # SAVEd locals of the Fortran whose old values can be used again (kept for fidelity)
        self._kernel_sf = [0.0, 0.0, 0.0, 0.0]   # W1, W2, G1, G2 of the last RR call
        self._kernel_letter = '\0'
        self._born_letter = '\0'
        self._peaking_saved_unpol = [0.0] * 6     # sig_s, sig_unpol_s, sig_pol_s, sig_p, sig_unpol_p, sig_pol_p
        self._peaking_saved_pol = [0.0] * 6
        self._last_result = 0.0                  # returned if neither do_polarized nor do_unpolarized
        self._vertex_constants_set = False
        self._cc = [0.0] * 6                     # cc1..cc5 of K&S Eq. 33 (1-based)

    # ------------------------------------------------------------------------------------
    # sigma_radiated (SIGMAR)
    # ------------------------------------------------------------------------------------
    def sigma_radiated(self, E_beam_in, E_prime_in, theta_deg_in):
        """Internally radiated cross section at (E_beam, E_prime, theta_deg) [nb/(sr GeV)]
        (Fortran SIGMAR).  Returns the polarized part if flags.do_polarized, the unpolarized
        part if flags.do_unpolarized (unpolarized wins if both).  Fills row ``slot`` of
        ``results`` (Born, tails, deltas, asymmetries).

        Steps: (1) elastic tail of the nucleus (not NH3); (2) kinematics for the nucleon,
        Born cross section, vertex correction; (3) proton-elastic (NH3) or quasi-elastic
        tail; (4) inelastic tail (exact or peaking); (5) conversion to nb/(sr GeV) and the
        combined quantities.
        """
        flags = self.ctx.flags
        kin = self.point
        res = self.results
        kin.E_beam = E_beam_in
        kin.E_prime = E_prime_in
        kin.theta_deg = theta_deg_in
        # The external RC needs one of pol/unpol at a time; with both requested only the
        # internal RC is done (Fortran comment).
        if self.in_external_rc and flags.do_polarized and flags.do_unpolarized:
            self.in_external_rc = False
        n = self.slot
        born_unpol = born_pol = 0.0
        el_unpol = el_pol = qe_unpol = qe_pol = in_unpol = in_pol = 0.0

        # (1) elastic tail of the nucleus (not for NH3: there the proton elastic tail is tail 2)
        if kin.target != "NH3":
            self.set_kinematics(1)
            if flags.tails_on:
                _, el_unpol, el_pol = self.elastic_tail(1)
        # (2) nucleon kinematics, Born cross section and vertex correction
        self.set_kinematics(2)
        res.x[n] = kin.x_bjorken
        res.y[n] = kin.y_bjorken
        # Below the pion threshold there is no Born DIS cross section and no inelastic tail
        # (S. Kuhn's change; not applied to ND3, see defects B30/B31).
        above_threshold = not (kin.W2 < self.ctx.run_constants.pion_threshold_MX2 and kin.target != "ND3")
        if above_threshold:
            _, born_unpol, born_pol = self.born_cross_section(kin.W2, 1.0, 1.0, born_unpol, born_pol)
        kin.sigma_born_unpol = born_unpol
        kin.sigma_born_pol = born_pol
        kin.sigma_born = kin.sigma_born_unpol + kin.sigma_born_pol
        delta_vr, delta_inf = self.vertex_correction()
        res.delta_vr[n] = delta_vr

        # (3) proton elastic tail (NH3) or quasi-elastic tail (3He, LiD, neutron; none for ND3)
        if kin.target == "NH3" and flags.tails_on:
            _, el_unpol, el_pol = self.elastic_tail(2)
        if kin.target != "NH3" and kin.target != "ND3" and flags.tails_on:
            _, qe_unpol, qe_pol = self.elastic_tail(2)

        # (4) inelastic tail.  Special case kept from the original: transverse target with
        # g2_model_code = 5 has no polarized inelastic tail (and no polarized Born for W^2 > 4.3).
        saved_do_polarized = flags.do_polarized
        if kin.polarization_type == "TRAN" and flags.g2_model_code == 5 and flags.do_polarized:
            flags.do_polarized = False
            if kin.W2 > 4.3:
                born_pol = 0.0
        if above_threshold:
            if flags.internal_peaking:
                _, in_unpol, in_pol = self.inelastic_tail_peaking()
            else:
                _, in_unpol, in_pol = self.inelastic_tail()
        flags.do_polarized = saved_do_polarized

        # (5) to nb/(sr GeV).  The K&S expressions used here equal d^2sigma/(dOmega dE') / E'
        # in GeV^-4; x hbar c^2 [GeV^2 ub] x 1000 [nb/ub].
        E_prime = kin.E_prime
        hb = C.hbarc2
        born_unpol = born_unpol * hb * E_prime * 1000.0
        born_pol = born_pol * hb * E_prime * 1000.0
        el_unpol = el_unpol * hb * E_prime * 1000.0
        el_pol = el_pol * hb * E_prime * 1000.0
        qe_unpol = qe_unpol * hb * E_prime * 1000.0
        qe_pol = qe_pol * hb * E_prime * 1000.0
        in_unpol = in_unpol * hb * E_prime * 1000.0
        in_pol = in_pol * hb * E_prime * 1000.0
        res.born_unpol[n], res.born_pol[n] = born_unpol, born_pol
        res.elastic_tail_unpol[n], res.elastic_tail_pol[n] = el_unpol, el_pol
        res.quasielastic_tail_unpol[n], res.quasielastic_tail_pol[n] = qe_unpol, qe_pol
        res.inelastic_tail_unpol[n], res.inelastic_tail_pol[n] = in_unpol, in_pol

        # radiated = Born (1 + delta_VR) + tails, or with exponentiation of the soft-photon part
        # (K&S Eq. 39): e^delta_inf [Born (1 + delta_VR - delta_inf) + inelastic tail] + elastic tails
        if flags.multi_soft_photons:
            e = exp(delta_inf)
            rad_pol = e * (born_pol * (1.0 + delta_vr - delta_inf) + in_pol) + el_pol + qe_pol
            rad_unpol = e * (born_unpol * (1.0 + delta_vr - delta_inf) + in_unpol) + el_unpol + qe_unpol
        else:
            rad_pol = born_pol * (1.0 + delta_vr) + in_pol + el_pol + qe_pol
            rad_unpol = born_unpol * (1.0 + delta_vr) + in_unpol + el_unpol + qe_unpol
        res.radiated_pol[n], res.radiated_unpol[n] = rad_pol, rad_unpol

        # derived quantities: deltas in %, Born and radiated asymmetries, tail fractions
        if born_pol != 0.0:
            res.delta_internal_pol[n] = (rad_pol / born_pol - 1.0) * 100.0
        if born_unpol != 0.0:
            res.delta_internal_unpol[n] = (rad_unpol / born_unpol - 1.0) * 100.0
        if born_unpol != 0.0:
            res.asym_born[n] = born_pol / born_unpol
        res.asym_radiated_internal[n] = div(rad_pol, rad_unpol)   # unguarded in the Fortran: Inf/NaN if pol-only
        if res.asym_radiated_internal[n] != 0.0:
            res.ratio_born_over_radiated_internal[n] = res.asym_born[n] / res.asym_radiated_internal[n]
        if born_unpol != 0.0:
            res.tail_fraction_unpol[n] = (el_unpol + qe_unpol) / born_unpol * 100.0
        if born_pol != 0.0:
            res.tail_fraction_pol[n] = (el_pol + qe_pol) / born_pol * 100.0
        # A_Born - A_rad (x 100) to first order in the radiative terms
        if not self.in_external_rc and born_unpol != 0.0:
            res.asym_difference_internal[n] = 100.0 * (
                born_pol * (in_unpol + el_unpol + qe_unpol) - born_unpol * (in_pol + el_pol + qe_pol)) / (
                born_unpol * born_unpol * (1.0 + delta_vr) + born_unpol * (in_unpol + el_unpol + qe_unpol))
        if flags.do_polarized:
            self._last_result = rad_pol
        if flags.do_unpolarized:
            self._last_result = rad_unpol
        return self._last_result

    # ------------------------------------------------------------------------------------
    # vertex_correction (DELTAVR): K&S Eq. 33
    # ------------------------------------------------------------------------------------
    def vertex_correction(self):
        """delta_VR (vertex, lepton and hadronic vacuum polarization, soft photons; K&S
        Eq. 33) and delta_inf = t_r ln(nu_max^2/(S' X')), its infrared part (exponentiated
        with multi_soft_photons).  Hadronic vacuum polarization: Burkhardt, TASSO note 192.
        Returns (delta_vr, delta_inf)."""
        run = self.ctx.run_constants
        kin = self.point
        cc = self._cc
        if not self._vertex_constants_set:
            self._vertex_constants_set = True
            cc[1] = 13.0 / 6.0
            cc[2] = 2.0 / 3.0
            cc[3] = 48.0 / 9.0
            cc[4] = 8.0 * run.tau_mass2 / 3.0
            cc[5] = run.pi_squared / 6.0
        # vacuum-polarisation loop of the *other* light lepton (the incident lepton's own loop
        # is in CC1*LITLM): mu loop for electrons, e loop for muons.
        other_lepton_mass2 = C.electron_mass2 if kin.lepton == "MUON" else run.muon_mass2
        if kin.Y < HADRONIC_VP_Q2_LIMIT[0]:
            hvp_a, hvp_b, hvp_c = HADRONIC_VP[0]
        elif kin.Y < HADRONIC_VP_Q2_LIMIT[1]:
            hvp_a, hvp_b, hvp_c = HADRONIC_VP[1]
        else:
            hvp_a, hvp_b, hvp_c = HADRONIC_VP[2]
        delta_vac_hadronic = ((-2.0) / run.alpha_over_pi) * (hvp_a + hvp_b * log(1.0 + hvp_c * kin.Y))
        delta_inf = kin.t_r * log((kin.nu_max * kin.nu_max) / (kin.S_prime * kin.X_prime))
        delta_vr = delta_inf + run.alpha_over_pi * (
            cc[1] * kin.log_Q2_over_m2 + cc[2] * log(kin.Y / other_lepton_mass2) - cc[3]
            + cc[2] * (kin.Y + 2.0 * run.tau_mass2) * kin.L_m_tau
            + cc[4] / kin.Y * (1.0 - 2.0 * run.tau_mass2 * kin.L_m_tau) + delta_vac_hadronic
            - 0.5 * sq(log(kin.S_prime / kin.X_prime))
            + spence((kin.S * kin.X - run.target_mass2 * kin.Y) / (kin.S_prime * kin.X_prime), run.pi_squared)
            - cc[5])
        return delta_vr, delta_inf

    # ------------------------------------------------------------------------------------
    # set_kinematics (GETREADY)
    # ------------------------------------------------------------------------------------
    def set_kinematics(self, tail):
        """Masses for the tail (1: nucleus mass for d, 3He; 2: nucleon), pion threshold,
        4-vectors in the lab and all invariants of PointKinematics.  Writes
        context.run_constants (target and lepton masses) as the Fortran /RADCONST/."""
        flags = self.ctx.flags
        run = self.ctx.run_constants
        kin = self.point
        flags.unpolarized_model_code = 12
        run.lepton_mass = C.muon_mass if kin.lepton == "MUON" else C.electron_mass   # else: electron
        # For d and 3He the effective pion threshold is lowered by Fermi smearing.
        if kin.target != "NH3":
            run.pion_threshold_MX2 = 1.1
        else:
            run.pion_threshold_MX2 = (C.pi0_mass + nucleon_mass) * (C.pi0_mass + nucleon_mass)
        if tail == 1:
            if kin.target == "ND3":
                run.target_mass = C.deuteron_mass
            if kin.target == "LID":
                run.target_mass = C.deuteron_mass
            if kin.target == "HE3":
                run.target_mass = C.he3_mass
            # NEU/NH3: M unchanged (defect B34)
        elif tail == 2:
            run.target_mass = nucleon_mass
        else:
            return
        run.alpha_over_pi = C.alpha / C.pi
        run.charge_u_squared = C.charge_u * C.charge_u
        run.charge_d_squared = C.charge_d * C.charge_d
        run.lepton_mass2 = run.lepton_mass * run.lepton_mass
        run.target_mass2 = run.target_mass * run.target_mass
        run.muon_mass2 = C.muon_mass * C.muon_mass
        run.tau_mass2 = C.tau_mass * C.tau_mass
        run.pi_squared = C.pi * C.pi
        kin.theta_rad = kin.theta_deg * C.deg_to_rad
        if kin.polarization_type in ("LONG", "long"):
            kin.scattering_phi = 90.0 * C.deg_to_rad
            kin.target_spin_phi = 90.0 * C.deg_to_rad
            kin.target_spin_theta = 0.0
        elif kin.polarization_type in ("TRAN", "tran"):
            kin.scattering_phi = 90.0 * C.deg_to_rad
            kin.target_spin_phi = 90.0 * C.deg_to_rad
            kin.target_spin_theta = 90.0 * C.deg_to_rad
        M, m, m2, M2 = run.target_mass, run.lepton_mass, run.lepton_mass2, run.target_mass2
        kin.k1[1:5] = [0.0, 0.0, kin.E_beam, kin.E_beam]
        kin.k2[1] = kin.E_prime * _sin(kin.theta_rad) * _cos(kin.scattering_phi)
        kin.k2[2] = kin.E_prime * _sin(kin.theta_rad) * _sin(kin.scattering_phi)
        kin.k2[3] = kin.E_prime * _cos(kin.theta_rad)
        kin.k2[4] = kin.E_prime
        kin.p1[1:5] = [0.0, 0.0, 0.0, M]
        kin.xi[1] = 0.0
        kin.xi[2] = 0.0
        kin.xi[3] = kin.lepton_polarization * kin.E_beam / m
        kin.xi[4] = kin.lepton_polarization * kin.E_beam / m
        kin.eta[1] = kin.target_polarization * _sin(kin.target_spin_theta) * _cos(kin.target_spin_phi)
        kin.eta[2] = kin.target_polarization * _sin(kin.target_spin_theta) * _sin(kin.target_spin_phi)
        kin.eta[3] = kin.target_polarization * _cos(kin.target_spin_theta)
        kin.eta[4] = 0.0
        for i in range(1, 5):
            kin.q[i] = kin.k1[i] - kin.k2[i]
        kin.q_dot_xi = dot4(kin.q, kin.xi)
        kin.q_dot_eta = dot4(kin.q, kin.eta)
        kin.xi_dot_eta = dot4(kin.xi, kin.eta)
        kin.p1_dot_xi = dot4(kin.p1, kin.xi)
        kin.p1_dot_q = dot4(kin.p1, kin.q)
        kin.k1_dot_eta = dot4(kin.k1, kin.eta)
        kin.k2_dot_eta = dot4(kin.k2, kin.eta)
        kin.k2_dot_xi = dot4(kin.k2, kin.xi)
        kin.S = -(2.0 * dot4(kin.p1, kin.k1))
        kin.X = -(2.0 * dot4(kin.p1, kin.k2))
        kin.Y = dot4(kin.q, kin.q)
        S, X, Y = kin.S, kin.X, kin.Y
        s = _sin(kin.theta_rad / 2.0)
        kin.Q2 = 4.0 * kin.E_beam * kin.E_prime * (s * s)
        kin.W2 = M2 + S - X - Y
        kin.x_bjorken = div(kin.Q2, S - X)   # NEU with M = 0: Inf/NaN as the Fortran
        kin.y_bjorken = (kin.E_beam - kin.E_prime) / kin.E_beam
        kin.Sx = S - X
        kin.Sp = S + X
        kin.lambda_S = S * S - 4.0 * m2 * M2
        kin.sqrt_lambda_S = sqrt(kin.lambda_S)
        kin.lambda_X = X * X + 4.0 * m2 * M2
        kin.sqrt_lambda_X = sqrt(kin.lambda_X)
        kin.lambda_m = Y * Y + 4.0 * m2 * Y
        kin.sqrt_lambda_m = sqrt(kin.lambda_m)
        kin.flux_factor = div(2.0 * C.alpha * C.alpha, kin.sqrt_lambda_S)   # Inf for M = 0 (B34)
        kin.L_m = log((kin.sqrt_lambda_m + Y) / (kin.sqrt_lambda_m - Y)) / kin.sqrt_lambda_m
        lambda_m_tau = Y * Y + 4.0 * run.tau_mass2 * Y
        sqrt_lambda_m_tau = sqrt(lambda_m_tau)
        kin.L_m_tau = log((sqrt_lambda_m_tau + Y) / (sqrt_lambda_m_tau - Y)) / sqrt_lambda_m_tau
        kin.log_Q2_over_m2 = log(Y / m2)
        kin.t_r = run.alpha_over_pi * (kin.log_Q2_over_m2 - 1.0)
        kin.Y_m = Y + 2.0 * m2
        kin.J0 = 2.0 * (kin.Y_m * kin.L_m - 1.0)
        kin.S_prime = X + Y
        kin.X_prime = S - Y
        kin.nu_max = kin.W2 - run.pion_threshold_MX2
        kin.lambda_S_prime = kin.S_prime * kin.S_prime - 4.0 * m2 * kin.W2
        kin.lambda_X_prime = kin.X_prime * kin.X_prime - 4.0 * m2 * kin.W2
        kin.sqrt_lambda_S_prime = sqrt(kin.lambda_S_prime)
        kin.sqrt_lambda_X_prime = sqrt(kin.lambda_X_prime)
        kin.L_S_prime = log((kin.S_prime + kin.sqrt_lambda_S_prime) / (kin.S_prime - kin.sqrt_lambda_S_prime)) \
            / kin.sqrt_lambda_S_prime
        kin.L_X_prime = log((kin.X_prime + kin.sqrt_lambda_X_prime) / (kin.X_prime - kin.sqrt_lambda_X_prime)) \
            / kin.sqrt_lambda_X_prime
        kin.lambda_Q = kin.Sx * kin.Sx + 4.0 * M2 * Y
        kin.Delta = 2.0 * (Y * (S * X - M2 * Y) - m2 * kin.lambda_Q)
        kin.C1 = X * kin.Sx - 2.0 * M2 * Y
        kin.C2 = 2.0 * m2 * kin.Sx - X * Y
        kin.C1_hat = (-S) * kin.Sx - 2.0 * M2 * Y
        kin.C2_hat = 2.0 * m2 * kin.Sx + S * Y

    # ------------------------------------------------------------------------------------
    # radiative_kernel (RR): the functions R of K&S Eq. 12
    # ------------------------------------------------------------------------------------
    def radiative_kernel(self, tail):
        """Radiative kernel R of K&S Eq. 12 (polarized part with the exact A.6-A.9) at the
        current (t, M_X^2), with the structure functions of the hadronic final state: tail 1,
        2 = elastic form factors, 3 = inelastic structure functions.  The hadronic vertex
        kinematics (E_vertex, Ep_vertex) are rebuilt from t and nu at the same angle.
        Returns (R_pol, R_unpol, R_total)."""
        flags = self.ctx.flags
        run = self.ctx.run_constants
        kin = self.point
        iv = self.iv
        M, m, m2, M2 = run.target_mass, run.lepton_mass, run.lepton_mass2, run.target_mass2
        t, S, X, Y, Sx, tt, td, u = iv.t, kin.S, kin.X, kin.Y, kin.Sx, iv.tt, iv.td, iv.u
        R_unpol = R_pol = 0.0
        # structure functions at the radiated kinematics
        two_M_nu = iv.MX2 - M2 + t
        nu = two_M_nu / (2.0 * M)
        s = _sin(kin.theta_rad / 2.0)
        term = t / (4.0 * (s * s))
        E_vertex = (nu + sqrt(nu * nu + 4.0 * term)) / 2.0
        Ep_vertex = E_vertex - nu
        self._kernel_letter = _target_letter(kin.target, self._kernel_letter)
        ksf = self._kernel_sf
        if tail == 1 or tail == 2:
            flags.form_factor_model_code, ksf[0], ksf[1], ksf[2], ksf[3] = self.sf_model.elastic_structure_functions(
                flags.form_factor_model_code, flags.pauli_suppression_code, t, E_vertex, kin.target, tail, M,
                ksf[0], ksf[1], ksf[2], ksf[3])
        if tail == 3:
            ksf[0], ksf[1], ksf[2], ksf[3] = self.sf_model.inelastic_structure_functions(
                E_vertex, Ep_vertex, kin.theta_deg, self._kernel_letter)
        W1_sf, W2_sf, G1_sf, G2_sf = ksf

        if flags.do_polarized:
            # OLDR1R2 = .FALSE. (DATA, never changed): only the exact A.6-A.9 branch is live.
            A, A_hat, AA, AA_hat, A_d, AA_d = iv.A, iv.A_hat, iv.AA, iv.AA_hat, iv.A_d, iv.AA_d
            sum1 = sum2 = 0.0
            for ii in (1, 2):
                k_dot_eta = kin.k1_dot_eta if ii == 1 else kin.k2_dot_eta
                sum1 = sum1 + k_dot_eta * (2.0 * m2 * (AA[2][ii] + AA_hat[2][ii]) + iv.Y_d * AA_d[ii])
                sum2 = sum2 + k_dot_eta * (kin.k2_dot_xi * Sx * AA_d[ii]
                                           + 2.0 * kin.p1_dot_xi * (m2 * (AA[2][ii] + AA_hat[2][ii]) - kin.Y_m * AA_d[ii]))
            t_plus, t_minus, t_m, I_d, F_IR = iv.t_plus, iv.t_minus, iv.t_m, iv.I_d, iv.F_IR
            k2xi, p1xi, k1eta, k2eta, qeta, xieta = (kin.k2_dot_xi, kin.p1_dot_xi, kin.k1_dot_eta, kin.k2_dot_eta,
                                                     kin.q_dot_eta, kin.xi_dot_eta)
            # K&S Eqs. A.6-A.9
            R1_0 = (-2.0) * m * M * (2.0 * F_IR * (k2xi * qeta + t * xieta) + k2xi * (qeta * td * I_d + sum1))
            R2_0 = (-2.0) * m * M * t * (F_IR * (2.0 * p1xi * qeta + tt * xieta) - k2xi * qeta * I_d * u + sum2)
            A2, Ah2, AA2, AAh2 = A[2], A_hat[2], AA[2], AA_hat[2]
            R1 = R1_0 + 2.0 * m * M * (
                k2xi * (k1eta * (t_minus * AA_d[2] + t_plus * A_d[4] + t_m * (Ah2[4] - AAh2[2])
                                 - 2.0 * m2 * (A2[4] - AA2[2]))
                        + k2eta * (t_plus * (AA_d[2] + A_d[2]) + t * (Ah2[2] - AAh2[2])
                                   - 2.0 * m2 * (AA2[2] + AAh2[2] + A2[2] + Ah2[2])))
                + p1xi * (k1eta * (t_minus * AA_d[3] + t_plus * A_d[5] + t_m * (Ah2[5] - AAh2[3])
                                   - 2.0 * m2 * (A2[5] - AA2[3]))
                          + k2eta * (t_plus * (AA_d[3] + A_d[6]) + t * (Ah2[6] - AAh2[3])
                                     - 2.0 * m2 * (AA2[3] + AAh2[3] + A2[6] + Ah2[6])))
                + xieta * (t_plus * iv.A0_d + t_m * iv.A0_hat[2] - 2.0 * m2 * iv.A0[2]))
            R2 = R2_0 - 2.0 * m * M * t * (
                k2xi * (k1eta * ((S - tt) * AA_d[2] - S * A_d[4] + X * (Ah2[4] - AAh2[2]))
                        + k2eta * ((X + tt) * AAh2[2] + X * Ah2[2] - S * (AA_d[2] + A_d[2])))
                + p1xi * (k1eta * ((S - tt) * AA_d[3] - S * A_d[5] + X * (Ah2[5] - AAh2[3]))
                          + k2eta * ((X + tt) * AAh2[3] + X * Ah2[6] - S * (AA_d[3] + A_d[6])))
                + xieta * (X * iv.A0_hat[2] - S * iv.A0_d))
            R_pol = M * G1_sf * R1 + G2_sf * R2 / M

        if flags.do_unpolarized:
            I, I_hat = iv.I, iv.I_hat     # I[n+1] = I(n)
            S1 = I[1] + (iv.t_m * kin.Y_m + 0.5 * td * td) * iv.I_d - m2 * iv.t_m * (I[3] + I_hat[3])
            S2 = (iv.I_d * (t * (kin.lambda_S + X * X - Sx * tt) - M2 * (t * t + Y * Y)
                            + 2.0 * m2 * (2.0 * S * X + Sx * tt - tt * tt))
                  - X * tt * I[2] - S * tt * I_hat[2]
                  + 2.0 * m2 * ((M2 * t - S * (S - tt)) * I[3] + (M2 * t - X * (X + tt)) * I_hat[3])
                  - 2.0 * M2 * I[1])
            R_unpol = 2.0 * M * W1_sf * S1 + W2_sf * S2 / (2.0 * M)
        return R_pol, R_unpol, R_pol + R_unpol

    # ------------------------------------------------------------------------------------
    # born_cross_section (SIG0)
    # ------------------------------------------------------------------------------------
    def born_cross_section(self, MX2, z1, z2, sig_unpol=0.0, sig_pol=0.0):
        """DIS Born cross section (unpolarized and spin-dependent parts) with k1 -> z1 k1,
        k2 -> z2 k2 (K&S Eq. 27 peaking kinematics; z1 = z2 = 1 gives the point itself), in
        the units of the integrals.  sig_unpol/sig_pol are in/out: a part that is not
        requested keeps its input value (as the Fortran output arguments).
        Returns (sig, sig_unpol, sig_pol)."""
        flags = self.ctx.flags
        run = self.ctx.run_constants
        kin = self.point
        k1s = [0.0] * 5
        k2s = [0.0] * 5
        qs = [0.0] * 5
        xis = [0.0] * 5
        for i in range(1, 5):
            k1s[i] = kin.k1[i] * z1
            k2s[i] = kin.k2[i] * z2
            qs[i] = k1s[i] - k2s[i]
            xis[i] = k1s[i] * kin.lepton_polarization / run.lepton_mass
        q_dot_xi_s = dot4(qs, xis)
        q_dot_eta_s = dot4(qs, kin.eta)
        p1_dot_q_s = dot4(kin.p1, qs)
        xi_dot_eta_s = dot4(xis, kin.eta)
        p1_dot_xi_s = dot4(kin.p1, xis)
        S_s = kin.S * z1
        X_s = kin.X * z2
        Y_s = run.target_mass2 + S_s - X_s - MX2
        flux_s = 2.0 * C.alpha * C.alpha / sqrt(S_s * S_s - 4.0 * run.lepton_mass2 * run.target_mass2)
        self._born_letter = _target_letter(kin.target, self._born_letter)
        W1_sf, W2_sf, G1_sf, G2_sf = self.sf_model.inelastic_structure_functions(
            kin.E_beam * z1, kin.E_prime * z2, kin.theta_deg, self._born_letter)
        M, M2 = run.target_mass, run.target_mass2
        if flags.do_unpolarized:
            sig_unpol = flux_s / (Y_s * Y_s) * (2.0 * M * W1_sf * (Y_s - 2.0 * run.lepton_mass2)
                                                + W2_sf * (S_s * X_s - M2 * Y_s) / M)
        if flags.do_polarized:
            sig_pol = flux_s / (Y_s * Y_s) * (4.0 * run.lepton_mass * (
                M2 * G1_sf * (q_dot_xi_s * q_dot_eta_s - Y_s * xi_dot_eta_s)
                - Y_s * G2_sf * (p1_dot_xi_s * q_dot_eta_s - p1_dot_q_s * xi_dot_eta_s)))
        return sig_unpol + sig_pol, sig_unpol, sig_pol

    # ------------------------------------------------------------------------------------
    # inelastic_tail (SIGRF) and its integrands
    # ------------------------------------------------------------------------------------
    def inelastic_tail(self):
        """Inelastic radiative tail: integral over M_X^2 from the pion threshold to W^2 of the
        inner t integral (K&S Eq. 14).  The infrared part (F_IR x Born) is subtracted inside
        the integrand, so the integral is finite.  Returns (sig, sig_unpol, sig_pol)."""
        MX2_min = self.ctx.run_constants.pion_threshold_MX2
        MX2_max = self.point.W2 - MX2_EDGE
        sig_unpol, sig_pol = self._integrate_unpol_pol(self.inelastic_MX2_integrand_unpol,
                                                       self.inelastic_MX2_integrand_pol, MX2_min, MX2_max)
        return sig_unpol + sig_pol, sig_unpol, sig_pol

    def _integrate_unpol_pol(self, f_unpol, f_pol, lo, hi):
        """Integrals of f_unpol and f_pol over [lo, hi], each only if its flag do_unpolarized /
        do_polarized is on (0 otherwise, and both 0 if lo >= hi).  Returns (sig_unpol, sig_pol)."""
        flags = self.ctx.flags
        sig_unpol = sig_pol = 0.0
        eps = self.ctx.run_constants.integration_tolerance
        if lo < hi:
            if flags.do_unpolarized:
                sig_unpol, _ = adaptive_simpson(f_unpol, lo, hi, eps)
            if flags.do_polarized:
                sig_pol, _ = adaptive_simpson(f_pol, lo, hi, eps)
        return sig_unpol, sig_pol

    def _t_limits(self):
        """Limits of t allowed at the current M_X^2 (iv.MX2) for the current point."""
        kin, iv = self.point, self.iv
        r = sqrt(kin.lambda_Q)
        t_min = ((kin.W2 - iv.MX2) * (kin.Sx - r) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2)
        t_max = ((kin.W2 - iv.MX2) * (kin.Sx + r) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2)
        return t_min, t_max

    def _inelastic_MX2_integrand(self, MX2_value, memo, inner):
        iv = self.iv
        iv.MX2 = MX2_value
        if iv.MX2 != 0.0 and iv.MX2 == memo[0]:
            return memo[1]
        memo[0] = iv.MX2
        t_min, t_max = self._t_limits()
        result = 0.0
        if t_min < t_max:
            result, _ = adaptive_simpson(inner, t_min, t_max, self.ctx.run_constants.integration_tolerance)
        memo[1] = result
        return result

    def inelastic_MX2_integrand_unpol(self, MX2_value):
        """[SRFA] outer integrand over M_X^2: inner integral over t between the limits
        allowed at this M_X^2.  The last (M_X^2, value) is remembered."""
        return self._inelastic_MX2_integrand(MX2_value, self._memo["srfa"], self.inelastic_t_integrand_unpol)

    def inelastic_MX2_integrand_pol(self, MX2_value):
        """[SRFP]"""
        return self._inelastic_MX2_integrand(MX2_value, self._memo["srfp"], self.inelastic_t_integrand_pol)

    def inelastic_t_integrand_unpol(self, t_value):
        """[RFA] inner integrand over t: alpha/pi N R(t, M_X^2)/t^2 minus the infrared part
        alpha/pi F_IR sigma_Born.  With tails off, the region M_X^2 < W2_cut (x > x_cut)
        keeps only the subtraction."""
        return self._inelastic_t_integrand(t_value, self._memo["rfa"], False)

    def inelastic_t_integrand_pol(self, t_value):
        """[RFP] polarized counterpart of inelastic_t_integrand_unpol."""
        return self._inelastic_t_integrand(t_value, self._memo["rfp"], True)

    def _inelastic_t_integrand(self, t_value, memo, polarized):
        """Shared body of RFA and RFP (copies of each other in the Fortran); each keeps its memo."""
        run, kin, iv = self.ctx.run_constants, self.point, self.iv
        iv.t = t_value
        if iv.t != 0.0 and iv.t == memo[0]:
            return memo[1]
        memo[0] = iv.t
        self.set_integration_variables()
        R_pol, R_unpol, R_total = self.radiative_kernel(3)
        R = R_pol if polarized else R_unpol
        sigma_born = kin.sigma_born_pol if polarized else kin.sigma_born_unpol
        result = R * kin.flux_factor * run.alpha_over_pi / (iv.t * iv.t) - run.alpha_over_pi * iv.F_IR * sigma_born
        W2_cut = _W2_at_x_cut(iv.t, kin.x_cut)
        if not self.ctx.flags.tails_on and iv.MX2 < W2_cut:
            result = (-run.alpha_over_pi) * iv.F_IR * sigma_born
        memo[1] = result
        return result

    # ------------------------------------------------------------------------------------
    # inelastic_tail_peaking (SIGRF_FAST): K&S Eq. 27
    # ------------------------------------------------------------------------------------
    def inelastic_tail_peaking(self):
        """Photons emitted along the incident (s-peak) or scattered (p-peak) lepton: one
        integral over M_X^2 of Born cross sections at shifted kinematics.
        Returns (sig, sig_unpol, sig_pol)."""
        MX2_min = self.ctx.run_constants.pion_threshold_MX2
        MX2_max = self.point.W2 - MX2_EDGE
        sig_unpol, sig_pol = self._integrate_unpol_pol(self.peaking_integrand_unpol,
                                                       self.peaking_integrand_pol, MX2_min, MX2_max)
        return sig_unpol + sig_pol, sig_unpol, sig_pol

    def _peak_cuts(self):
        """With tails off: W^2 of x = x_cut at the s-peak and p-peak kinematics."""
        kin = self.point
        Q2_s_peak = kin.Q2 * kin.E_beam / (kin.E_prime + kin.Q2 / (2.0 * nucleon_mass * kin.x_cut))
        Q2_p_peak = kin.Q2 * kin.E_prime / (kin.E_beam - kin.Q2 / (2.0 * nucleon_mass * kin.x_cut))
        return _W2_at_x_cut(Q2_s_peak, kin.x_cut), _W2_at_x_cut(Q2_p_peak, kin.x_cut)

    def peaking_integrand_unpol(self, MX2_value):
        """[RFPEAKA] s-peak (k1 scaled by z1) and p-peak (k2 scaled by z2) Born cross sections
        weighted by the splitting functions, minus the infrared part 2 t_r sigma_Born,
        divided by nu = W^2 - M_X^2."""
        run, kin = self.ctx.run_constants, self.point
        memo = self._memo["peaka"]
        MX2 = MX2_value   # local in RFPEAKA (not /RADVAR/)
        if MX2 != 0.0 and MX2 == memo[0]:
            return memo[1]
        memo[0] = MX2
        nu, nu1, z1, z2, weight_p = _peaking_kinematics(kin, MX2, run.alpha_over_pi)
        weight_s = run.alpha_over_pi * (0.5 * (1.0 + z1 * z1) * kin.log_Q2_over_m2 - z1)
        sv = self._peaking_saved_unpol
        sv[0], sv[1], sv[2] = self.born_cross_section(MX2, z1, 1.0, sv[1], sv[2])
        sv[3], sv[4], sv[5] = self.born_cross_section(MX2, 1.0, z2, sv[4], sv[5])
        result = (weight_s * sv[1] + z2 * weight_p * sv[4] - 2.0 * kin.t_r * kin.sigma_born_unpol) / nu
        if not self.ctx.flags.tails_on:
            W2_cut_s, W2_cut_p = self._peak_cuts()
            result = (-2.0) * kin.t_r * kin.sigma_born_unpol / nu
            if MX2 > W2_cut_s:
                result = result + z2 * weight_p * sv[4] / nu
            if MX2 > W2_cut_p:
                result = result + weight_s * sv[1] / nu
        memo[1] = result
        return result

    def peaking_integrand_pol(self, MX2_value):
        """[RFPEAKP] polarized counterpart (polarized s-peak splitting function)."""
        run, kin = self.ctx.run_constants, self.point
        memo = self._memo["peakp"]
        MX2 = MX2_value
        if MX2 != 0.0 and MX2 == memo[0]:
            return memo[1]
        memo[0] = MX2
        nu, nu1, z1, z2, weight_p = _peaking_kinematics(kin, MX2, run.alpha_over_pi)
        weight_s_pol = run.alpha_over_pi * (0.5 * (1.0 + z1) * kin.log_Q2_over_m2 - 1.0 - nu1 * z1)
        sv = self._peaking_saved_pol
        sv[0], sv[1], sv[2] = self.born_cross_section(MX2, z1, 1.0, sv[1], sv[2])
        sv[3], sv[4], sv[5] = self.born_cross_section(MX2, 1.0, z2, sv[4], sv[5])
        result = (weight_s_pol * sv[2] + z2 * weight_p * sv[5] - 2.0 * kin.t_r * kin.sigma_born_pol) / nu
        if not self.ctx.flags.tails_on:
            W2_cut_s, W2_cut_p = self._peak_cuts()
            result = (-2.0) * kin.t_r * kin.sigma_born_pol / nu
            # defect B35: the two terms below lack the 1/NU of RFPEAKA (latent: the driver
            # never runs FL_POL with TAIL_ON = .FALSE.).
            if MX2 > W2_cut_s:
                result = result + z2 * weight_p * sv[5]
            if MX2 > W2_cut_p:
                result = result + weight_s_pol * sv[2]
        memo[1] = result
        return result

    # ------------------------------------------------------------------------------------
    # elastic_tail (SIGRN): K&S Eq. 19
    # ------------------------------------------------------------------------------------
    def elastic_tail(self, tail):
        """Radiative tail of elastic scattering (M_X = M): tail 1 nucleus elastic (target mass
        M_A), tail 2 nucleon elastic (proton for NH3, quasi-elastic for nuclei); integral over
        t.  With multi_soft_photons the tail is multiplied by the soft-photon factor of K&S
        Eq. 41.  Returns (sig, sig_unpol, sig_pol)."""
        flags = self.ctx.flags
        kin, iv = self.point, self.iv
        self.tail_type = tail
        iv.MX2 = self.ctx.run_constants.target_mass2
        t_min, t_max = self._t_limits()
        sig_unpol, sig_pol = self._integrate_unpol_pol(self.elastic_t_integrand_unpol,
                                                       self.elastic_t_integrand_pol, t_min, t_max)
        if flags.multi_soft_photons:   # K&S Eq. 41
            soft_factor = pow(sq(kin.W2 - iv.MX2) / (kin.S * kin.X_prime), kin.t_r)
            sig_unpol = sig_unpol * soft_factor
            sig_pol = sig_pol * soft_factor
        return sig_unpol + sig_pol, sig_unpol, sig_pol

    def elastic_t_integrand_unpol(self, t_value):
        """[RNA] alpha/pi N R(t)/t^2."""
        return self._elastic_t_integrand(t_value, self._memo["rna"], False)

    def elastic_t_integrand_pol(self, t_value):
        """[RNP]"""
        return self._elastic_t_integrand(t_value, self._memo["rnp"], True)

    def _elastic_t_integrand(self, t_value, memo, polarized):
        """Shared body of RNA and RNP (copies of each other in the Fortran); each keeps its memo."""
        iv = self.iv
        iv.t = t_value
        if iv.t != 0.0 and iv.t == memo[0]:
            return memo[1]
        memo[0] = iv.t
        self.set_integration_variables()
        R_pol, R_unpol, R_total = self.radiative_kernel(self.tail_type)
        R = R_pol if polarized else R_unpol
        result = R * self.point.flux_factor * self.ctx.run_constants.alpha_over_pi / (iv.t * iv.t)
        memo[1] = result
        return result

    # ------------------------------------------------------------------------------------
    # set_integration_variables (VARDEF)
    # ------------------------------------------------------------------------------------
    def set_integration_variables(self):
        """The auxiliary functions B_z, C_z, I(n), AA, A, ... of the K&S appendix at the
        current (t, M_X^2) (iv.t and iv.MX2 set by the caller)."""
        run = self.ctx.run_constants
        kin, iv = self.point, self.iv
        m2, M2 = run.lepton_mass2, run.target_mass2
        S, X, Y, Sx, Sp, Delta = kin.S, kin.X, kin.Y, kin.Sx, kin.Sp, kin.Delta
        t = iv.t
        tt = iv.tt = t + iv.MX2 - M2
        td = iv.td = t - Y
        u = iv.u = Sx - tt
        a = Sx * t - Y * tt
        b = X * t - Y * (S - tt)
        iv.B_z = B_z = S * Y * u + X * a - 2.0 * M2 * Y * td
        iv.C_z = C_z = b * b + 4.0 * m2 * (u * a - M2 * td * td)
        iv.B_z_hat = B_z_hat = (-X) * Y * u - S * a - 2.0 * M2 * Y * td
        c = (-S) * t + Y * (X + tt)
        iv.C_z_hat = C_z_hat = c * c + 4.0 * m2 * (u * a - M2 * td * td)
        # I(-1) and IHAT(-1) as changed per N. Shumeiko 5/27/94 (LMS).
        I, I_hat = iv.I, iv.I_hat      # I[n+1] = I(n)
        I[1] = 1.0 / sqrt(kin.lambda_Q)
        I[2] = 1.0 / sqrt(C_z)
        I[3] = I[2] * B_z / C_z
        I[0] = I[1] * B_z / kin.lambda_Q
        I_hat[0] = (-I[1]) * B_z_hat / kin.lambda_Q
        I_hat[1] = I[1]
        I_hat[2] = 1.0 / sqrt(C_z_hat)
        I_hat[3] = (-I_hat[2]) * B_z_hat / C_z_hat

        C1, C1_hat, C2, C2_hat = kin.C1, kin.C1_hat, kin.C2, kin.C2_hat
        term1 = u * C2 + td * kin.lambda_X
        term2 = u * C2_hat + td * (kin.lambda_S + C1_hat)
        term3 = u * kin.lambda_m + td * C2
        YSp = Y * Sp
        AA, AA_hat = iv.AA, iv.AA_hat
        for n in (0, 1, 2):
            Im, In, IHm, IHn = I[n], I[n + 1], I_hat[n], I_hat[n + 1]   # (n-1), (n)
            row, rowh = AA[n], AA_hat[n]
            row[1] = (C1 * Im - term1 * In) / Delta
            row[2] = (C1_hat * Im + term2 * In) / Delta
            row[3] = (YSp * Im - term3 * In) / Delta
            h = IHm - td * IHn
            rowh[1] = (C1 * h - term1 * IHn) / Delta
            rowh[2] = (C1_hat * h + term2 * IHn) / Delta
            rowh[3] = (YSp * h - term3 * IHn) / Delta

        A, A_hat = iv.A, iv.A_hat
        if self.ctx.flags.do_polarized:
            lambda_X, lambda_S = kin.lambda_X, kin.lambda_S
            for n in (1, 2):
                p, c_, ph, ch = AA[n - 1], AA[n], AA_hat[n - 1], AA_hat[n]
                TA0 = p[1] + p[2] + td * c_[1] + u * c_[3]
                TA0_hat = ph[1] + ph[2] - td * ch[2] + u * ch[3]
                iv.A0[n] = TA0 / 2.0
                iv.A0_hat[n] = TA0_hat / 2.0
                An, Ahn = A[n], A_hat[n]
                An[1] = (C1 * p[1] - term1 * c_[1] - lambda_X * TA0) / Delta
                An[2] = (C1_hat * p[2] + term2 * c_[2] - lambda_S * TA0) / Delta
                An[4] = (C1_hat * p[1] + term2 * c_[1] + (lambda_S + C1_hat) * TA0) / Delta
                An[5] = (YSp * p[1] - term3 * c_[1] - C2 * TA0) / Delta
                An[6] = (YSp * p[2] - term3 * c_[2] + C2_hat * TA0) / Delta
                h1 = ph[1] - td * ch[1]
                h2 = ph[2] - td * ch[2]
                Ahn[1] = (C1 * h1 - term1 * ch[1] - lambda_X * TA0_hat) / Delta
                Ahn[2] = (C1_hat * h2 + term2 * ch[2] - lambda_S * TA0_hat) / Delta
                Ahn[4] = (C1_hat * h1 + term2 * ch[1] + (lambda_S + C1_hat) * TA0_hat) / Delta
                Ahn[5] = (YSp * h1 - term3 * ch[1] - C2 * TA0_hat) / Delta
                Ahn[6] = (YSp * h2 - term3 * ch[2] + C2_hat * TA0_hat) / Delta
        else:
            for n in (1, 2):
                for ii in range(1, 7):
                    A[n][ii] = 0.0
                    A_hat[n][ii] = 0.0

        iv.t_plus = t + 2.0 * kin.Y_m
        iv.t_minus = t - 2.0 * kin.Y_m
        # td = t - Y can be exactly 0 at an integration node (eg1b_1_full, first point): the
        # Fortran then divides by zero, and the NaN that follows is defect B48.  IEEE division.
        iv.I_d = div(I[2] - I_hat[2], td)
        iv.F_IR = kin.Y_m * iv.I_d - m2 * (I[3] + I_hat[3])
        iv.t_m = t - 2.0 * m2
        iv.Y_d = iv.t_m - kin.Y_m
        iv.A0_d = div(iv.A0[1] - iv.A0_hat[1], td)
        A_d, AA_d, A1, Ah1, AA1, AAh1 = iv.A_d, iv.AA_d, A[1], A_hat[1], AA[1], AA_hat[1]
        for ii in range(1, 7):
            A_d[ii] = div(A1[ii] - Ah1[ii], td)
            if ii <= 3:
                AA_d[ii] = div(AA1[ii] - AAh1[ii], td)
