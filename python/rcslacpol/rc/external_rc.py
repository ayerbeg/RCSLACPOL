# external_rc.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: externnew.f, extern.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/rc/external_rc.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""External radiative correction: energy loss of the electron by bremsstrahlung in the target
materials before and after the scattering.  Port of externnew.f (external_code = 2, nominal)
and extern.f (external_code = 1).

Mo & Tsai, Rev. Mod. Phys. 41, 205 (1969); Tsai, SLAC-PUB-848 (1971).  The measured cross
section is the internally radiated one folded with the energy-loss probabilities
I(E0, E, t) of eloss.py::

    sigma_exp(E_s, E_p) = int dE int dE'  I(E_s, E, t_b)  sigma_int(E, E')  I(E', E_p, t_a)

E_s = beam energy, E_p = detected energy, t_b / t_a = radiation lengths of material before /
after the scattering point (given by the target model, target/), sigma_int =
InternalRC.sigma_radiated() (Born + internal RC + tails).  Each implementation has a version
for t_b = 0 (radiator only after the scattering) and one for t_b, t_a > 0.

Structure of both versions.  With Delta the soft cut (0.01 GeV) and P(Delta) the probability
to lose less than Delta, the double convolution is split into four regions:

* I1  E and E' both within Delta of E_s, E_p:  sigma_int(E_s, E_p) P_before P_after
* I2  E within Delta, E' integrated:           P_before  int dE' sigma_int(E_s, E') I(E', E_p, t_a)
* I3  E integrated, E' within Delta:           P_after   int dE  I(E_s, E, t_b) sigma_int(E, E_p)
* I4  both integrated (expensive) or, with external_peaking, an estimate from I2 and I3.

The integration ranges end at the elastic kinematics (E' = E'_el(E), slightly inside by
elastic_margin = 1e-5 GeV), so that the elastic and quasi-elastic tails of sigma_int are
included.  With tails_on = False they end where the vertex x reaches x_cut.  The new version
substitutes u = y^(bt) (y = fraction of energy lost) for E and E', which removes the
integrable y^(bt-1) singularity at the soft end; the old version integrates directly in E,
E' (I2, I3) and in (W^2, Q^2) (I4), with the Runge-Kutta integrator.

Behaviour of the original kept on purpose (all documented in the defect list):

* the new version computes I2 with the old integrand integrand_Ep() (direct E'), not with
  new_integrand_Ep() (L. Stuart's 3/97 comment in EXTERN2NEW);
* in extern.f, GAMMA(1+bt) is the Fortran 2008 intrinsic (fmath.tgamma here: the C library's
  tgamma, as gfortran and the C++ use; not math.gamma), not the GAMMA
  function of eloss_prob.f: the name is not declared EXTERNAL;
* in EXTERNI5NEW the E'-side weight uses YEP, a variable that is never assigned (B32);
* the elastic kinematics use the proton mass for every target.

The object keeps the state of the current calculation in attributes, as the Fortran COMMON
blocks did, because the nested integrands read it.
"""
import math

from .. import constants
from ..fmath import pow, tgamma
from ..numerics import adaptive_simpson, RungeKuttaQuadrature
from .eloss import (BremsstrahlungConstants, bremsstrahlung_spectrum, energy_loss_probability,
                    bremsstrahlung_depolarization, bremsstrahlung_normalization)

# ---- constants of extern.f and externnew.f [Fortran value or name]
PROTON_MASS = constants.nucleon_mass   # [DATA MP = 0.938272] elastic kinematics, every target [GeV]
PI = constants.pi                      # [DATA PI = 3.141592654]
ELASTIC_MARGIN = 1.0e-5   # [1.E-5] distance kept from the elastic peak [GeV] (E, E') or [GeV^2] (W^2)
SOFT_CUT_TEST = 0.05      # [0.05] soft-photon cut Delta with external_cut_test [GeV]
MIN_SOFT_PROBABILITY = 0.001   # [0.001] I3 is skipped when P_after is below this

proton_mass = PROTON_MASS   # short name used in the formulas below


def _sin2_half(theta_deg):
    """sin^2(theta/2), theta in degrees."""
    s = math.sin(theta_deg * PI / 360.0)
    return s * s


def _elastic_Ep(E, sin2):
    """E' of elastic scattering on the proton at incident energy E."""
    return E / (1.0 + (2.0 * E / proton_mass) * sin2)


def _elastic_E(Ep, sin2):
    """Incident E for which E' is the elastic peak."""
    return Ep / (1.0 - (2.0 * Ep / proton_mass) * sin2)


def _W2_cut_at_E(E, sin2, x_cut):
    """W^2 at Bjorken x = x_cut for incident energy E (E' free).  The parentheses differ
    from _W2_cut_at_Ep() as in the Fortran."""
    return proton_mass * proton_mass + (1.0 / x_cut - 1.0) * (
        4.0 * E * E * sin2 / (1.0 + 2.0 * E * sin2 / (proton_mass * x_cut)))


def _W2_cut_at_Ep(Ep, sin2, x_cut):
    """W^2 at Bjorken x = x_cut for scattered energy E' (E free)."""
    return proton_mass * proton_mass + (1.0 / x_cut - 1.0) * (4.0 * Ep * Ep * sin2) / (
        1.0 - 2.0 * Ep * sin2 / (proton_mass * x_cut))


def _Ep_upper_limit(E, sin2, x_cut, tails_on, margin):
    """Upper limit of the E' integration at incident energy E: the elastic peak minus
    ``margin`` or, with tails off, the E' of x = x_cut."""
    Ep_max = _elastic_Ep(E, sin2) - margin
    W2_cut = _W2_cut_at_E(E, sin2, x_cut)
    if not tails_on:
        Ep_max = (proton_mass * proton_mass + 2.0 * proton_mass * E - W2_cut) / (
            2.0 * proton_mass + 4.0 * E * sin2)
    return Ep_max


def _E_lower_limit(Ep, sin2, x_cut, tails_on, margin):
    """Lower limit of the E integration at scattered energy E': the elastic threshold plus
    ``margin`` or, with tails off, the E of x = x_cut."""
    E_min = _elastic_E(Ep, sin2) + margin
    W2_cut = _W2_cut_at_Ep(Ep, sin2, x_cut)
    if not tails_on:
        E_min = (W2_cut - proton_mass * proton_mass + 2.0 * proton_mass * Ep) / (
            2.0 * proton_mass - 4.0 * Ep * sin2)
    return E_min


def _soft_cut_from_flags(flags):
    """Soft-photon cut Delta of the run [GeV]."""
    soft_cut = flags.external_soft_cut   # nominal 0.01 GeV
    if flags.external_cut_test:
        soft_cut = SOFT_CUT_TEST
    return soft_cut


def _y_from_u(u, bt):
    """Fractional loss y from the integration variable u = y^(bt)."""
    return pow(u, 1.0 / bt)


def _soft_probability(y_limit, bt, F_Z, gamma_factor):
    """Probability to lose less than a fraction y_limit, as written out in EXTERN1NEW and
    extern.f (gamma_factor = 1/Gamma(1+bt) there, 1 in EXTERN1NEW; it cancels).  The order
    of operations differs from soft_integral() (statement function of EXTERN2NEW)."""
    p = gamma_factor * pow(y_limit, bt) * ((1.0 - bt * y_limit / (1.0 + bt)) * (1.0 + F_Z)
                                           + 3.0 * bt * y_limit * y_limit / (4.0 * (2.0 + bt)))
    norm = gamma_factor * ((1.0 - bt / (1.0 + bt)) * (1.0 + F_Z) + 3.0 * bt / (4.0 * (2.0 + bt)))
    return p / norm


def soft_integral(y_limit, F_Z, bt):
    """Integral of the energy-loss density from y = 0 to y_limit (unnormalised; divide by
    soft_integral(1, ...)): probability to lose a fraction less than y_limit.
    (Statement function INTP(YLIM, FZ, BT) of EXTERN2NEW.)"""
    return pow(y_limit, bt) * ((1.0 - y_limit * bt / (1.0 + bt)) * (1.0 + F_Z)
                               + 3.0 * y_limit * y_limit * bt / (4.0 * (2.0 + bt)))


class ExternalKinematics:
    """Kinematics of the point being corrected (Fortran COMMON /KINLIST/); filled by the engine."""
    __slots__ = ("E_beam", "E_prime", "theta_deg", "E_vertex", "Z_eff", "x_cut")

    def __init__(self):
        self.E_beam = 0.0      # [E0] beam energy E_s [GeV]
        self.E_prime = 0.0     # [EPFINAL] detected scattered energy E_p [GeV]
        self.theta_deg = 0.0   # [THETA] scattering angle [deg]
        self.E_vertex = 0.0    # [E] current incident energy at the vertex (set by the integrands)
        self.Z_eff = 0.0       # [Z] effective atomic number of the radiators (target model)
        self.x_cut = 0.0       # [XCUT] with tails off: integrate only up to Bjorken x = x_cut


class ConvolutionState:
    """Current convolution settings (Fortran COMMON /KINLIST2/)."""
    __slots__ = ("soft_cut", "W2", "t_before", "t_after")

    def __init__(self):
        self.soft_cut = 0.0   # [DELTA] soft-photon cut Delta [GeV] (0.01; 0.05 with external_cut_test)
        self.W2 = 0.0         # [W2] current vertex W^2 of the (W^2, Q^2) integration (old version)
        self.t_before = 0.0   # [TB] radiation lengths before the scattering point
        self.t_after = 0.0    # [TA] radiation lengths after the scattering point


class ExternalRC:
    """External radiative correction for one target configuration (see the module docstring).

    Parameters: ctx (shared run state), internal (the InternalRC providing sigma_int).
    """

    def __init__(self, ctx, internal):
        self.ctx = ctx
        self.internal = internal
        self.kin = ExternalKinematics()
        self.state = ConvolutionState()
        self.outer_Ep_vertex = 0.0            # [/KINLIST3/ EP] E' of the outer I4 integration
        self.brems_constants = BremsstrahlungConstants()   # [/B_ELOSS/]
        # Runge-Kutta integrator of the old version; keeps its store of the last integrand
        # values for the whole run, as the Fortran (defect B36).
        self.runge_kutta = RungeKuttaQuadrature()
        self._y_ep_never_set = 0.0     # EXTERNI5NEW local YEP: never assigned in the Fortran (B32)
        self._y_after_current = 0.0    # y of the outer I4 integration (used only with the B32/B33 fix)

    def _begin_convolution(self, t_before, t_after):
        """Sets the radiators and the soft-photon cut of a convolution (start of every
        EXTERN* routine); returns the cut Delta [GeV]."""
        self.state.t_before = t_before
        self.state.t_after = t_after
        self.state.soft_cut = _soft_cut_from_flags(self.ctx.flags)
        return self.state.soft_cut

    def _apply_beam_depolarization(self, result):
        """``result`` x (1 - beam depolarization at the current vertex energy) when polarized
        cross sections and beam_depolarization are on, else ``result`` (EXTERNI3, I5,
        I3NEW, I5NEW)."""
        flags = self.ctx.flags
        k = self.kin
        depol = bremsstrahlung_depolarization(k.E_beam, k.E_vertex, k.Z_eff)
        if flags.do_polarized and flags.beam_depolarization:
            result = result * (1.0 - depol)
        return result

    # ====================================================================================
    # externnew.f (external_code = 2, the nominal version)
    # ====================================================================================
    def sigma_external_new_after_only(self, t_after):
        """[EXTERN1NEW] radiator only after the scattering (t_before = 0):
        sigma = sigma_int(E_s, E_p) P_after + int dE' sigma_int(E_s, E') I(E', E_p, t_a)."""
        flags = self.ctx.flags
        k, bc = self.kin, self.brems_constants
        E_beam, E_prime, theta_deg, Z_eff, x_cut = k.E_beam, k.E_prime, k.theta_deg, k.Z_eff, k.x_cut
        soft_cut = self._begin_convolution(0.0, t_after)
        sin2 = _sin2_half(theta_deg)
        # called once only to set the Z-dependent constants F(Z), b
        energy_loss_probability(E_beam, E_prime, t_after, Z_eff, False, bc)
        # P_after: probability that E' loses less than Delta, E' in [E_p, E_p + Delta]
        bt = bc.b * t_after
        prob_soft_after = _soft_probability(soft_cut / E_prime, bt, bc.F_Z, 1.0)
        # (the Fortran also computes PROBTOT_EP, never used)
        sigma_internal = self.internal.sigma_radiated(E_beam, E_prime, theta_deg)
        I1 = sigma_internal * prob_soft_after
        # I2: E' from E_p + Delta up to the elastic peak E'_el(E_s)
        Ep_max = _Ep_upper_limit(E_beam, sin2, x_cut, flags.tails_on, 0.0)
        Ep_min = E_prime + soft_cut
        I2 = 0.0
        # integrated downwards (Ep_max -> Ep_min), hence the sign change
        if Ep_max > Ep_min:
            I2, _ = adaptive_simpson(self.integrand_Ep, Ep_max, Ep_min, 1.0e-3)
        I2 = -I2
        return I1 + I2

    def sigma_external_new(self, t_before, t_after):
        """[EXTERN2NEW] radiators before and after the scattering: sum of the four regions."""
        flags = self.ctx.flags
        k, bc = self.kin, self.brems_constants
        E_beam, E_prime, theta_deg, Z_eff, x_cut = k.E_beam, k.E_prime, k.theta_deg, k.Z_eff, k.x_cut
        tolerance = 1.0e-3   # relative accuracy of the I3 and I4 integrals
        soft_cut = self._begin_convolution(t_before, t_after)
        elastic_margin = ELASTIC_MARGIN
        sin2 = _sin2_half(theta_deg)
        # called once only to set the Z-dependent constants F(Z), b
        energy_loss_probability(E_beam, E_beam / 2.0, t_before, Z_eff, False, bc)
        # P_before
        bt = bc.b * t_before
        y_limit = soft_cut / E_beam
        norm = soft_integral(1.0, bc.F_Z, bt)
        prob_soft_before = soft_integral(y_limit, bc.F_Z, bt) / norm
        # probability of any loss that still allows the scattering (E down to the elastic E_min)
        E_max = E_beam
        E_min = _elastic_E(E_prime, sin2)
        y_limit = (E_max - E_min) / E_beam
        prob_total_before = soft_integral(y_limit, bc.F_Z, bt) / norm
        # P_after
        bt = bc.b * t_after
        y_limit = soft_cut / E_prime
        norm = soft_integral(1.0, bc.F_Z, bt)
        prob_soft_after = soft_integral(y_limit, bc.F_Z, bt) / norm
        Ep_max = _elastic_Ep(E_beam, sin2)
        Ep_min = E_prime
        y_limit = (Ep_max - Ep_min) / E_prime
        prob_total_after = soft_integral(y_limit, bc.F_Z, bt) / norm

        # I1: both energies inside their soft bins
        sigma_internal = self.internal.sigma_radiated(E_beam, E_prime, theta_deg)
        I1 = sigma_internal * prob_soft_before * prob_soft_after

        # I2: E in the soft bin, E' integrated (old integrand, direct variable E')
        Ep_max = _Ep_upper_limit(E_beam, sin2, x_cut, flags.tails_on, elastic_margin)
        Ep_min = E_prime + soft_cut
        I2 = 0.0
        bt = bc.b * t_after
        # round trip through u = y^(bt) (left over from the new-variable version; changes the
        # limits only by rounding)
        u_min = pow((Ep_min - E_prime) / Ep_min, bt)
        u_max = pow((Ep_max - E_prime) / Ep_max, bt)
        Ep_min = E_prime / (1.0 - pow(u_min, 1.0 / bt))
        Ep_max = E_prime / (1.0 - pow(u_max, 1.0 / bt))
        if Ep_max > Ep_min:
            I2, _ = adaptive_simpson(self.integrand_Ep, Ep_max, Ep_min, 1.0e-3)
        I2 = -(I2 * prob_soft_before)   # integrated downwards, hence the sign

        # I3: E integrated (variable u = y^(bt)), E' in the soft bin.  Skipped if P_after < 0.001.
        E_max = E_beam - soft_cut
        E_min = _E_lower_limit(E_prime, sin2, x_cut, flags.tails_on, elastic_margin)
        I3 = 0.0
        if E_max > E_min and prob_soft_after > MIN_SOFT_PROBABILITY:
            bt = bc.b * t_before
            u_min = pow((E_beam - E_max) / E_beam, bt)
            u_max = pow((E_beam - E_min) / E_beam, bt)
            I3, _ = adaptive_simpson(self.new_integrand_E, u_min, u_max, tolerance)
        I3 = I3 * prob_soft_after

        # I4: both energies integrated (the CPU-expensive part), or in the external peaking
        # approximation the average of the I2- and I3-based estimates.
        I4 = 0.0
        if flags.external_peaking:
            I4 = ((prob_total_before - prob_soft_before) * I2 / prob_soft_before
                  + (prob_total_after - prob_soft_after) * I3 / prob_soft_after) / 2.0
        else:
            Ep_max = _Ep_upper_limit(E_beam, sin2, x_cut, flags.tails_on, elastic_margin)
            Ep_min = E_prime + soft_cut
            bt = bc.b * t_after
            u_min = pow((Ep_min - E_prime) / Ep_min, bt)
            u_max = pow((Ep_max - E_prime) / Ep_max, bt)
            if Ep_max > Ep_min:
                I4, _ = adaptive_simpson(self.new_integrand_Ep_outer, u_min, u_max, tolerance)
        return I1 + I2 + I3 + I4

    def new_integrand_Ep(self, u):
        """[EXTERNI2NEW] integrand over u = y^(bt) of the E' convolution: phi(y)
        sigma_int(E_s, E')/norm, E' = E_p/(1-y).  Not called by the 2012 code (kept for the
        unit test)."""
        k, bc = self.kin, self.brems_constants
        bt = bc.b * self.state.t_after
        y = _y_from_u(u, bt)
        Ep_vertex = k.E_prime / (1.0 - y)
        sigma_internal = self.internal.sigma_radiated(k.E_beam, Ep_vertex, k.theta_deg)
        brems, bc.F_Z, bc.b = bremsstrahlung_spectrum(y, k.Z_eff)
        norm = bremsstrahlung_normalization(bt, bc.F_Z)
        return brems * sigma_internal / norm

    def new_integrand_E(self, u):
        """[EXTERNI3NEW] integrand of I3 over u = y^(bt): phi(y) sigma_int(E, E_p)/norm with
        E = E_s (1-y); times the beam polarization left after radiating if
        beam_depolarization is on."""
        k, bc = self.kin, self.brems_constants
        bt = bc.b * self.state.t_before
        y = _y_from_u(u, bt)
        k.E_vertex = k.E_beam * (1.0 - y)
        sigma_internal = self.internal.sigma_radiated(k.E_vertex, k.E_prime, k.theta_deg)
        brems, bc.F_Z, _ = bremsstrahlung_spectrum(y, k.Z_eff)   # b goes to a local here, not to /B_ELOSS/
        norm = bremsstrahlung_normalization(bt, bc.F_Z)
        return self._apply_beam_depolarization(brems * sigma_internal / norm)

    def new_integrand_Ep_outer(self, u):
        """[EXTERNI4NEW] outer integrand of I4 over u = y_after^(bt_a): fixes E' = E_p/(1-y)
        (outer_Ep_vertex) and integrates over E with new_integrand_E_inner()."""
        flags = self.ctx.flags
        k, bc = self.kin, self.brems_constants
        tolerance_inner = 5.0e-4   # relative accuracy of the inner E integral
        E_beam, E_prime, x_cut = k.E_beam, k.E_prime, k.x_cut
        bt = bc.b * self.state.t_after
        y = _y_from_u(u, bt)
        self._y_after_current = y
        self.outer_Ep_vertex = Ep_vertex = E_prime / (1.0 - y)
        norm = bremsstrahlung_normalization(bt, bc.F_Z)
        # E from the elastic threshold for this E' up to E_s - Delta
        sin2 = _sin2_half(k.theta_deg)
        E_max = E_beam - self.state.soft_cut
        E_min = _E_lower_limit(Ep_vertex, sin2, x_cut, flags.tails_on, ELASTIC_MARGIN)
        I_inner = 0.0
        if E_max > E_min:
            bt = bc.b * self.state.t_before
            u_min = pow((E_beam - E_max) / E_beam, bt)
            u_max = pow((E_beam - E_min) / E_beam, bt)
            I_inner, _ = adaptive_simpson(self.new_integrand_E_inner, u_min, u_max, tolerance_inner)
        return I_inner / norm

    def new_integrand_E_inner(self, u):
        """[EXTERNI5NEW] inner integrand of I4 over u = y_before^(bt_b): phi(y_b) phi(y_a)
        sigma_int(E, E')/norm.  The E'-side weight phi(y_a) uses a variable that is never set
        in the Fortran (y_a = 0, phi = 1 + F(Z)): defect B32/B33; fixes.b32_b33_extern_ep_weight
        uses the correct weight phi(y_a)/(1-y_a)."""
        k, bc = self.kin, self.brems_constants
        bt = bc.b * self.state.t_before
        y = _y_from_u(u, bt)
        k.E_vertex = k.E_beam * (1.0 - y)
        sigma_internal = self.internal.sigma_radiated(k.E_vertex, self.outer_Ep_vertex, k.theta_deg)
        norm = bremsstrahlung_normalization(bt, bc.F_Z)
        brems_before, bc.F_Z, bc.b = bremsstrahlung_spectrum(y, k.Z_eff)
        if not self.ctx.fixes.b32_b33_extern_ep_weight:
            brems_after, bc.F_Z, bc.b = bremsstrahlung_spectrum(self._y_ep_never_set, k.Z_eff)   # = 1 + F(Z)
        else:
            # E'-side density I(E', E_p, t_a) dE' = phi(y)/(1-y) du / norm, y = 1 - E_p/E'
            brems_after, bc.F_Z, bc.b = bremsstrahlung_spectrum(self._y_after_current, k.Z_eff)
            brems_after = brems_after / (1.0 - self._y_after_current)
        return self._apply_beam_depolarization(brems_before * brems_after * sigma_internal / norm)

    # ====================================================================================
    # extern.f (external_code = 1, the older version)
    # ====================================================================================
    def sigma_external_old_after_only(self, t_after):
        """[EXTERN1] radiator only after the scattering (t_before = 0); E' integral with
        Runge-Kutta."""
        flags = self.ctx.flags
        k, bc = self.kin, self.brems_constants
        E_beam, E_prime, theta_deg, Z_eff, x_cut = k.E_beam, k.E_prime, k.theta_deg, k.Z_eff, k.x_cut
        tolerance, first_step, min_step = 5.0e-5, 0.01, 1.0e-30   # Runge-Kutta settings
        soft_cut = self._begin_convolution(0.0, t_after)
        sin2 = _sin2_half(theta_deg)
        energy_loss_probability(E_beam, E_prime, t_after, Z_eff, False, bc)   # sets F(Z), b
        # P_after with the full Tsai normalisation 1/Gamma(1+bt) (cancels in the ratio)
        bt = bc.b * t_after
        gamma_factor = 1.0 / tgamma(1.0 + bt)   # Fortran intrinsic GAMMA
        prob_soft_after = _soft_probability(soft_cut / E_prime, bt, bc.F_Z, gamma_factor)
        sigma_internal = self.internal.sigma_radiated(E_beam, E_prime, theta_deg)
        I1 = sigma_internal * prob_soft_after
        Ep_max = _Ep_upper_limit(E_beam, sin2, x_cut, flags.tails_on, 0.0)
        Ep_min = E_prime + soft_cut
        I2 = 0.0
        if Ep_max > Ep_min:
            I2 = self.runge_kutta.integrate(self.integrand_Ep, I2, Ep_min, Ep_max, tolerance, first_step, min_step)
        return I1 + I2

    def sigma_external_old(self, t_before, t_after):
        """[EXTERN2] radiators before and after: I1..I4, with I4 integrated over (W^2, Q^2)."""
        flags = self.ctx.flags
        k, bc = self.kin, self.brems_constants
        E_beam, E_prime, theta_deg, Z_eff, x_cut = k.E_beam, k.E_prime, k.theta_deg, k.Z_eff, k.x_cut
        # Runge-Kutta settings; the W^2 < W2_split = 1 GeV^2 part of I4 (elastic/quasi-elastic
        # region) uses the finer tolerance_inner
        tolerance_inner, tolerance, first_step, min_step, W2_split = 3.0e-6, 5.0e-5, 0.01, 1.0e-30, 1.0
        soft_cut = self._begin_convolution(t_before, t_after)
        elastic_margin = ELASTIC_MARGIN
        sin2 = _sin2_half(theta_deg)
        energy_loss_probability(E_beam, E_beam / 2.0, t_before, Z_eff, False, bc)   # F(Z), b

        def prob_soft(t, E):
            bt = bc.b * t
            return _soft_probability(soft_cut / E, bt, bc.F_Z, 1.0 / tgamma(1.0 + bt))
        prob_soft_before = prob_soft(t_before, E_beam)
        # (PROBTOT_E, PROBTOT_EP: computed but unused in the Fortran)
        prob_soft_after = prob_soft(t_after, E_prime)

        sigma_internal = self.internal.sigma_radiated(E_beam, E_prime, theta_deg)
        I1 = sigma_internal * prob_soft_before * prob_soft_after
        # I2: E' integrated
        Ep_max = _Ep_upper_limit(E_beam, sin2, x_cut, flags.tails_on, elastic_margin)
        Ep_min = E_prime + soft_cut
        I2 = 0.0
        if Ep_max > Ep_min:
            I2, _ = adaptive_simpson(self.integrand_Ep, Ep_min, Ep_max, tolerance)
        I2 = I2 * prob_soft_before
        # I3: E integrated
        E_max = E_beam - soft_cut
        E_min = _E_lower_limit(E_prime, sin2, x_cut, flags.tails_on, elastic_margin)
        I3 = 0.0
        if E_max > E_min and prob_soft_after > MIN_SOFT_PROBABILITY:   # integrated downwards "for improved accuracy"
            I3 = self.runge_kutta.integrate(self.old_integrand_E, I3, E_max, E_min, tolerance, first_step, min_step)
        I3 = -(I3 * prob_soft_after)
        # I4: both integrated, over (W^2, Q^2) of the vertex instead of (E, E')
        W2_min = proton_mass * proton_mass + elastic_margin
        W2_max = (proton_mass * proton_mass + 2.0 * proton_mass * ((E_beam - soft_cut) - (E_prime + soft_cut))
                  - 4.0 * (E_beam - soft_cut) * (E_prime + soft_cut) * sin2)
        if not flags.tails_on:
            W2_min = _W2_cut_at_Ep(E_prime, sin2, x_cut)
        I4 = I4_high = 0.0
        if flags.external_peaking:
            I4 = I2 * I3 / I1   # peaking estimate
        else:
            rk, f4 = self.runge_kutta, self.old_integrand_W2
            if W2_split < W2_max:
                I4 = rk.integrate(f4, I4, W2_min, W2_split, tolerance_inner, first_step, min_step)
                I4_high = rk.integrate(f4, I4_high, W2_split, W2_max, tolerance, first_step, min_step)
            else:
                I4 = rk.integrate(f4, I4, W2_min, W2_max, tolerance_inner, first_step, min_step)
        I4 = I4 + I4_high
        return I1 + I2 + I3 + I4

    def integrand_Ep(self, Ep):
        """[EXTERNI2] E' integrand in the direct variable: I(E', E_p, t_a) sigma_int(E_s, E')
        (used by both versions)."""
        k = self.kin
        sigma_internal = self.internal.sigma_radiated(k.E_beam, Ep, k.theta_deg)
        brems = energy_loss_probability(Ep, k.E_prime, self.state.t_after, k.Z_eff, False, self.brems_constants)
        return brems * sigma_internal

    def old_integrand_E(self, E):
        """[EXTERNI3] E integrand in the direct variable: I(E_s, E, t_b) sigma_int(E, E_p)
        (x beam polarization factor)."""
        k = self.kin
        k.E_vertex = E
        sigma_internal = self.internal.sigma_radiated(k.E_vertex, k.E_prime, k.theta_deg)
        brems = energy_loss_probability(k.E_beam, k.E_vertex, self.state.t_before, k.Z_eff, False,
                                        self.brems_constants)
        return self._apply_beam_depolarization(brems * sigma_internal)

    def old_integrand_W2(self, W2_value):
        """[EXTERNI4] outer integrand of I4 over the vertex W^2: inner integral over Q^2."""
        flags = self.ctx.flags
        k = self.kin
        tolerance_inner, tiny = 5.0e-5, 1.0e-14
        self.state.W2 = W2 = W2_value
        sin2 = _sin2_half(k.theta_deg)
        E_vertex_max = k.E_beam - self.state.soft_cut
        Ep_vertex_min = k.E_prime + self.state.soft_cut
        # Q^2 range allowed at this W^2 for E <= E_s - Delta and E' >= E_p + Delta
        I_inner = 0.0
        Q2_min = (proton_mass * proton_mass - 2.0 * proton_mass * Ep_vertex_min - W2) / (
            1.0 - proton_mass / (2.0 * Ep_vertex_min * sin2))
        Q2_max = (proton_mass * proton_mass + 2.0 * proton_mass * E_vertex_max - W2) / (
            1.0 + proton_mass / (2.0 * E_vertex_max * sin2))
        if not flags.tails_on:
            Q2_cut = (W2 - proton_mass * proton_mass) / (1.0 / k.x_cut - 1.0)
            if Q2_cut < Q2_max:
                Q2_max = Q2_cut
        if math.fabs(Q2_max - Q2_min) > tiny:
            I_inner, _ = adaptive_simpson(self.old_integrand_Q2, Q2_min, Q2_max, tolerance_inner)
        return I_inner

    def old_integrand_Q2(self, Q2_value):
        """[EXTERNI5] inner integrand of I4 over the vertex Q^2 at fixed W^2: solves for the
        vertex (E, E') and returns I(E_s,E,t_b) I(E',E_p,t_a) sigma_int(E,E')/Jacobian."""
        k = self.kin
        Q2 = Q2_value
        W2 = self.state.W2
        sin2 = _sin2_half(k.theta_deg)
        # E - E' = nu = (W^2 + Q^2 - M^2)/(2M) and E E' = Q^2/(4 sin^2(theta/2))
        b_coef = (W2 + Q2 - proton_mass * proton_mass) / (2.0 * proton_mass)
        c_coef = Q2 / (4.0 * sin2)
        root = math.sqrt(b_coef * b_coef + 4.0 * c_coef)
        jacobian = 8.0 * proton_mass * sin2 * root   # d(W^2,Q^2)/d(E,E')
        k.E_vertex = 0.5 * (b_coef + root)
        Ep_vertex = 0.5 * (-b_coef + root)
        sigma_internal = self.internal.sigma_radiated(k.E_vertex, Ep_vertex, k.theta_deg)
        brems_before = energy_loss_probability(k.E_beam, k.E_vertex, self.state.t_before, k.Z_eff, False,
                                               self.brems_constants)
        brems_after = energy_loss_probability(Ep_vertex, k.E_prime, self.state.t_after, k.Z_eff, False,
                                              self.brems_constants)
        return self._apply_beam_depolarization(brems_before * brems_after * sigma_internal / jacobian)
