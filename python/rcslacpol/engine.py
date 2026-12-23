# engine.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: rcslacpol.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/driver/engine.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The RC calculation for a sequence of kinematic points, set up from a RunConfig.

Engine owns the model and RC objects (structure functions, internal RC, external RC, target
integration) and reproduces the per-point loop of the Fortran main program (rcslacpol.f
lines 230-330): set the kinematics, call the target integration (internal RC at the point +
external RC averaged over the vertex sampling), then form the radiated asymmetries and
corrections.  The result of each point is a PointResult (io/results.py).

Flow of one point (Engine.compute)::

    KinematicPoint (E, E', theta, x_cut)
      -> InternalRC.point              kinematics of the point
      -> TargetIntegration.integrate   Born, internal RC, external RC (vertex average)
      -> InternalRC.results row n      all cross sections of the point
      -> f_rc, A_rc, deltas            E143 Eq. (54) style corrections
      -> PointResult                   record for the writers

Points must be passed in input order: as in the Fortran, some model state (lazy tables,
caches, SAVEd values) carries over from one point to the next.

Plug-in point for a new structure-function model: ``model_factory(ctx, data_dir)`` returning
a models.StructureFunctionModel (None = the set chosen by models.model_set: StructureFunctions2012
by default, StructureFunctions2021 for "2021").
"""
import math

from . import constants
from .context import Context
from .fmath import div
from .io import config as cfgmod
from .io.fortran_format import read_I
from .io.kinematics import derive
from .io import results as R
from .models.sf2012 import StructureFunctions2012
from .models.sf2021 import StructureFunctions2021
from .rc.external_rc import ExternalRC
from .rc.internal_rc import InternalRC, PointResults
from .target.integration import FixedRadiators, make_target_integration

# selectable corrections: defect id -> Fixes attribute
FIX_IDS = {"B02": "b02_a2n_lowq2_scaling", "B03": "b03_ipol6_angle", "B18": "b18_he3_rr_weighting",
           "B22": "b22_b23_sekme_errors", "B23": "b22_b23_sekme_errors", "B25": "b25_yoni_f90sum",
           "B26": "b26_signp_xeff", "B28": "b28_sekme_he3_signp", "B32": "b32_b33_extern_ep_weight",
           "B33": "b32_b33_extern_ep_weight", "B38": "b38_eg1_exit_angle"}


def enable_fix(fixes, requested_id):
    """Enables the optional bug fix ``requested_id`` (e.g. "B38", case-insensitive; "all" =
    every one) in ``fixes``; returns False if the id has no selectable fix.  The default run
    reproduces the Fortran, bugs included; each fix is described in the Translation guide."""
    rid = requested_id.upper()
    if rid == "ALL":
        for attr in FIX_IDS.values():
            setattr(fixes, attr, True)
        return True
    if rid in FIX_IDS:
        setattr(fixes, FIX_IDS[rid], True)
        return True
    return False


class Engine:
    """Sets up models and RC for the run (reads the first data tables from ``data_dir``).
    Raises RuntimeError for an unknown fix id."""

    def __init__(self, cfg, data_dir, model_factory=None):
        # ---- state (the Fortran COMMON blocks) and the models, created in the Fortran order ----
        self.ctx = ctx = Context()
        if model_factory:
            self.sf_model = model_factory(ctx, data_dir)   # user-supplied model (plug-in)
        elif cfg.models.model_set == "2021":
            self.sf_model = StructureFunctions2021(ctx, data_dir,
                                                   old_fits_above_Q2_limit=cfg.models.old_fits_above_Q2_11)
        else:
            self.sf_model = StructureFunctions2012(ctx, data_dir)
        if self.sf_model is None:
            raise RuntimeError("the model factory returned no model")
        self.internal = InternalRC(ctx, self.sf_model)
        self.external = ExternalRC(ctx, self.internal)
        for fid in cfg.fixes:
            if not enable_fix(ctx.fixes, fid):
                raise RuntimeError(f"no selectable fix '{fid}' (see the Translation guide)")
        flags = ctx.flags
        point = self.internal.point
        self.internal.in_external_rc = True
        flags.do_polarized = True
        flags.do_unpolarized = True

        # ---- model and method codes of the 2012 code: taken verbatim from a legacy control
        #      file, otherwise translated from the typed settings of the TOML run file ----
        L = cfg.legacy
        from_ctl = L.from_control_file
        self.target_code = L.targ if from_ctl else cfgmod.legacy_target_code(cfg.target.material)
        self.polarization_type = L.poltype if from_ctl else cfgmod.legacy_poltype(cfg.target.polarization)
        self.experiment = L.experiment if from_ctl else cfgmod.legacy_experiment(cfg.geometry)
        flags.internal_peaking = cfg.rc.internal == "peaking"
        flags.external_peaking = cfg.rc.external == "peaking"
        point.target = self.target_code
        ctx.run_constants.fermi_momentum = cfg.target.fermi_momentum_GeV
        point.polarization_type = self.polarization_type
        flags.form_factor_model_code = L.iffmod
        flags.g2_model_code = L.ipol if from_ctl else cfgmod.G2_CODE[cfg.models.g2]
        flags.polarized_resonance_code = L.ipolres
        flags.pauli_suppression_code = L.ipauli if from_ctl else cfgmod.QE_SUPPRESSION_CODE[
            cfg.models.quasielastic_suppression]
        flags.dis_A1_model_code = L.ia1 if from_ctl else cfgmod.legacy_ia1(cfg.models)
        flags.external_code = L.iexternal if from_ctl else (1 if cfg.rc.external_code == "extern" else 2)
        flags.resonance_asymmetry_choice = L.asym_choice if from_ctl else cfgmod.legacy_asym_choice(cfg.models)
        flags.unpolarized_sf_choice = L.sf_choice if from_ctl else cfgmod.legacy_sf_choice(cfg.models)
        flags.legacy_nmc = L.nmc
        flags.suppress_resonances = cfg.models.suppress_resonances
        flags.legacy_bodek1 = L.bodek1
        flags.legacy_error = L.error
        flags.radiators_minus_5pct = L.targneg
        flags.radiators_plus_5pct = L.targpos
        flags.external_cut_test = L.deltest
        flags.external_Z_test = L.ztest
        flags.multi_soft_photons = cfg.rc.multi_soft_photons
        flags.radiator_scale = cfg.systematics.radiator_scale
        flags.external_soft_cut = cfg.systematics.external_soft_cut_GeV
        if self.polarization_type == "ARBI":
            point.target_spin_theta = cfg.target.spin_polar_deg * constants.deg_to_rad
            point.target_spin_phi = cfg.target.spin_azimuth_deg * constants.deg_to_rad

        # ---- settings hard-coded in the Fortran ----
        point.lepton = "ELEC"
        ctx.run_constants.integration_tolerance = cfg.numerics.integration_tolerance   # Fortran 1.0D-4
        ctx.run_constants.ode_first_step = cfg.numerics.ode_first_step   # first Runge-Kutta step (0.01)
        ctx.run_constants.ode_min_step = cfg.numerics.ode_min_step       # smallest step (1.0D-30)
        flags.tails_on = True
        flags.beam_depolarization = cfg.rc.beam_depolarization   # bremsstrahlung depolarization (.TRUE.)

        flags.experiment = self.experiment[:4]
        flags.target = self.target_code
        vertex_mode = 0
        if flags.experiment in ("E155", "E143", "EG1A", "EG1B"):
            # vertex sampling = 6th character of the experiment string, e.g. "E155_3" -> 3
            vertex_mode = read_I(self.experiment[5:6])   # READ(EXPERIMENT(6:6),'(I1)')
            if vertex_mode < 1 or vertex_mode > 4:
                vertex_mode = 1

        # ---- Van Orden Pauli-suppression model for the quasi-elastic tail (IPAULI = 4) ----
        if flags.pauli_suppression_code == 4:
            kf = ctx.run_constants.fermi_momentum
            if point.target == "ND3":
                self.sf_model.van_orden_init(1.0, 2.0, kf, 1)
            if point.target == "LID":
                self.sf_model.van_orden_init(1.0, 2.0, kf, 1)
            if point.target == "HE3":
                self.sf_model.van_orden_init(2.0, 3.0, kf, 1)

        # ---- target integration (radiator model + vertex sampling) selected by the geometry ----
        self.Z_eff = 0.0   # effective Z of the radiators for the external RC (/KINLIST/ Z)
        if not from_ctl and cfg.geometry.model == "fixed":
            # not in the Fortran: user-given radiators, single vertex (INTSIMPLE)
            self.target = FixedRadiators(ctx, self.internal, self.external, cfg.geometry.t_before_X0,
                                         cfg.geometry.t_after_X0)
            self.Z_eff = cfg.geometry.radiator_Z
        else:
            self.target, Z = make_target_integration(ctx, self.internal, self.external, flags.experiment,
                                                     vertex_mode, flags.external_Z_test)
            if Z is not None:
                self.Z_eff = Z
        if cfg.systematics.external_Z > 0.0:
            self.Z_eff = cfg.systematics.external_Z

        # beam and target polarization used in the Born and RC formulas (fixed in the Fortran):
        # the polarized cross sections are for P_beam P_target = -1
        point.lepton_polarization = -1.0
        point.target_polarization = 1.0
        self.Q2_out = 0.0   # Q^2 of the last integrated point (old value if nothing computed)
        self.n_points = 0   # points computed so far (= row of the results table)

    def has_target_integration(self):
        return self.target is not None

    def compute(self, inp):
        """Radiative corrections for the next point (io.kinematics.KinematicPoint); returns a
        PointResult.  Points must come in input order (see the module docstring)."""
        point = self.internal.point
        res = self.internal.results
        ext = self.external.kin

        # ---- kinematics of the point (rcslacpol.f, loop label 10); scattering_phi is in
        #      degrees from the input and converted to radians here (as the Fortran) ----
        point.E_beam = inp.E_GeV
        point.E_prime = inp.Eprime_GeV
        point.theta_deg = inp.theta_deg
        point.x_cut = inp.x_cut
        if self.polarization_type == "ARBI":
            point.scattering_phi = inp.phi_deg
        point.scattering_phi = point.scattering_phi * constants.deg_to_rad
        ext.E_beam, ext.E_prime, ext.x_cut, ext.theta_deg = point.E_beam, point.E_prime, point.x_cut, point.theta_deg
        self.n_points += 1
        if self.n_points >= PointResults.MAX_POINTS:
            raise RuntimeError("more than 499 kinematic points: split the kinematics (PRINPLOT arrays, defect B45)")
        self.internal.slot = self.n_points
        ext.Z_eff = self.Z_eff
        # internal RC at the point + external RC averaged over the vertex sampling
        if self.target is not None:
            self.Q2_out = self.target.integrate(self.n_points)

        # ---- fully radiated asymmetry and corrections (as the Fortran; IEEE divisions).
        #      In percent: delta_* = sigma_rad/sigma_Born - 1, asym_difference = A_Born - A_rad;
        #      f_rc = sigma_rad(no tails)/sigma_rad, A_rc = A_Born - A_rad/f_rc ----
        n = self.n_points
        res.asym_radiated_external[n] = div(res.radiated_pol[n], res.radiated_unpol[n])
        res.ratio_born_over_radiated_external[n] = div(res.asym_born[n], res.asym_radiated_external[n])
        if res.born_pol[n] != 0.0:
            res.delta_external_pol[n] = (res.radiated_pol[n] / res.born_pol[n] - 1.0) * 100.0
        res.delta_external_unpol[n] = (div(res.radiated_unpol[n], res.born_unpol[n]) - 1.0) * 100.0
        res.asym_difference_external[n] = (res.asym_born[n] - res.asym_radiated_external[n]) * 100.0
        res.f_rc_external[n] = div(res.radiated_unpol_no_tails[n], res.radiated_unpol[n])
        res.A_rc_external[n] = (res.asym_born[n] - div(res.asym_radiated_external[n], res.f_rc_external[n])) * 100.0
        if point.polarization_type == "TRAN" and self.ctx.flags.g2_model_code == 5:
            res.delta_internal_pol[n] = 0.0

        # ---- result record: legacy columns (test.out) and the typed PointResult ----
        out = R.PointResult()
        out.point = n
        L = out.legacy
        L.x = res.x[n]
        L.Q2 = self.Q2_out
        L.theta_deg = point.theta_deg
        L.E = inp.E_GeV   # the Fortran keeps ENERGY = E from before the integration
        L.A0 = res.asym_born[n]
        L.ARAD_I = res.asym_radiated_internal[n]
        L.RAT1_I = res.ratio_born_over_radiated_internal[n]
        L.ADIFF_I = res.asym_difference_internal[n]
        L.DELTA_I = res.delta_internal_unpol[n]
        L.DELTP_I = res.delta_internal_pol[n]
        L.ARAD_E = res.asym_radiated_external[n]
        L.RAT1_E = res.ratio_born_over_radiated_external[n]
        L.ADIFF_E = res.asym_difference_external[n]
        L.FRC_E = res.f_rc_external[n]
        L.ARC_E = res.A_rc_external[n]
        L.DELTA_E = res.delta_external_unpol[n]
        L.DELTP_E = res.delta_external_pol[n]
        L.SIGA = res.born_unpol[n]
        L.SIGELTAILA = res.elastic_tail_unpol[n]
        L.SIGQTAILA = res.quasielastic_tail_unpol[n]
        L.SIGINTAILA = res.inelastic_tail_unpol[n]
        L.SIGRADA = res.radiated_unpol[n]
        L.SIGRADANOTAIL = res.radiated_unpol_no_tails[n]
        L.SIGP = res.born_pol[n]
        L.SIGELTAILP = res.elastic_tail_pol[n]
        L.SIGQTAILP = res.quasielastic_tail_pol[n]
        L.SIGINTAILP = res.inelastic_tail_pol[n]
        L.SIGRADP = res.radiated_pol[n]

        nan = math.nan

        def ratio(a, b):
            return a / b if b != 0.0 else nan

        d = derive(inp)
        out.E_GeV, out.Eprime_GeV, out.theta_deg, out.phi_deg = inp.E_GeV, inp.Eprime_GeV, inp.theta_deg, inp.phi_deg
        out.x_cut = inp.x_cut
        out.nu_GeV = d.nu_GeV
        out.epsilon = d.epsilon
        if self.target is None:   # nothing computed (B43): only the kinematics are meaningful
            out.status |= R.NO_TARGET_INTEGRATION
            out.x, out.Q2_GeV2, out.W_GeV, out.y = d.x, d.Q2_GeV2, d.W_GeV, d.y
            for name in R.COLUMN_NAMES:
                if (name.startswith(("sigma", "tail", "A_", "delta", "t_")) or name == "f_rc"):
                    setattr(out, name, nan)
            return out
        out.x = res.x[n]
        out.Q2_GeV2 = self.Q2_out
        W2 = constants.nucleon_mass * constants.nucleon_mass + self.Q2_out * (div(1.0, out.x) - 1.0)
        out.W_GeV = math.sqrt(W2) if W2 > 0.0 else nan
        out.y = res.y[n]
        dg = self.target.diagnostics
        out.t_before_X0 = dg.t_before_sum / dg.n_vertices if dg.n_vertices else nan
        out.t_after_X0 = dg.t_after_sum / dg.n_vertices if dg.n_vertices else nan
        out.sigma_born_unpol = res.born_unpol[n]
        out.sigma_born_pol = res.born_pol[n]
        out.A_born = ratio(res.born_pol[n], res.born_unpol[n])
        out.delta_vertex_vacuum = res.delta_vr[n]
        out.tail_elastic_unpol = res.elastic_tail_unpol[n]
        out.tail_elastic_pol = res.elastic_tail_pol[n]
        out.tail_quasielastic_unpol = res.quasielastic_tail_unpol[n]
        out.tail_quasielastic_pol = res.quasielastic_tail_pol[n]
        out.tail_inelastic_unpol = res.inelastic_tail_unpol[n]
        out.tail_inelastic_pol = res.inelastic_tail_pol[n]
        out.sigma_int_unpol = dg.sigma_int_unpol
        out.sigma_int_pol = dg.sigma_int_pol
        out.A_int = ratio(dg.sigma_int_pol, dg.sigma_int_unpol)
        out.sigma_rad_unpol = res.radiated_unpol[n]
        out.sigma_rad_pol = res.radiated_pol[n]
        out.A_rad = ratio(res.radiated_pol[n], res.radiated_unpol[n])
        frc_computed = inp.x_cut < 1.0   # fully_radiated() computes it only then (else old value, B15)
        out.sigma_rad_unpol_no_tails = res.radiated_unpol_no_tails[n] if frc_computed else nan
        if not frc_computed:
            out.status |= R.FRC_NOT_COMPUTED
        out.delta_unpol_int = ratio(dg.sigma_int_unpol, res.born_unpol[n]) - 1.0
        out.delta_pol_int = ratio(dg.sigma_int_pol, res.born_pol[n]) - 1.0
        out.delta_unpol = ratio(res.radiated_unpol[n], res.born_unpol[n]) - 1.0
        out.delta_pol = ratio(res.radiated_pol[n], res.born_pol[n]) - 1.0
        if res.born_pol[n] == 0.0:
            out.status |= R.POLARIZED_BORN_ZERO
        out.f_rc = ratio(out.sigma_rad_unpol_no_tails, res.radiated_unpol[n]) if frc_computed else nan
        out.A_rc_additive = out.A_born - out.A_rad
        out.A_rc_with_frc = out.A_born - div(out.A_rad, out.f_rc)
        if not all(math.isfinite(v) for v in (out.sigma_born_unpol, out.sigma_rad_unpol, out.A_rad,
                                              out.sigma_int_unpol)):
            out.status |= R.NON_FINITE
        return out
