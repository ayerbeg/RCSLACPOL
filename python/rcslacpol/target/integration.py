# integration.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: rcslacpol.f, inte143.f, inte155.f, integ1.f, integ1b.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/target/target_integration.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Fully radiated cross section of one kinematic point, averaged over the target: the INTxxx
routines and RADCROSS of the Fortran.

For one kinematic point, integrate()

1. computes the Born and internally radiated cross sections at the point
   (InternalRC.sigma_radiated() with in_external_rc = False; results in row point_index of
   the results table), then
2. obtains the radiation lengths before/after the vertex (t_before, t_after) from the target
   model, for one vertex or for a grid of vertices in the cell, and calls fully_radiated()
   for each,
3. stores the (averaged) fully radiated cross sections in radiated_unpol,
   radiated_unpol_no_tails and radiated_pol of row point_index.

fully_radiated() (Fortran RADCROSS) chooses the external convolution: with material before
the vertex the double convolution, otherwise the "after only" one; the old (external_code
= 1) or new (2) external code.

Vertex sampling (vertex_mode, Fortran IMODE; E143, E155, EG1 only):

* 1  one vertex at the cell centre;
* 2  n_z_steps (10) vertices along the axis;
* 3  one z, rings of radius 0..r_max with 8 x (ring index) points each (n_r_steps = 7);
* 4  the rings at each of the n_z_steps z positions.

The fully radiated cross sections are averaged with equal weights.

Fortran correspondence: INTSIMPLE = FixedRadiators, INTE142 = TargetE142, INTE154 =
TargetE154, INTE143 = TargetE143, INTE155 = TargetE155, INTEG1/INTEG1B = TargetEG1.  Each
class keeps the SAVEd locals of its Fortran routine: notably the cross section without
tails, which RADCROSS does not set when x_cut >= 1 (defect B15), the spectrometer selection
(kept from the previous point outside the angle windows, B38) and n_z_steps (set to 1 for
good by vertex_mode 3).
"""
from math import fabs, cos, sin

from .. import constants
from .radiators import RadiatorE143, RadiatorE155, RadiatorEG1

pi = constants.pi


class fixed_radiators:
    """Radiators of the targets without a geometric model [Fortran names] (a namespace)."""
    e80_t_before = 0.04294   # [TB = 0.04294D0] E80/E130
    e80_t_after = 0.04414    # [TA = 0.04414D0] E80/E130
    # E142 (INTE142): t_after and length [cm] of the four segments of the 3He cell
    e142_t_after_4p5deg = (0.29, 0.16, 0.085, 0.001)            # [TA4]
    e142_segment_length_4p5deg = (0.645, 2.055, 16.35, 10.95)   # [TLEN4]
    e142_t_after_7deg = (0.40, 0.27, 0.055, 0.001)              # [TA7]
    e142_segment_length_7deg = (2.85, 5.61, 14.52, 7.02)        # [TLEN7]
    # E154 (INTE154): REAL*8 DATA initialised with REAL*4 constants (no D exponent; double here)
    e154_t_before_15deg, e154_t_after_15deg = 0.0064, 0.0485     # [TB15, TA15] "for Shapiro"
    e154_t_before_18deg, e154_t_after_18deg = 0.0064, 0.0430     # [TB18, TA18]
    e154_t_before_35deg, e154_t_after_35deg = 0.00773, 0.04436   # [TB35, TA35] "for A_1 target"
    e154_t_before_45deg, e154_t_after_45deg = 0.00758, 0.03541   # [TB45, TA45]


class PointDiagnostics:
    """Per-point diagnostics collected for the output record (not in the Fortran; they do
    not influence any computed number)."""
    __slots__ = ("sigma_int_unpol", "sigma_int_pol", "t_before_sum", "t_after_sum", "n_vertices")

    def __init__(self):
        self.sigma_int_unpol = 0.0   # internally radiated unpolarized cross section [nb/sr/GeV]
        self.sigma_int_pol = 0.0     # internally radiated polarized cross section [nb/sr/GeV]
        self.t_before_sum = 0.0      # sum of the (scaled) t_b of all vertex evaluations [X0]
        self.t_after_sum = 0.0       # sum of the (scaled) t_a of all vertex evaluations [X0]
        self.n_vertices = 0          # number of vertex evaluations (cached ones included)


class TargetIntegration:
    """Base class: one target configuration (see the module docstring)."""

    def __init__(self, ctx, internal, external):
        self.ctx = ctx
        self.internal = internal
        self.external = external
        self.diagnostics = PointDiagnostics()
        # last fully_radiated() results (SAVEd locals of the Fortran routines)
        self.sig_unpol = self.sig_unpol_no_tails = self.sig_pol = 0.0

    def integrate(self, point_index):
        """Radiates point ``point_index`` (row of the results table, 1..499) for the current
        kinematics in internal.point and returns its Q^2 (Fortran INTxxx(..., NPTS, Q2OUT))."""
        raise NotImplementedError

    # ---- shared pieces ------------------------------------------------------------------
    def internal_at_point(self, point_index):
        """Common first step: internal RC at the point (row point_index); afterwards the
        external-RC calls write to the scratch row 500.  Returns Q^2."""
        flags, inrc = self.ctx.flags, self.internal
        self.diagnostics = d = PointDiagnostics()
        inrc.slot = point_index
        flags.do_polarized = True
        flags.do_unpolarized = True
        inrc.in_external_rc = False   # "turn off momentarily": internal RC only, row point_index
        inrc.sigma_radiated(inrc.point.E_beam, inrc.point.E_prime, inrc.point.theta_deg)
        Q2_out = inrc.point.Q2
        # Diagnostics (not in the Fortran): the internally radiated cross sections of the row
        # are overwritten below by the fully radiated ones, so keep a copy for the output.
        d.sigma_int_unpol = inrc.results.radiated_unpol[point_index]
        d.sigma_int_pol = inrc.results.radiated_pol[point_index]
        inrc.in_external_rc = True
        inrc.slot = 500   # the sigma_radiated() calls of the external RC use the scratch row 500
        return Q2_out

    def radiator_multiplier(self):
        """Factor applied to t_before, t_after: 0.95 / 1.05 with radiators_minus/plus_5pct
        (TARGNEG/TARGPOS, systematics), otherwise flags.radiator_scale (1 = nominal)."""
        flags = self.ctx.flags
        multiplier = flags.radiator_scale
        if flags.radiators_minus_5pct or flags.radiators_plus_5pct:
            if flags.radiators_minus_5pct:
                multiplier = 0.95
            if flags.radiators_plus_5pct:
                multiplier = 1.05
        return multiplier

    def note_radiators(self, t_before, t_after):
        d = self.diagnostics
        d.t_before_sum += t_before
        d.t_after_sum += t_after
        d.n_vertices += 1

    def fully_radiated(self, t_before, t_after):
        """[RADCROSS] internally + externally radiated cross sections [nb/(sr GeV)] for the
        radiators t_before, t_after (scaled by radiator_multiplier()), stored in sig_unpol,
        sig_unpol_no_tails (only if x_cut < 1: otherwise the old value stays, B15) and
        sig_pol."""
        flags, ext = self.ctx.flags, self.external
        multiplier = self.radiator_multiplier()
        tb = t_before * multiplier
        ta = t_after * multiplier
        self.note_radiators(tb, ta)
        x_cut = self.internal.point.x_cut
        code = flags.external_code
        if t_before > 0.0:   # full external calculation (radiators before and after the vertex)
            def run():
                if code == 1:
                    return ext.sigma_external_old(tb, ta)
                if code == 2:
                    return ext.sigma_external_new(tb, ta)
                return None
        else:                # external radiation after the scattering only
            def run():
                if code == 1:
                    return ext.sigma_external_old_after_only(ta)
                if code == 2:
                    return ext.sigma_external_new_after_only(ta)
                return None
        flags.do_polarized = False
        flags.do_unpolarized = True
        r = run()
        if r is not None:
            self.sig_unpol = r
        if x_cut < 1.0:   # same without the radiative tails (for the dilution FRC)
            flags.tails_on = False
            r = run()
            if r is not None:
                self.sig_unpol_no_tails = r
            flags.tails_on = True
        flags.do_polarized = True
        flags.do_unpolarized = False
        r = run()
        if r is not None:
            self.sig_pol = r

    def store(self, point_index, unpol, unpol_no_tails, pol):
        res = self.internal.results
        res.radiated_unpol[point_index] = unpol
        res.radiated_unpol_no_tails[point_index] = unpol_no_tails
        res.radiated_pol[point_index] = pol

    def store_last(self, point_index):
        self.store(point_index, self.sig_unpol, self.sig_unpol_no_tails, self.sig_pol)


class FixedRadiators(TargetIntegration):
    """[INTSIMPLE] fixed radiators for every point (E80/E130: t_before = 0.04294, t_after =
    0.04414; or the user's geometry with radiator model "fixed")."""

    def __init__(self, ctx, internal, external, t_before, t_after):
        super().__init__(ctx, internal, external)
        self.t_before, self.t_after = t_before, t_after

    def integrate(self, point_index):
        Q2_out = self.internal_at_point(point_index)
        self.fully_radiated(self.t_before, self.t_after)
        self.store_last(point_index)
        return Q2_out


class TargetE142(TargetIntegration):
    """[INTE142] E142 3He glass cell: t_before = 0; four segments of the target length with
    their own t_after, averaged with the segment length as weight (4.5 and 7 deg arms)."""
    t_after_4p5deg = fixed_radiators.e142_t_after_4p5deg
    segment_length_4p5deg = fixed_radiators.e142_segment_length_4p5deg
    t_after_7deg = fixed_radiators.e142_t_after_7deg
    segment_length_7deg = fixed_radiators.e142_segment_length_7deg

    def __init__(self, ctx, internal, external):
        super().__init__(ctx, internal, external)
        self.t_after = self.segment_length = 0.0   # SAVEd: kept outside the angle windows

    def integrate(self, point_index):
        t_before = 0.0
        total_length = sum_unpol = sum_unpol_no_tails = sum_pol = 0.0
        Q2_out = self.internal_at_point(point_index)
        theta_deg = self.internal.point.theta_deg
        for iz in range(4):
            if theta_deg < 5.5:
                self.t_after, self.segment_length = self.t_after_4p5deg[iz], self.segment_length_4p5deg[iz]
            elif 5.5 < theta_deg < 8.5:
                self.t_after, self.segment_length = self.t_after_7deg[iz], self.segment_length_7deg[iz]
            total_length = total_length + self.segment_length
            self.fully_radiated(t_before, self.t_after)
            sum_unpol = sum_unpol + self.sig_unpol * self.segment_length
            sum_unpol_no_tails = sum_unpol_no_tails + self.sig_unpol_no_tails * self.segment_length
            sum_pol = sum_pol + self.sig_pol * self.segment_length
        self.store(point_index, sum_unpol / total_length, sum_unpol_no_tails / total_length, sum_pol / total_length)
        return Q2_out


class TargetE154(TargetIntegration):
    """[INTE154] E154 3He target: fixed (t_before, t_after) per spectrometer angle.  The
    angle windows (15-16, 18-19, 34.5-35.5, 44.5-45.5 deg) are not the E154 angles (defect
    B44)."""

    def integrate(self, point_index):
        F = fixed_radiators
        Q2_out = self.internal_at_point(point_index)
        theta_deg = self.internal.point.theta_deg
        if 15.0 < theta_deg < 16.0:
            t_before, t_after = F.e154_t_before_15deg, F.e154_t_after_15deg
        elif 18.0 < theta_deg < 19.0:
            t_before, t_after = F.e154_t_before_18deg, F.e154_t_after_18deg
        elif 34.5 < theta_deg < 35.5:
            t_before, t_after = F.e154_t_before_35deg, F.e154_t_after_35deg
        elif 44.5 < theta_deg < 45.5:
            t_before, t_after = F.e154_t_before_45deg, F.e154_t_after_45deg
        else:
            t_before, t_after = 0.0, 0.0
            print(" rcslacpol: bad scattering angle in INTE154")
        self.fully_radiated(t_before, t_after)
        self.store_last(point_index)
        return Q2_out


class VertexGridTarget(TargetIntegration):
    """Common state of the targets averaged over a vertex grid (INTE143, INTE155, INTEG1/1B)."""
    n_r_steps = 7          # [NRSTEP] rings
    points_per_ring = 8    # [IDEN]

    def __init__(self, ctx, internal, external, vertex_mode):
        super().__init__(ctx, internal, external)
        self.vertex_mode = vertex_mode   # [IMODE] vertex sampling, see the module docstring
        self.n_z_steps = 10              # [NZSTEP] DATA 10; set to 1 for good by vertex_mode 3
        self.spectrometer = 0            # [J] spectrometer chosen from the angle (SAVEd)
        self.theta_h = 0.0               # [THET] horizontal exit angle for the radiator model (SAVEd)
        self.t_after, self.t_before = 0.0, 0.026   # [TA, TB] last radiator values (DATA TB = 0.026)
        self.store_result = False        # [SAVE] the last result was computed, not taken from the cache
        # cache of fully_radiated() over (t_before, t_after) used by the ring grids (up to 50)
        self.cache_sig_unpol = [0.0] * 51
        self.cache_sig_pol = [0.0] * 51
        self.cache_sig_unpol_no_tails = [0.0] * 51
        self.cache_t_before = [0.0] * 51
        self.cache_t_after = [0.0] * 51

    def fully_radiated_cached(self, n_cached):
        """fully_radiated() or a cached result if (t_before, t_after) agree within 1e-5
        (REAL*4 constant) with one of the first n_cached entries."""
        for k in range(1, n_cached + 1):
            if fabs(self.cache_t_before[k] - self.t_before) < 0.00001 and \
                    fabs(self.cache_t_after[k] - self.t_after) < 0.00001:
                m = self.radiator_multiplier()
                self.note_radiators(self.t_before * m, self.t_after * m)   # diagnostics only
                self.sig_unpol = self.cache_sig_unpol[k]
                self.sig_unpol_no_tails = self.cache_sig_unpol_no_tails[k]
                self.sig_pol = self.cache_sig_pol[k]
                self.store_result = False
                return
        self.store_result = True
        self.fully_radiated(self.t_before, self.t_after)

    def _accumulate_cached(self, n_cached, sums):
        """One ring-grid vertex: cached fully_radiated(), add to sums, store in the cache.
        Returns the new n_cached."""
        self.fully_radiated_cached(n_cached)
        sums[0] = sums[0] + self.sig_unpol
        sums[1] = sums[1] + self.sig_unpol_no_tails
        sums[2] = sums[2] + self.sig_pol
        if self.store_result:
            if n_cached < 50:
                n_cached = n_cached + 1
            self.cache_t_before[n_cached] = self.t_before
            self.cache_t_after[n_cached] = self.t_after
            self.cache_sig_unpol[n_cached] = self.sig_unpol
            self.cache_sig_unpol_no_tails[n_cached] = self.sig_unpol_no_tails
            self.cache_sig_pol[n_cached] = self.sig_pol
        return n_cached

    # ---- the vertex grids (vertex_mode 1, 2, >= 3), shared by INTE143, INTE155, INTEG1 ----
    # radiate(...) sets self.t_before, self.t_after from the radiator model for one vertex.
    def _integrate_single_vertex(self, point_index, radiate):
        """vertex_mode 1: one vertex."""
        radiate()
        self.fully_radiated(self.t_before, self.t_after)
        self.store_last(point_index)

    def _integrate_along_axis(self, point_index, z_start, length, radiate):
        """vertex_mode 2: n_z_steps vertices on the axis, at the centres of equal steps of
        ``length`` from z_start; equal weights.  radiate(z)."""
        sums = [0.0, 0.0, 0.0]
        dz = length / float(self.n_z_steps)
        for iz in range(1, self.n_z_steps + 1):
            z_vertex = z_start + dz / 2.0 + float(iz - 1) * dz
            radiate(z_vertex)
            self.fully_radiated(self.t_before, self.t_after)
            sums[0] = sums[0] + self.sig_unpol
            sums[1] = sums[1] + self.sig_unpol_no_tails
            sums[2] = sums[2] + self.sig_pol
        n = float(self.n_z_steps)
        self.store(point_index, sums[0] / n, sums[1] / n, sums[2] / n)

    def _integrate_over_rings(self, point_index, z_start, length, r_max, cache_label, radiate):
        """vertex_mode >= 3: at each z (one z for mode 3), rings of radius 0..r_max with
        points_per_ring x (ring index) points, through the cache of fully_radiated();
        radiate(r, z, phi) returns False for a vertex to skip (raster cut).  Equal weights
        over the vertices used (INTE143 computes their number as NZSTEP (1 + IDEN NRSTEP
        (NRSTEP-1)/2): the same number)."""
        if self.vertex_mode == 3:
            self.n_z_steps = 1
        dz = length / float(self.n_z_steps)
        n_points_total = 0
        sums = [0.0, 0.0, 0.0]
        for iz in range(1, self.n_z_steps + 1):
            z_vertex = z_start + dz / 2.0 + float(iz - 1) * dz
            n_cached = 0
            dr = r_max / float(self.n_r_steps - 1)
            for ir in range(1, self.n_r_steps + 1):
                r_vertex = float(ir - 1) * dr
                n_points_ring = self.points_per_ring * (ir - 1) if ir > 1 else 1
                for ipt in range(1, n_points_ring + 1):
                    phi_vertex = 2.0 * pi * float(ipt - 1) / float(n_points_ring)
                    if not radiate(r_vertex, z_vertex, phi_vertex):
                        continue   # vertex outside the raster (GO TO 55)
                    n_points_total = n_points_total + 1
                    n_cached = self._accumulate_cached(n_cached, sums)
            print(f" {cache_label}= {n_cached:3d}")
        n = float(n_points_total)
        self.store(point_index, sums[0] / n, sums[1] / n, sums[2] / n)


class TargetE143(VertexGridTarget):
    """[INTE143] E143 target with RadiatorE143 (aluminium holder); r_max = 1.2 cm."""
    r_max = 1.2                 # [RMAX] outer ring radius [cm]
    cell_length = 3.0           # [3.] length of the vertex grid [cm]
    t_after_default, t_after_4p5deg, t_after_7deg = 0.044, 0.047, 0.040   # [0.044, TA4, TA7]

    def integrate(self, point_index):
        Q2_out = self.internal_at_point(point_index)
        p = self.internal.point
        theta_deg, theta_rad = p.theta_deg, p.theta_rad
        self.t_after = self.t_after_default
        if 4.0 < theta_deg < 5.0:
            self.spectrometer, self.theta_h, self.t_after = 1, theta_rad, self.t_after_4p5deg
        elif 6.5 < theta_deg < 7.5:
            self.spectrometer, self.theta_h, self.t_after = 2, -theta_rad, self.t_after_7deg
        material = 1 if p.target == "ND3" else 2

        def radiate(r, z, phi):
            self.t_after, self.t_before = RadiatorE143.radiation_lengths(r, z, phi, self.theta_h, 0.0, material,
                                                                         self.spectrometer, 'A')
            return True

        if self.vertex_mode == 1:
            self._integrate_single_vertex(point_index, lambda: radiate(0.0, 1.5, 0.0))
        elif self.vertex_mode == 2:
            self._integrate_along_axis(point_index, 0.0, self.cell_length, lambda z: radiate(0.0, z, 0.0))
        elif self.vertex_mode >= 3:
            self._integrate_over_rings(point_index, 0.0, self.cell_length, self.r_max, "KSAVE", radiate)
        return Q2_out


class TargetE155(VertexGridTarget):
    """[INTE155] E155/E155x target with RadiatorE155; r_max = 1.2 cm, elliptical raster cut
    for the 10.5 deg spectrometer."""
    r_max = 1.2                 # [RMAX] outer ring radius [cm]
    cell_length = 3.0           # [3.] length of the vertex grid [cm]
    t_after_default, t_after_2p75deg, t_after_other = 0.044, 0.047, 0.040   # [0.044, TA2, TA5]
    raster_half_x, raster_half_y = 0.8, 1.2   # 10.5 deg: elliptical raster cut [cm]

    def __init__(self, ctx, internal, external, vertex_mode):
        super().__init__(ctx, internal, external, vertex_mode)
        self.radiator = RadiatorE155()

    def integrate(self, point_index):
        x_beam_offset = y_beam_offset = 0.0
        Q2_out = self.internal_at_point(point_index)
        p = self.internal.point
        theta_deg, theta_rad = p.theta_deg, p.theta_rad
        self.t_after = self.t_after_default
        if 2.0 < theta_deg < 3.5:      # 2.75 deg spectrometer
            self.spectrometer, self.theta_h, self.t_after = 1, -theta_rad, self.t_after_2p75deg
        elif 4.5 < theta_deg < 6.5:    # 5.5 deg
            self.spectrometer, self.theta_h, self.t_after = 2, theta_rad, self.t_after_other
        elif 7.5 < theta_deg < 13.5:   # 10.5 deg
            self.spectrometer, self.theta_h, self.t_after = 3, -theta_rad, self.t_after_other
        material = 1 if p.target in ("ND3", "LID") else 2
        tail_piece_window = proton_coil_set = deuteron_coil_set = 2
        # PHIA: the Fortran passes the REAL*4 constant `0.` to a REAL*8 dummy (defect B20);
        # the 2012 build and the rebuild both read 0 there.
        phi_out = 0.0

        def radiate(r, z, phi):
            self.t_after, self.t_before = self.radiator.radiation_lengths(
                r, z, phi, self.theta_h, phi_out, x_beam_offset, y_beam_offset, material, self.spectrometer,
                tail_piece_window, proton_coil_set, deuteron_coil_set)
            return True

        def radiate_in_raster(r, z, phi):
            if self.spectrometer == 3:   # 10.5 deg: elliptical cut on the beam raster
                x_vertex = r * cos(phi)
                y_vertex = r * sin(phi)
                raster_ellipse = ((x_vertex / self.raster_half_x) * (x_vertex / self.raster_half_x)
                                  + (y_vertex / self.raster_half_y) * (y_vertex / self.raster_half_y))
                if x_vertex < 0.0 and raster_ellipse >= 1.0:
                    return False
            return radiate(r, z, phi)

        if self.vertex_mode == 1:
            self._integrate_single_vertex(point_index, lambda: radiate(0.0, 1.5, 0.0))
        elif self.vertex_mode == 2:
            self._integrate_along_axis(point_index, 0.0, self.cell_length, lambda z: radiate(0.0, z, 0.0))
        elif self.vertex_mode >= 3:
            self._integrate_over_rings(point_index, 0.0, self.cell_length, self.r_max, "LSAVE", radiate_in_raster)
        return Q2_out


class TargetEG1(VertexGridTarget):
    """[INTEG1 / INTEG1B] CLAS EG1a/EG1b target with RadiatorEG1; r_max = 0.7 cm.  The exit
    angle passed to the radiator model is never set in the Fortran (0, defect B38)."""
    r_max = 0.7                 # [RMAX] raster radius [cm] (cell radius 0.73 cm)
    cell_length = 1.0           # [1.] length of the vertex grid [cm]
    z_cell_center = -55.0       # [-55.] cell centre in the CLAS frame [cm]

    def __init__(self, ctx, internal, external, vertex_mode, eg1b):
        super().__init__(ctx, internal, external, vertex_mode)
        self.radiator = RadiatorEG1(eg1b)

    def integrate(self, point_index):
        Q2_out = self.internal_at_point(point_index)
        p = self.internal.point
        # NOTE (defect B38): THET is never assigned in INTEG1/INTEG1B: the radiator model is
        # always evaluated for a track along the beam axis (THA = 0).  Reproduced (theta_h = 0).
        if self.ctx.fixes.b38_eg1_exit_angle:
            self.theta_h = p.theta_rad   # fix: real exit angle
        material = 1 if p.target == "ND3" else 2

        def radiate_xyz(x, y, z):
            self.t_after, self.t_before = self.radiator.radiation_lengths(x, y, z, self.theta_h, 0.0, material)

        def radiate(r, z, phi):
            radiate_xyz(r * cos(phi), r * sin(phi), z)
            return True

        z_start = self.z_cell_center - self.cell_length / 2.0
        if self.vertex_mode == 1:
            self._integrate_single_vertex(point_index, lambda: radiate_xyz(0.0, 0.0, self.z_cell_center))
        elif self.vertex_mode == 2:
            self._integrate_along_axis(point_index, z_start, self.cell_length, lambda z: radiate_xyz(0.0, 0.0, z))
        elif self.vertex_mode >= 3:
            self._integrate_over_rings(point_index, z_start, self.cell_length, self.r_max, "LSAVE", radiate)
        return Q2_out


def make_target_integration(ctx, internal, external, experiment, vertex_mode, Z_test):
    """Builds the target selected by the 4-letter experiment name (rcslacpol.f main program).
    Returns (target, Z_eff): Z_eff is the effective Z of the radiators for the external RC:
    7 (nitrogen-like ammonia targets), 14 (glass of the 3He cells, E142/E154), 1 with
    Z_test.  target is None for an unknown experiment (the Fortran then computes nothing for
    the point, defect B43; Z_eff is then None unless Z_test)."""
    Z_eff = 1.0 if Z_test else None

    def z(value):
        return Z_eff if Z_test else value

    if experiment in ("E80 ", "E130"):
        return (FixedRadiators(ctx, internal, external, fixed_radiators.e80_t_before, fixed_radiators.e80_t_after),
                z(7.0))
    if experiment == "E142":
        return TargetE142(ctx, internal, external), z(14.0)
    if experiment == "E143":
        return TargetE143(ctx, internal, external, vertex_mode), z(7.0)
    if experiment == "E155":
        return TargetE155(ctx, internal, external, vertex_mode), z(7.0)
    if experiment == "E154":
        return TargetE154(ctx, internal, external), z(14.0)
    if experiment == "EG1A":
        return TargetEG1(ctx, internal, external, vertex_mode, False), z(7.0)
    if experiment == "EG1B":
        return TargetEG1(ctx, internal, external, vertex_mode, True), z(7.0)
    return None, Z_eff
