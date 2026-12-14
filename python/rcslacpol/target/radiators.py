# radiators.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: inte143.f, rle155.f, rleg1.f, rleg1b.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/target/radiator_*.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Target radiator models: the material (in radiation lengths) that the electron crosses
before (t_before) and after (t_after) the scattering vertex, for the polarized targets of
SLAC E143, E155/E155x and JLab CLAS EG1a/EG1b.

These numbers feed the external radiative correction (rc/external_rc.py).  Each model
describes the target cell, the target material (with its packing fraction in liquid
helium), the windows and shields of the cryostat and, after the target, the windows,
helium bags and air of the spectrometer.  All geometry and material constants are named
locals at the top of each radiation_lengths() method (cm, g/cm^3, g/cm^2): that is where
a user would update a target description.

Ports of (Fortran file: routines)

* inte143.f: RLE143, L143          SLAC E143 NH3/ND3 target, 3 cm cell, Al or Torlon holder
* rle155.f:  RLE155, L, ZEE, L2    SLAC E155/E155x NH3/LiD target
* rleg1.f:   RLEG1, RADXY          JLab CLAS EG1a target
* rleg1b.f:  RLEG1B, RADXY1        JLab CLAS EG1b target (adds the Kapton mini-cup windows)

Common arguments

* r_vertex, z_vertex, phi_vertex: vertex in cylindrical coordinates around the beam
  [cm, cm, rad]; E143/E155: z from the upstream end cap (0 <= z <= 3 cm)
* x_vertex, y_vertex, z_vertex: EG1, CLAS frame [cm] (target centre at z = -55 cm)
* theta_h, phi_out: direction of the scattered electron: horizontal (in-plane) angle and
  out-of-plane angle [rad]
* material: E143: 1 ND3, 2 NH3, 3 empty, 4 carbon, 5 aluminium;
  E155: 1 LiD, 2 NH3, 3/4 small/large carbon, 5/6 small/large beryllium;
  EG1: 1 ND3, 2 NH3, 3 carbon, 4 empty
* spectrometer: E143: 1 = 4.5 deg, otherwise 7 deg; E155: 1 = 2.75, 2 = 5.5, 3 = 10.5 deg

Every radiation_lengths() returns the tuple (t_after, t_before).

Behaviour of the original kept on purpose: on an error (vertex outside the target, track
outside a window) the function prints a message and returns whatever t_after, t_before hold
at that point; locals that the Fortran can read before setting them in a call (static
storage) are instance attributes, so that their old values are reproduced (defects B40,
B42).  ``x**0.5`` of the Fortran is fmath.pow(x, 0.5) (libm pow), SQRT is fmath.sqrt.
"""
from math import sin, cos, tan, asin, fabs

from ..fmath import pow, sqrt, div, cos_atan_gfortran


def _sq(x):
    return x * x


class RadiatorE143:
    """SLAC E143 polarized target (inte143.f).  Stateless.

    Geometry: 3 cm long, 1.27 cm radius cell (Torlon wall), aluminium holder; the
    scattered electron leaves either through the downstream end cap or through the side
    wall.  All constants in the Fortran are REAL*4 literals (no D exponent) and end_cap_rl
    is evaluated in single precision there; here everything is double (as in the C++).
    """

    @staticmethod
    def path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, r_cylinder):
        """[L143] path length from the vertex (r_vertex, phi_vertex) to the cylinder of radius
        r_cylinder along the direction (theta_h, phi_out) [cm]: positive root of the
        quadratic in the length."""
        s = cos(phi_out) * sin(theta_h) * cos(phi_vertex) + sin(phi_out) * sin(phi_vertex)
        return div(pow(r_vertex * r_vertex * _sq(s)
                       + (r_cylinder * r_cylinder - r_vertex * r_vertex)
                       * (_sq(sin(phi_out)) + _sq(cos(phi_out)) * _sq(sin(theta_h))), 0.5) - r_vertex * s,
                   _sq(cos(phi_out) * sin(theta_h)) + _sq(sin(phi_out)))

    @staticmethod
    def radiation_lengths(r_vertex, z_vertex, phi_vertex, theta_h, phi_out, material, spectrometer, holder):
        """[RLE143] (t_after, t_before) for a vertex; holder 'A' (aluminium) or 'T' (Torlon)."""
        path = RadiatorE143.path_to_cylinder
        # ---- materials (REAL*4 literals stored in REAL*8 variables) ----
        collimator_exit_rl = 0.00086
        tank_entrance_rl = 0.00088
        tank_exit_rl = 0.00410          # thick part of the tank exit window
        tail_piece_rl = 0.00100
        n2_shield_entrance_rl = 0.00044
        end_cap_rl = 0.00381 * (2.7 / 24.01 - 0.145 / 94.32)   # (REAL*4 arithmetic in the Fortran)
        cell_length = 3.0    # inner length of the target chamber [cm]
        cell_radius = 1.27   # inner radius [cm]
        lhe_density, nh3_density, nd3_density, al_density, carbon_density, torlon_density = \
            0.145, 0.917, 1.056, 2.7, 2.265, 1.4
        lhe_X0, nh3_X0, nd3_X0, carbon_X0, torlon_X0, al_X0 = 94.32, 40.99, 48.22, 42.70, 48.0, 24.01
        nd3_packing = nh3_packing = 0.54   # packing fractions
        wall_thickness = 0.0127            # Torlon wall thickness
        n2_exit_thick_rl, n2_exit_thin_rl = 0.00171, 0.00043
        n2_exit_thin_radius, n2_exit_distance = 3.33375, 41.91
        carbon_length, al_length, torlon_holder_thickness = 0.762, 0.6604, 0.2921
        nmr_density, nmr_X0 = 8.90, 12.76
        t_after = 0.0
        t_before = 0.0
        # NMR coil, smeared over the cell cross section and length
        nmr_coil_rl = 0.0475 * (nmr_density / nmr_X0 - lhe_density / lhe_X0) / (3.14159 * cell_radius * cell_radius)
        if r_vertex > cell_radius or r_vertex < -0.0001 or z_vertex > cell_length + 0.0001 or z_vertex < -0.0001:
            print(" ERROR:SCATTERING POINT OUTSIDE TARGET")
            return t_after, t_before

        # ---- before the vertex ----
        t_before = collimator_exit_rl + tank_entrance_rl + n2_shield_entrance_rl + tail_piece_rl + end_cap_rl
        cos_exit = cos(theta_h) * cos(phi_out)
        skip_cell_exit = False
        if material == 1:
            t_before = (t_before + z_vertex * nd3_packing * nd3_density / nd3_X0
                        + (z_vertex * (1 - nd3_packing) + 0.2) * lhe_density / lhe_X0
                        + nmr_coil_rl * z_vertex / cell_length)
        elif material == 2:
            # NOTE: (1-FND3) instead of (1-FNH3) -- harmless typo, both are 0.54 (defect B41)
            t_before = (t_before + z_vertex * nh3_packing * nh3_density / nh3_X0
                        + (z_vertex * (1 - nd3_packing) + 0.2) * lhe_density / lhe_X0
                        + nmr_coil_rl * z_vertex / cell_length)
        elif material == 3:
            t_before = t_before + (z_vertex + 0.2) * lhe_density / lhe_X0 + nmr_coil_rl * z_vertex / cell_length
        elif material == 4:
            if z_vertex > carbon_length:
                print(" ERROR:SCATTERING POINT OUTSIDE TARGET")
                return t_after, t_before
            t_before = t_before - end_cap_rl + 0.2 * lhe_density / lhe_X0 + z_vertex * carbon_density / carbon_X0
            t_after = div((carbon_length - z_vertex) * (carbon_density / carbon_X0 - lhe_density / lhe_X0),
                          cos(theta_h) * cos(phi_out))
            skip_cell_exit = True
        elif material == 5:
            if z_vertex > al_length:
                print(" ERROR:SCATTERING POINT OUTSIDE TARGET")
                return t_after, t_before
            t_before = t_before - end_cap_rl + 0.2 * lhe_density / lhe_X0 + z_vertex * al_density / al_X0
            t_after = div((al_length - z_vertex) * (al_density / al_X0 - lhe_density / lhe_X0),
                          cos(theta_h) * cos(phi_out))
            skip_cell_exit = True

        if not skip_cell_exit:
            # ---- after the vertex: end cap or side wall ----
            r_track = pow(_sq((cell_length - z_vertex) * tan(theta_h) + r_vertex * cos(phi_vertex))
                          + _sq((cell_length - z_vertex) * sin(phi_out) / (cos(phi_out) * cos(theta_h))
                                + r_vertex * sin(phi_vertex)), 0.5)
            if r_track < cell_radius:   # leaves through the end cap
                if material == 1:
                    t_after = end_cap_rl / cos_exit + (cell_length - z_vertex) * nd3_packing * (
                        nd3_density / nd3_X0 - lhe_density / lhe_X0) / cos_exit
                elif material == 2:
                    t_after = end_cap_rl / cos_exit + (cell_length - z_vertex) * nh3_packing * (
                        nh3_density / nh3_X0 - lhe_density / lhe_X0) / cos_exit
                elif material == 3:
                    t_after = end_cap_rl / cos_exit
                t_after = t_after + nmr_coil_rl * (cell_length - z_vertex) / (cos_exit * cell_length)
            else:                       # leaves through the side wall
                t_after = (path(theta_h, phi_vertex, phi_out, r_vertex, cell_radius + wall_thickness)
                           - path(theta_h, phi_vertex, phi_out, r_vertex, cell_radius)) * (
                    torlon_density / torlon_X0 - lhe_density / lhe_X0)
                if material == 1:
                    t_after = t_after + path(theta_h, phi_vertex, phi_out, r_vertex, cell_radius) * nd3_packing * (
                        nd3_density / nd3_X0 - lhe_density / lhe_X0)
                elif material == 2:
                    t_after = t_after + path(theta_h, phi_vertex, phi_out, r_vertex, cell_radius) * nh3_packing * (
                        nh3_density / nh3_X0 - lhe_density / lhe_X0)
                t_after = t_after + nmr_coil_rl * path(theta_h, phi_vertex, phi_out, r_vertex, cell_radius) / cell_length
                if holder == 'A':     # aluminium holder
                    if fabs(sin(phi_out) / (cos(phi_out) * cos(theta_h)) + r_vertex * sin(phi_vertex)) > 1.016:
                        t_after = t_after + 0.3175 / cos_exit * (al_density / al_X0 - lhe_density / lhe_X0)
                    else:
                        t_after = t_after + 0.10168 / cos_exit * (al_density / al_X0 - lhe_density / lhe_X0)
                elif holder == 'T':   # Torlon holder
                    t_after = t_after + torlon_holder_thickness * torlon_density / torlon_X0
                else:
                    print(" WRONG HOLDER!")

        # ---- label 100: helium after the cell, tail piece, N2 shield, tank exit ----
        t_after = (t_after + (cell_length + 0.2 - z_vertex) * lhe_density / (lhe_X0 * cos(theta_h) * cos(phi_out))
                   + tail_piece_rl / (cos(theta_h) * cos(phi_out)))
        r_track = pow(_sq((n2_exit_distance + cell_length / 2 - z_vertex) * tan(theta_h) * cos(phi_out)
                          + r_vertex * cos(phi_vertex))
                      + _sq((n2_exit_distance + cell_length / 2 - z_vertex) * tan(phi_out) / cos(theta_h)
                            + r_vertex * sin(phi_vertex)), 0.5)
        if r_track < n2_exit_thin_radius:
            t_after = t_after + n2_exit_thin_rl
        else:
            t_after = t_after + n2_exit_thick_rl
        t_after = t_after + tank_exit_rl

        # ---- spectrometer: He bag, its windows, air ----
        air_X0, air_density, he_gas_density = 36.66, 0.00129, 0.000178
        air_length_4p5deg, air_length_7deg, he_bag_length_4p5deg, he_bag_length_7deg = 483.9, 240., 312.4, 316.2
        he_bag_al_windows_rl = 0.000571
        bag_window_length, bag_window_X0, bag_window_density = 0.00889, 47.9, 0.935
        bag_window2_length_4p5deg = bag_window2_length_7deg = 0.00889
        bag_window2_X0_4p5deg = bag_window2_X0_7deg = 47.9
        bag_window2_density_7deg = bag_window2_density_4p5deg = 0.936
        if spectrometer == 1:
            t_after = (t_after + he_bag_al_windows_rl / (cos(phi_out) * cos(theta_h))
                       + bag_window_length * bag_window_density / bag_window_X0
                       + bag_window2_length_4p5deg * bag_window2_density_4p5deg / bag_window2_X0_4p5deg
                       + he_bag_length_4p5deg * he_gas_density / lhe_X0 + air_length_4p5deg * air_density / air_X0)
        else:
            t_after = (t_after + he_bag_al_windows_rl / (cos(phi_out) * cos(theta_h))
                       + bag_window_length * bag_window_density / bag_window_X0
                       + bag_window2_length_7deg * bag_window2_density_7deg / bag_window2_X0_7deg
                       + he_bag_length_7deg * he_gas_density / lhe_X0 + air_length_7deg * air_density / air_X0)
        return t_after, t_before


class RadiatorE155:
    """SLAC E155/E155x polarized target (rle155.f).

    Geometry (cm): 3 cm long cell of radius 1.3564 cm with a stepped front, Al hanger,
    tail piece with flange, 4 K shield, N2 shield, OVC tank exit (thin/thick parts) and the
    spectrometer-specific He bag, Mylar/polyethylene windows and air.  All constants carry a
    D exponent in rle155.f (REAL*8).
    """

    # NMR coil material [cm^2 per unit length], DATA PCOIL_MAT(3,5), DCOIL_MAT(3,3)
    # (column-major: PCOIL_MAT(row, set)); row 1 = Al, rows 2+3 = CuNi.
    proton_coil_material = ((0.0, 0.0, 0.0), (0.00122849, 0.0, 0.0), (0.0, 0.00076449, 0.00032764),
                            (0.00286733, 0.0, 0.0), (0.0, 0.00178434, 0.00076472))
    deuteron_coil_material = ((0.0, 0.0, 0.0), (0.0143392, 0.0, 0.0), (0.0, 0.00892329, 0.00382427))

    def __init__(self):
        # Fortran SAVEd locals that can be read before they are set in a call (defect B42)
        self.wall_exit_radius = 0.0         # [CHAMBERRLIMIT] radius where the track leaves the wall
        self.pol_target_rl_per_cm = 0.0     # [POLTARGETRL]
        self.solid_target_rl_per_cm = 0.0   # [SOLTARGETRL]
        self.tail_piece_rl = 0.0            # [TAILPIECERADL]

    @staticmethod
    def path_to_circle(theta_h, phi_vertex, phi_out, r_vertex, r_circle, x_beam_offset, y_beam_offset):
        """[L] path length (xy projection through the 3-D direction) from the vertex to the
        circle of radius r_circle centred on the (shifted) beam axis [cm]."""
        a = _sq(cos(phi_out)) * _sq(sin(theta_h)) + _sq(sin(phi_out))
        b = 2 * (cos(phi_out) * sin(theta_h) * (r_vertex * cos(phi_vertex) - x_beam_offset)
                 + sin(phi_out) * (r_vertex * sin(phi_vertex) - y_beam_offset))
        c = _sq(r_vertex * cos(phi_vertex) - x_beam_offset) + _sq(r_vertex * sin(phi_vertex) - y_beam_offset) \
            - _sq(r_circle)
        return div(-b + pow(_sq(b) - 4 * a * c, 0.5), 2 * a)

    @staticmethod
    def z_at_radius(theta_h, phi_vertex, phi_out, z_vertex, r_vertex, r_target, x_beam_offset, y_beam_offset):
        """[ZEE] z at which the track reaches radius r_target (not used by radiation_lengths())."""
        a = _sq(tan(theta_h)) + _sq(tan(phi_out) / cos(theta_h))
        b = 2 * (tan(theta_h) * (r_vertex * cos(phi_vertex) - x_beam_offset)
                 + (tan(phi_out) / cos(theta_h)) * (r_vertex * sin(phi_vertex) - y_beam_offset))
        c = _sq(r_vertex * cos(phi_vertex) - x_beam_offset) + _sq(r_vertex * sin(phi_vertex) - y_beam_offset) \
            - _sq(r_target)
        return div(-b + pow(_sq(b) - 4 * a * c, 0.5), 2 * a) + z_vertex

    @staticmethod
    def path_to_circle_xz(theta_h, phi_vertex, phi_out, z_vertex, r_vertex, r_circle, cell_length):
        """[L2] path length to a circle of radius r_circle in the xz plane (not used)."""
        a = _sq(cos(phi_out))
        b = 2 * cos(phi_out) * (r_vertex * sin(theta_h) * cos(phi_vertex) - (cell_length / 2 * cos(theta_h)))
        c = _sq(r_vertex * cos(phi_vertex)) + _sq(cell_length / 2 - z_vertex) - _sq(r_circle)
        return div(-b + pow(_sq(b) - 4 * a * c, 0.5), 2 * a)

    def radiation_lengths(self, r_vertex, z_vertex, phi_vertex, theta_h, phi_out, x_beam_offset, y_beam_offset,
                          material, spectrometer, tail_piece_window, proton_coil_set, deuteron_coil_set):
        """[RLE155] (t_after, t_before).  x/y_beam_offset: beam position relative to the cell
        axis [cm]; tail_piece_window: 1 = 0.005" Al, 2 = 0.003" Al; proton/deuteron_coil_set:
        NMR coil configuration (1..5 / 1..3), which sets the Al and CuNi coil material."""
        pc = self.proton_coil_material[proton_coil_set - 1]
        dc = self.deuteron_coil_material[deuteron_coil_set - 1]
        # ---- windows before the target [X0] ----
        collimator_exit_rl = .00086      # 0.003" Al collimator exit
        tank_entrance_rl = .00086        # 0.003" Al tank entrance
        tail_piece2_rl = .00086          # 0.003" Al tail piece #2 window
        tail_piece3_rl = .00143          # 0.005" Al tail piece #3 window
        n2_shield_entrance_rl = .000428  # 0.0015" Al N2 shield entrance
        shield_4K_rl = .000286           # 0.001" Al 4 K shield window
        end_cap_rl = .00254 * (2.7 / 24.01 - .145 / 94.32)
        # ---- cell ----
        cell_length, cell_radius, wall_thickness = 3.0, 1.3564, 0.06731
        hanger_thickness, hanger_half_width = 0.3175, 1.50876
        front_inner_radius, front_outer_radius, front_step3_z, front_step4_z = 1.31826, 1.39065, 0.7747, 0.6604
        flange_z1, flange_z2, flange_z3, flange_z4 = 3.2, 3.685, 4.64, 4.874
        flange_radius_a, flange_radius_b, flange_radius_d = 1.75, 1.651, 2.22   # (C = 1.845 declared, never used)
        tail_piece_x_offset = -.12
        # ---- densities [g/cm3] and radiation lengths [g/cm2] ----
        lhe_density, nh3_density, lid_density, carbon_density, be_density, al_density = \
            .145, .917, .82, 2.265, 1.85, 2.7
        lhe_X0, nh3_X0, lid_X0, carbon_X0, be_X0, al_X0 = 94.32, 43.26, 80.42, 42.70, 65.19, 24.01
        lid_packing = nh3_packing = .58
        # ---- after the target ----
        n2_exit_thick_rl, n2_exit_thin_rl, n2_exit_thin_radius, n2_exit_distance = .001857, .000428, 2.54, 41.91
        tank_exit_thin_rl, tank_exit_thick_rl, tank_radius = .001143, .00428, 46.355
        tank_exit_thin_radius, exit_flange_inner_diameter, exit_flange_z = 1.651, 31.2, 2.4
        carbon_radius, carbon_small_length, be_small_length, solid_target_back_z = .5004, .6883, .6883, 1.463
        nmr_cuni_density, nmr_cuni_X0, nmr_al_density, nmr_al_X0 = 8.90, 12.76, 2.7, 24.01

        t_after = 0.0
        t_before = 0.0
        coil_al_area = pc[0] + dc[0]
        coil_cuni_area = pc[1] + pc[2] + dc[1] + dc[2]
        nmr_coil_rl_per_cm = (coil_al_area * (nmr_al_density / nmr_al_X0 - lhe_density / lhe_X0)
                              + coil_cuni_area * (nmr_cuni_density / nmr_cuni_X0 - lhe_density / lhe_X0)) / cell_length

        if r_vertex > front_inner_radius or r_vertex < -0.0001 or z_vertex > cell_length + .0001 or z_vertex < -.0001:
            print(" ERROR:SCATTERING POINT OUTSIDE TARGET[1]")
            return t_after, t_before
        elif material in (3, 5):
            if r_vertex > carbon_radius or z_vertex < cell_length - carbon_small_length:
                print(" ERROR:SCATTERING POINT OUTSIDE TARGET[2]")
                return t_after, t_before
        elif material in (4, 6):
            if z_vertex - front_step3_z < -.0001 or z_vertex > solid_target_back_z:
                print(" ERROR:SCATTERING POINT OUTSIDE TARGET[3]")
                return t_after, t_before

        if tail_piece_window == 1:
            self.tail_piece_rl = tail_piece3_rl
        elif tail_piece_window == 2:
            self.tail_piece_rl = tail_piece2_rl
        else:
            print(" ERROR:INVALID FLAG (K=1or2 TO CHOOSE     APPROPRIATE TAILPIECE)")
            return t_after, t_before
        tail_piece_rl = self.tail_piece_rl

        # ---- before the vertex ----
        t_before = (collimator_exit_rl + tank_entrance_rl + n2_shield_entrance_rl + shield_4K_rl + tail_piece_rl
                    + end_cap_rl)
        if material == 1:
            t_before = (t_before + z_vertex * lid_packing * lid_density / lid_X0
                        + (z_vertex * (1 - lid_packing) + .192) * lhe_density / lhe_X0 + nmr_coil_rl_per_cm * z_vertex)
        elif material == 2:
            t_before = (t_before + z_vertex * nh3_packing * nh3_density / nh3_X0
                        + (z_vertex * (1 - nh3_packing) + .192) * lhe_density / lhe_X0 + nmr_coil_rl_per_cm * z_vertex)
        elif material == 3:
            t_before = (t_before + (z_vertex - (cell_length - carbon_small_length)) * carbon_density / carbon_X0
                        + (cell_length - carbon_small_length + .192) * lhe_density / lhe_X0 - end_cap_rl)
        elif material == 4:
            t_before = (t_before + (.192 + front_step3_z) * lhe_density / lhe_X0
                        + (z_vertex - front_step3_z) * carbon_density / carbon_X0)
        elif material == 5:
            t_before = (t_before + (z_vertex - (cell_length - be_small_length)) * be_density / be_X0
                        + (cell_length - be_small_length + .192) * lhe_density / lhe_X0 - end_cap_rl)
        elif material == 6:
            t_before = (t_before + (.192 + front_step3_z) * lhe_density / lhe_X0
                        + (z_vertex - front_step3_z) * be_density / be_X0)
        else:
            print(" ERROR:INVALID FLAG (I=1to6 only)")
            return t_after, t_before

        # ---- transverse positions of the track at the relevant z planes ----
        tan_theta_h, tan_phi_out, cos_theta_h = tan(theta_h), tan(phi_out), cos(theta_h)
        x_vertex, y_vertex = r_vertex * cos(phi_vertex), r_vertex * sin(phi_vertex)

        def track(dz, x_off=x_beam_offset, y_off=y_beam_offset):
            return dz * tan_theta_h + x_vertex - x_off, dz * tan_phi_out / cos_theta_h + y_vertex - y_off

        x0, y0 = track(solid_target_back_z - z_vertex)
        r_track_0 = pow(_sq(x0) + _sq(y0), 0.5)
        x_track_1, y_track_1 = track(cell_length - z_vertex)
        r_track_1 = pow(_sq(x_track_1) + _sq(y_track_1), 0.5)
        if z_vertex < cell_length - hanger_thickness:
            x_track_2, y_track_2 = track(cell_length - z_vertex - hanger_thickness)
        else:
            x_track_2, y_track_2 = x_vertex, y_vertex
        r_track_2 = pow(_sq(x_track_2) + _sq(y_track_2), 0.5)
        if z_vertex < front_step3_z:
            x_track_3, y_track_3 = track(front_step3_z - z_vertex)
        else:
            x_track_3, y_track_3 = x_vertex, y_vertex
        r_track_3 = pow(_sq(x_track_3) + _sq(y_track_3), 0.5)
        if z_vertex < front_step4_z:
            x_track_4, y_track_4 = track(front_step4_z - z_vertex)
        else:
            x_track_4, y_track_4 = x_vertex, y_vertex
        r_track_4 = pow(_sq(x_track_4) + _sq(y_track_4), 0.5)

        # target material minus the helium it displaces [X0/cm]
        if material == 1:
            self.pol_target_rl_per_cm = lid_packing * (lid_density / lid_X0 - lhe_density / lhe_X0) + nmr_coil_rl_per_cm
        elif material == 2:
            self.pol_target_rl_per_cm = nh3_packing * (nh3_density / nh3_X0 - lhe_density / lhe_X0) + nmr_coil_rl_per_cm
        elif material in (4, 3):
            self.solid_target_rl_per_cm = carbon_density / carbon_X0 - lhe_density / lhe_X0
        elif material in (6, 5):
            self.solid_target_rl_per_cm = be_density / be_X0 - lhe_density / lhe_X0
        pol_rl, solid_rl = self.pol_target_rl_per_cm, self.solid_target_rl_per_cm
        cos_exit = cos(theta_h) * cos(phi_out)
        al_he = al_density / al_X0 - lhe_density / lhe_X0

        def path(rxy):
            return self.path_to_circle(theta_h, phi_vertex, phi_out, r_vertex, rxy, x_beam_offset, y_beam_offset)

        if r_track_1 < cell_radius:   # RefC:A -- leaves through the end cap
            if material in (1, 2):
                t_after = t_after + end_cap_rl / cos_exit + (cell_length - z_vertex) * pol_rl / cos_exit
            elif material in (4, 6):
                t_after = t_after + end_cap_rl / cos_exit + (solid_target_back_z - z_vertex) * solid_rl / cos_exit
            elif material in (3, 5):
                t_after = t_after + (cell_length - z_vertex) * solid_rl / cos_exit
        else:
            # RefC:F -- radius at which the track leaves the wall (old value kept if r_track_1
            # equals cell_radius or cell_radius + wall_thickness exactly: SAVEd local, B42)
            if cell_radius < r_track_1 < cell_radius + wall_thickness:
                self.wall_exit_radius = r_track_1
            elif r_track_1 > cell_radius + wall_thickness:
                self.wall_exit_radius = cell_radius + wall_thickness
            wall_exit_radius = self.wall_exit_radius
            # RefC:E -- aluminium hanger
            if r_track_1 > cell_radius + wall_thickness and r_track_2 < cell_radius + wall_thickness:
                t_after = t_after + (path(r_track_1) - path(cell_radius + wall_thickness)) * al_he
            elif (r_track_1 > cell_radius + wall_thickness and fabs(x_track_1) < hanger_half_width
                  and r_track_2 > cell_radius + wall_thickness):
                t_after = t_after + hanger_thickness / cos_exit * al_he
            elif (fabs(x_track_1) > hanger_half_width and fabs(x_track_2) < hanger_half_width
                  and r_track_2 > cell_radius + wall_thickness):
                # COS(ATAN(.)) is folded by gfortran into 1/SQRT(x*x+1): reproduced exactly
                r_hanger_edge = fabs(div(hanger_half_width, cos_atan_gfortran(div(y_track_1, x_track_1))))
                t_after = t_after + (path(r_hanger_edge) - path(r_track_2)) * al_he
            # (|x_track_2| > hanger_half_width: nothing added)
            # front steps of the chamber
            if material in (4, 6):
                if r_track_0 < cell_radius:
                    t_after = t_after + path(r_track_0) * solid_rl + (path(wall_exit_radius) - path(cell_radius)) * al_he
                else:
                    t_after = t_after + path(cell_radius) * solid_rl + (path(wall_exit_radius) - path(cell_radius)) * al_he
            elif material in (1, 2):
                if r_track_3 < front_inner_radius:
                    t_after = t_after + (path(wall_exit_radius) - path(cell_radius)) * al_he + path(cell_radius) * pol_rl
                elif front_inner_radius < r_track_3 < cell_radius:
                    t_after = (t_after + (path(wall_exit_radius) - path(cell_radius) + path(r_track_3)
                                          - path(front_inner_radius)) * al_he
                               + (path(cell_radius) - path(r_track_3) + path(front_inner_radius)) * pol_rl)
                elif r_track_3 > cell_radius and r_track_4 < front_outer_radius:
                    t_after = (t_after + (path(wall_exit_radius) - path(front_inner_radius)) * al_he
                               + path(front_inner_radius) * pol_rl)
                elif front_outer_radius < r_track_4 < cell_radius + wall_thickness:
                    t_after = (t_after + (path(wall_exit_radius) - path(r_track_4) + path(front_outer_radius)
                                          - path(front_inner_radius)) * al_he
                               + (path(r_track_4) - path(front_outer_radius) + path(front_inner_radius)) * pol_rl)
                elif r_track_4 > cell_radius + wall_thickness:
                    t_after = (t_after + (path(front_outer_radius) - path(front_inner_radius)) * al_he
                               + path(front_inner_radius) * pol_rl)

        # ---- label 100: helium inside the tail piece ----
        t_after = t_after + (cell_length + .192 - z_vertex) * lhe_density / (lhe_X0 * cos(theta_h) * cos(phi_out))

        # tail-piece exit window flange (beam axis offset tail_piece_x_offset, no y offset)
        def flange_track(z):
            x = z * tan_theta_h + x_vertex - tail_piece_x_offset
            y = z * tan_phi_out / cos_theta_h + y_vertex
            return pow(_sq(x) + _sq(y), .5)
        r1, r2, r3, r4 = (flange_track(z) for z in (flange_z1, flange_z2, flange_z3, flange_z4))

        def pt(rxy):
            return self.path_to_circle(theta_h, phi_vertex, phi_out, r_vertex, rxy, tail_piece_x_offset, .0)
        al_rl = al_density / al_X0
        A, B, D = flange_radius_a, flange_radius_b, flange_radius_d
        if r2 < A and r2 >= B and r1 >= B and r4 < A:
            t_after = t_after + (pt(r2) - pt(r1)) * al_rl
        elif r2 < A and r2 >= B and r1 < B and r4 < A:
            t_after = t_after + (pt(r2) - pt(B)) * al_rl
        elif r2 < A and r2 >= B and r1 >= B and r4 >= A:
            t_after = t_after + (pt(r2) - pt(r1)) * al_rl + (pt(r4) - pt(A)) * al_rl
        elif r2 < A and r2 >= B and r1 < B and r4 >= A:
            t_after = t_after + (pt(r2) - pt(B)) * al_rl + (pt(r4) - pt(A)) * al_rl
        elif r2 >= A and r1 >= B and r4 < D:
            t_after = t_after + (pt(r4) - pt(r1)) * al_rl
        elif r2 >= A and r3 < D and r1 >= B and r4 >= D:
            t_after = t_after + (pt(D) - pt(r1)) * al_rl
        elif r2 >= A and r3 >= D and r1 >= B and r4 >= D:
            t_after = t_after + (pt(r3) - pt(r1)) * al_rl
        elif r2 < A and r3 < D and r1 < B and r4 >= A:
            t_after = t_after + (pt(r4) - pt(A)) * al_rl
        if r1 < B:   # through the tail-piece window
            t_after = t_after + tail_piece_rl / cos_exit

        # 4 K shield window (always crossed for the three spectrometers)
        t_after = t_after + shield_4K_rl / cos_exit

        # N2 shield: thin part inside radius N2EXR
        dz = n2_exit_distance + cell_length / 2 - z_vertex
        r_track = pow(_sq(dz * tan_theta_h + x_vertex) + _sq(dz * tan_phi_out / cos_theta_h + y_vertex), .5)
        t_after = t_after + (n2_exit_thin_rl if r_track < n2_exit_thin_radius else n2_exit_thick_rl)

        # OVC tank exit window: thin inner part [A], thick outer part [B]
        dz = tank_radius + exit_flange_z + cell_length / 2 - z_vertex
        r_track = pow(_sq(dz * tan_theta_h + x_vertex) + _sq(dz * tan_phi_out / cos_theta_h + y_vertex), .5)
        if r_track < tank_exit_thin_radius:
            t_after = t_after + tank_exit_thin_rl
        elif r_track < exit_flange_inner_diameter / 2:
            t_after = t_after + tank_exit_thick_rl

        # ---- label 150: spectrometer (Al window, Mylar/polyethylene, He gas, air) ----
        air_X0, mylar_X0, poly_X0 = 36.66, 39.95, 44.8
        air_density, mylar_density, he_gas_density, poly_density = .00129, 1.39, .000178, 0.935
        air_length = {1: 153.8, 2: 34.2, 3: 325.0}
        he_bag_length = {1: 877.0, 2: 426.0, 3: 225.0}
        spect_al_window_thickness = 0.00254
        if spectrometer in (1, 2):
            window = 0.01016 * mylar_density / mylar_X0        # Mylar, 2.75 and 5.5 deg
        elif spectrometer == 3:
            window = 0.01524 * poly_density / poly_X0          # polyethylene, 10.5 deg
        else:
            print(" ERROR:INVALID SPECTROMETER VALUE (J=1,2,or3)")
            return t_after, t_before
        t_after = (t_after + spect_al_window_thickness * al_density / (al_X0 * cos(phi_out) * cos(theta_h))
                   + window + he_bag_length[spectrometer] * he_gas_density / lhe_X0
                   + air_length[spectrometer] * air_density / air_X0)
        return t_after, t_before


class RadiatorEG1:
    """JLab CLAS EG1a / EG1b polarized target (rleg1.f / rleg1b.f).  The two Fortran files
    differ only in the Kapton mini-cup windows (EG1b) and the cell exit window (EG1a 45 um,
    EG1b 50 um Kapton).

    Geometry (CLAS frame, cm): 1 cm long cell of radius 0.73 cm centred at z = -55, PCTFE
    wall, NMR coil, banjo (He bath) exit window at z = -54.25, 4 K shield (z = -46), 100 K
    shield (z = -36), super-insulation (z = -35), OVC exit (z = -30.6).
    """

    def __init__(self, eg1b):
        self.eg1b = bool(eg1b)
        # [POLTARGETRL] SAVEd: for material 3 (carbon) and 4 (empty) it is used but never set
        # (defect B40).
        self.pol_target_rl_per_cm = 0.0

    @staticmethod
    def radius_at_plane(theta_h, phi_out, x_vertex, y_vertex, z_vertex, z_plane):
        """[RADXY / RADXY1] distance from the beam axis at which the straight track crosses
        the plane z = z_plane [cm]."""
        x_plane = (z_plane - z_vertex) * tan(theta_h) + x_vertex
        y_plane = (z_plane - z_vertex) * tan(phi_out) + y_vertex
        return sqrt(_sq(x_plane) + _sq(y_plane))

    def radiation_lengths(self, x_vertex, y_vertex, z_vertex, theta_h, phi_out, material):
        """[RLEG1 / RLEG1B] (t_after, t_before) for a vertex (x, y, z) in the CLAS frame."""
        eg1b = self.eg1b
        # ---- window radiation lengths [X0] ----
        beam_entrance_rl = 0.0008             # upstream vacuum vessel entrance, 71 um Al
        heat_shield_entrance_rl = 0.0000113   # heat shield entrance, 10 um Al
        banjo_entrance_rl = 0.0008            # banjo entrance, 71 um Al
        minicup_entrance_rl = 0.000445        # EG1b: Kapton mini-cup entrance, 127 um
        cell_entrance_rl = 0.0000124          # target cell entrance, 11 um Al
        lhe_before_cell_rl = 0.000384         # 0.25 cm of LHe before the cell
        cell_exit_rl = 0.000176 if eg1b else 0.000158   # 50 um (EG1b) / 45 um (EG1a) Kapton
        minicup_exit_rl = 0.000445            # EG1b: Kapton mini-cup exit, 127 um
        banjo_exit_rl = 0.0008                # banjo exit, 71 um Al
        shield_4K_rl_1, shield_4K_rl_2, shield_4K_rl_3 = 0.00022, 0.0012, 0.00084
        shield_100K_rl_1, shield_100K_rl_2, shield_100K_rl_3 = 0.00022, 0.00136, 0.001
        superinsulation_rl_1, superinsulation_rl_2 = 0.000001, 0.0000362
        ovc_exit_rl = 0.0031
        # ---- cell ----
        cell_length, cell_radius, wall_thickness, carbon_length = 1.0, 0.73, 0.02, 0.227
        nmr_thickness = 0.00838
        # ---- densities [g/cm3] and radiation lengths [g/cm2] ----
        lhe_density, nh3_density, nd3_density, carbon_density, pctfe_density = 0.145, 0.917, 1.056, 2.265, 2.2
        nmr_density = 6.391
        lhe_X0, nh3_X0, nd3_X0, carbon_X0, pctfe_X0 = 94.32, 43.26, 50.5002, 42.70, 34.84
        cu_X0, fep_X0 = 12.8616, 37.84
        nmr_X0 = 0.38 * fep_X0 + 0.62 * cu_X0
        nd3_packing = nh3_packing = 0.58
        # ---- z positions and radii [cm] ----
        cell_exit_z = -54.5
        carbon_exit_z = -55.5 + carbon_length
        banjo_exit_z, banjo_exit_radius = -54.25, 2.1
        shield_4K_radius, shield_4K_radius_1, shield_4K_radius_2 = 12.9, 2.05, 2.55
        shield_100K_radius, shield_100K_radius_1, shield_100K_radius_2 = 27.1, 2.55, 3.8
        superinsulation_radius = 27.1
        ovc_exit_radius = 34.8

        # layer_z[n] = z of layer n, layer_r[n] = radius at which the track crosses it [cm]
        layer_z = [0.0, -55.5 + carbon_length if material == 3 else -54.5, -54.25, -46.0, -36.0, -35.0, -30.6]
        layer_r = [0.0] + [self.radius_at_plane(theta_h, phi_out, x_vertex, y_vertex, z_vertex, layer_z[n])
                           for n in range(1, 7)]
        t_after = 0.0
        t_before = 0.0
        if material == 3:
            r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
            if (r_vertex > cell_radius or z_vertex < -55. - cell_length / 2
                    or z_vertex > -55. - cell_length / 2 + carbon_length):
                print(" ERROR:SCATTERING POINT OUTSIDE C12 TARGET")
                return t_after, t_before
        r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
        if r_vertex > cell_radius or z_vertex > -55. + cell_length / 2 or z_vertex < -55. - cell_length / 2:
            print(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]")
            return t_after, t_before

        # ---- before the vertex ----
        if eg1b:
            t_before = (beam_entrance_rl + heat_shield_entrance_rl + banjo_entrance_rl + minicup_entrance_rl
                        + lhe_before_cell_rl + cell_entrance_rl)
        else:
            t_before = beam_entrance_rl + heat_shield_entrance_rl + banjo_entrance_rl + lhe_before_cell_rl + cell_entrance_rl
        path_before = fabs(-55.5 - z_vertex)   # path in the cell before the vertex
        if material == 1:
            t_before = (t_before + path_before * nd3_packing * nd3_density / nd3_X0
                        + path_before * (1 - nd3_packing) * lhe_density / lhe_X0)
        elif material == 2:
            t_before = (t_before + path_before * nh3_packing * nh3_density / nh3_X0
                        + path_before * (1 - nh3_packing) * lhe_density / lhe_X0)
        elif material == 3:
            t_before = t_before + path_before * carbon_density / carbon_X0
        elif material == 4:
            t_before = t_before + path_before * lhe_density / lhe_X0
        else:
            print(" ERROR:INVALID FLAG (I=1to4 only)")
            return t_after, t_before

        # target material per cm (SAVEd: for I = 3, 4 the stale/zero value is used, defect B40)
        if material == 1:
            self.pol_target_rl_per_cm = nd3_packing * (nd3_density / nd3_X0) + (1 - nd3_packing) * (lhe_density / lhe_X0)
        elif material == 2:
            self.pol_target_rl_per_cm = nh3_packing * (nh3_density / nh3_X0) + (1 - nh3_packing) * (lhe_density / lhe_X0)
        pol_rl = self.pol_target_rl_per_cm
        cos_exit_abs = fabs(cos(theta_h) * cos(phi_out))
        L1 = layer_r[1]
        pctfe = pctfe_density / pctfe_X0

        # ---- after the vertex: cell exit (end window or side wall + NMR coil) ----
        if material != 3:
            if L1 < cell_radius:
                t_after = t_after + pol_rl * fabs(cell_exit_z - z_vertex) / cos_exit_abs + cell_exit_rl / cos_exit_abs
            else:
                r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
                dr_to_plane = L1 - r_vertex
                path_to_plane = pow(_sq(cell_exit_z - z_vertex) + _sq(dr_to_plane), 0.5)
                s = sin(asin(div(dr_to_plane, path_to_plane)))
                if L1 < cell_radius + wall_thickness:
                    path_in_wall = div(L1 - cell_radius, s)
                    path_in_target = path_to_plane - path_in_wall
                    t_after = t_after + pol_rl * path_in_target + pctfe * path_in_wall + cell_exit_rl / cos_exit_abs
                elif L1 < cell_radius + wall_thickness + nmr_thickness:
                    path_in_nmr = div(L1 - cell_radius - wall_thickness, s)
                    path_in_wall = div(L1 - cell_radius, s) - path_in_nmr
                    path_in_target = path_to_plane - path_in_wall - path_in_nmr
                    t_after = (t_after + pol_rl * path_in_target + pctfe * path_in_wall
                               + (nmr_density / nmr_X0) * path_in_nmr)
                else:
                    path_outside = div(L1 - (cell_radius + wall_thickness + nmr_thickness), s)
                    path_in_nmr = div(L1 - cell_radius - wall_thickness, s) - path_outside
                    path_in_wall = div(L1 - cell_radius, s) - path_in_nmr - path_outside
                    path_in_target = path_to_plane - path_in_wall - path_in_nmr - path_outside
                    t_after = (t_after + pol_rl * path_in_target + pctfe * path_in_wall
                               + (nmr_density / nmr_X0) * path_in_nmr + (lhe_density / lhe_X0) * path_outside)
        if material == 3:   # carbon target (POLTARGETRL instead of CARBONTARGETRL: defect B40)
            if L1 < cell_radius:
                t_after = t_after + pol_rl * fabs(carbon_exit_z - z_vertex) / cos_exit_abs + cell_exit_rl / cos_exit_abs
            elif L1 < cell_radius + wall_thickness:
                r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
                dr_to_plane = L1 - r_vertex
                path_to_plane = pow(_sq(fabs(carbon_exit_z - z_vertex)) + _sq(dr_to_plane), 0.5)
                s = sin(asin(div(dr_to_plane, path_to_plane)))
                path_in_wall = div(L1 - cell_radius, s)
                path_in_target = path_to_plane - path_in_wall
                t_after = t_after + pol_rl * path_in_target + pctfe * path_in_wall + cell_exit_rl / cos_exit_abs
            else:
                r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
                dr_to_plane = L1 - r_vertex
                path_to_plane = pow(_sq(fabs(cell_exit_z - z_vertex)) + _sq(dr_to_plane), 0.5)
                s = sin(asin(div(dr_to_plane, path_to_plane)))
                path_outside = div(L1 - (cell_radius + wall_thickness), s)
                path_in_wall = div(L1 - cell_radius, s) - path_outside
                path_in_target = path_to_plane - path_in_wall - path_outside
                t_after = t_after + pol_rl * path_in_target + pctfe * path_in_wall + (lhe_density / lhe_X0) * path_outside

        # ---- helium bath and banjo exit window (with acceptance cut) ----
        if layer_r[2] > banjo_exit_radius:
            print(" PARTICLE OUTSIDE OF BANJO EXIT WINDOW RANGE" if material != 3
                  else " PARTICLE OUTSDIE OF BANJO EXIT WINDOW RANGE")
            return t_after, t_before
        r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
        path_to_plane = pow(_sq(layer_r[2] - r_vertex) + _sq(banjo_exit_z - z_vertex), 0.5)
        exit_z = cell_exit_z if material != 3 else carbon_exit_z
        path_in_target = pow(_sq(L1 - r_vertex) + _sq(exit_z - z_vertex), 0.5)
        path_outside = path_to_plane - path_in_target
        if material != 3:
            if eg1b:
                t_after = (t_after + ((banjo_exit_rl + minicup_exit_rl) / fabs(cos(theta_h) * cos(phi_out)))
                           + path_outside * lhe_density / lhe_X0)
            else:
                t_after = t_after + (banjo_exit_rl / fabs(cos(theta_h) * cos(phi_out))) + path_outside * lhe_density / lhe_X0
        else:
            if eg1b:
                t_after = t_after + ((banjo_exit_rl + minicup_exit_rl) / fabs(cos(theta_h) * cos(phi_out))
                                     + path_outside * lhe_density / lhe_X0)
            else:   # (no fabs here in the Fortran)
                t_after = t_after + (banjo_exit_rl / (cos(theta_h) * cos(phi_out)) + path_outside * lhe_density / lhe_X0)

        c = fabs(cos(theta_h) * cos(phi_out))
        # ---- 4 K shield: inner foil / tape overlap / outer part ----
        if layer_r[3] > shield_4K_radius:
            print(" PARTICLE OUTSDIE OF 4K SHIELD WINDOW RANGE")
            return t_after, t_before
        if layer_r[3] < shield_4K_radius_1:
            t_after = t_after + shield_4K_rl_1 / c
        elif layer_r[3] < shield_4K_radius_2:
            t_after = t_after + shield_4K_rl_2 / c
        else:
            t_after = t_after + shield_4K_rl_3 / c
        # ---- 100 K shield ----
        if layer_r[4] > shield_100K_radius:
            print(" PARTICLE OUTSDIE OF 100K SHIELD RANGE")
            return t_after, t_before
        if layer_r[4] < shield_100K_radius_1:
            t_after = t_after + shield_100K_rl_1 / c
        elif layer_r[4] < shield_100K_radius_2:
            t_after = t_after + shield_100K_rl_2 / c
        else:
            t_after = t_after + shield_100K_rl_3 / c
        # ---- super-insulation ----
        if layer_r[5] > superinsulation_radius:
            print(" PARTICLE OUTSDIE OF SUPERINSULATION RANGE")
            return t_after, t_before
        # BUG (defect B39): compares the radius with the radiation length SUPERINSRL1 (1e-6)
        # instead of the hole radius (3.5 cm, SUPERINSR1), so the thick part is always used.
        if layer_r[5] < superinsulation_rl_1:
            t_after = t_after + superinsulation_rl_1 / c
        else:
            t_after = t_after + superinsulation_rl_2 / c
        # ---- OVC exit window ----
        if layer_r[6] > ovc_exit_radius:
            print(" PARTICLE OUTSDIE OF OVC WINDOW RANGE")
            return t_after, t_before
        t_after = t_after + ovc_exit_rl / c
        # remaining material up to the CLAS drift chambers (lumped constant)
        t_after = t_after + 0.01143
        return t_after, t_before
