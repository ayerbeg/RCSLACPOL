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
helium bags and air of the spectrometer.  All geometry and material constants are named,
with their Fortran names, in the namespaces ``materials`` (values common to the three
Fortran files), ``e143``, ``e155`` and ``eg1`` below (cm, g/cm^3, g/cm^2): that is where a
user would update a target description.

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
from collections import namedtuple
from math import sin, cos, tan, asin, fabs

from ..fmath import pow, sqrt, div, cos_atan_gfortran


def _sq(x):
    return x * x


# =======================================================================================
# Constants of the target models [Fortran names].  Lengths in cm, densities in g/cm^3,
# radiation lengths X0 in g/cm^2, window thicknesses "_rl" in radiation lengths.  The
# classes below are namespaces (never instantiated), as the C++ namespaces of
# include/rcslacpol/target/radiator_models.hpp.  E143 writes REAL*4 literals, E155 and EG1
# REAL*8 ones; all are double here.
# =======================================================================================
class materials:
    """Material constants with the same value in the three Fortran files."""
    lhe_density = 0.145       # [LHED] liquid 4He
    lhe_X0 = 94.32            # [LHEX0, LHEXO] 4He (also used for the He gas of the bags)
    nh3_density = 0.917       # [NH3D] solid NH3
    nd3_density = 1.056       # [ND3D] solid ND3 (E143, EG1)
    carbon_density = 2.265    # [CARBOND]
    carbon_X0 = 42.70         # [CARBONX0, CARBONXO]
    al_density = 2.7          # [ALD, NMRALD] aluminium
    al_X0 = 24.01             # [ALX0, NMRALX0]
    cuni_density = 8.90       # [NMRD, NMRCUNID] CuNi of the NMR coils (E143, E155)
    cuni_X0 = 12.76           # [NMRX0, NMRCUNIX0]
    air_density = 0.00129     # [AIRD]
    air_X0 = 36.66            # [AIRX0, AIRXO]
    he_gas_density = 0.000178  # [HEGASD] He gas of the spectrometer bags


E143Spectrometer = namedtuple("E143Spectrometer",
                              "he_bag_length air_length window2_length window2_density window2_X0")
E155Spectrometer = namedtuple("E155Spectrometer",
                              "air_length he_bag_length window_thickness window_density window_X0")


class e143:
    """SLAC E143 target and spectrometers (inte143.f, RLE143)."""
    # windows crossed by the beam / the scattered electron [radiation lengths]
    collimator_exit_rl = 0.00086      # [COLLIEXRADL]
    tank_entrance_rl = 0.00088        # [TANKETRADL]
    tank_exit_rl = 0.00410            # [TANKEXRADL] thick part of the tank exit window
    tail_piece_rl = 0.00100           # [TAILPIECERADL]
    n2_shield_entrance_rl = 0.00044   # [N2ETRADL]
    n2_exit_thick_rl = 0.00171        # [N2EXTHICKRADL]
    n2_exit_thin_rl = 0.00043         # [N2EXTHINRADL]
    end_cap_rl = 0.00381 * (2.7 / 24.01 - 0.145 / 94.32)   # [ENDCAPRADL] Al end cap minus He (REAL*4 in the Fortran)
    # cell [cm]
    cell_length = 3.0                 # [CHAMBERL] inner length of the target chamber
    cell_radius = 1.27                # [CHAMBERR] inner radius
    wall_thickness = 0.0127           # [WALLT] Torlon wall
    lhe_before_cell = 0.2             # [.2] liquid helium in front of (and behind) the cell
    n2_exit_thin_radius = 3.33375     # [N2EXR] radius of the thin part of the N2 shield exit
    n2_exit_distance = 41.91          # [N2R] radius of the N2 shield
    carbon_length = 0.762             # [CARBONL] carbon target
    al_length = 0.6604                # [ALL] aluminium target
    torlon_holder_thickness = 0.2921  # [TTORLONT]
    al_holder_y_limit = 1.016         # [1.016] |y| beyond which the Al holder is thick
    al_holder_thick = 0.3175          # [.3175] Al holder, thick part
    al_holder_thin = 0.10168          # [.10168] Al holder, thin part
    nmr_coil_volume = 0.0475          # [.0475] CuNi of the NMR coil, smeared over the cell [cm^3]
    pi = 3.14159                      # [3.14159] in NMRTL
    # materials specific to E143
    torlon_density = 1.4              # [TORLOND]
    torlon_X0 = 48.0                  # [TORLONX0] "NEED TO BE UPDATED" (Fortran comment)
    nh3_X0 = 40.99                    # [NH3X0]
    nd3_X0 = 48.22                    # [ND3X0]
    nd3_packing = 0.54                # [FND3] packing fraction
    nh3_packing = 0.54                # [FNH3]
    # spectrometers: He bag with an Al window and a wall, then air
    he_bag_al_windows_rl = 0.000571   # [HEBAGALRADL]
    bag_window_length = 0.00889       # [WALLL] bag wall right after the target [cm]
    bag_window_X0 = 47.9              # [WALLX0]
    bag_window_density = 0.935        # [WALLD]
    spectrometer_4p5deg = E143Spectrometer(312.4, 483.9, 0.00889, 0.936, 47.9)   # spectrometer = 1
    spectrometer_7deg = E143Spectrometer(316.2, 240., 0.00889, 0.936, 47.9)      # any other value


class e155:
    """SLAC E155/E155x target and spectrometers (rle155.f, RLE155)."""
    # windows [radiation lengths]
    collimator_exit_rl = .00086       # [COLLIEXRADL] 0.003" Al collimator exit
    tank_entrance_rl = .00086         # [TANKETRADL] 0.003" Al tank entrance
    tail_piece2_rl = .00086           # [TAILPIECE2RADL] 0.003" Al tail piece #2 window
    tail_piece3_rl = .00143           # [TAILPIECE3RADL] 0.005" Al tail piece #3 window
    n2_shield_entrance_rl = .000428   # [N2ETRADL] 0.0015" Al
    shield_4K_rl = .000286            # [FKETRADL] 0.001" Al 4 K shield window
    end_cap_rl = .00254 * (2.7 / 24.01 - .145 / 94.32)   # [ENDCAPRADL] 0.00254 cm Al minus He
    n2_exit_thick_rl = .001857        # [N2EXTHICKRADL] 0.0015" + 0.005" Al
    n2_exit_thin_rl = .000428         # [N2EXTHINRADL] 0.0015" Al
    tank_exit_thin_rl = .001143       # [TANKEXRADLTHIN] 0.004" Al
    tank_exit_thick_rl = .00428       # [TANKEXRADLTHICK] 0.011" + 0.004" Al
    # cell and flanges [cm]
    cell_length = 3.0                 # [CHAMBERL]
    cell_radius = 1.3564              # [CHAMBERR]
    wall_thickness = 0.06731          # [WALLT] average
    lhe_before_cell = .192            # [.192] liquid helium in front of (and behind) the cell
    hanger_thickness = 0.3175         # [HANGERT] Al hanger
    hanger_half_width = 1.50876       # [HANGERW] half width in x of the hanger
    front_inner_radius = 1.31826      # [FRONTR]
    front_outer_radius = 1.39065      # [FRONTT]
    front_step3_z = 0.7747            # [FRONT3L]
    front_step4_z = 0.6604            # [FRONT4L]
    flange_z1, flange_z2, flange_z3, flange_z4 = 3.2, 3.685, 4.64, 4.874   # [RCOMPZ1..4] tail-piece exit flange
    flange_radius_a = 1.75            # [AAA]
    flange_radius_b = 1.651           # [BBB]
    flange_radius_d = 2.22            # [DDD] (CCC = 1.845 is declared but never used)
    tail_piece_x_offset = -.12        # [XSHIFTTAIL]
    n2_exit_thin_radius = 2.54        # [N2EXR] 1" hole in the N2 shield
    n2_exit_distance = 41.91          # [N2R] radius of the N2 shield can
    tank_radius = 46.355              # [TANKR] OVC tank exit
    tank_exit_thin_radius = 1.651     # [TANKEXRTHIN]
    exit_flange_inner_diameter = 31.2  # [EXFLANGEID]
    exit_flange_z = 2.4               # [EXFLANGEZ2]
    carbon_radius = .5004             # [CARBONR] small carbon (and Be: BER)
    carbon_small_length = .6883       # [CARBONLSMALL]
    be_small_length = .6883           # [BELSMALL]
    solid_target_back_z = 1.463       # [ZBACK] from the front end-cap window
    # materials specific to E155
    lid_density = .82                 # [LIDD]
    be_density = 1.85                 # [BED]
    nh3_X0 = 43.26                    # [NH3X0]
    lid_X0 = 80.42                    # [LIDX0]
    be_X0 = 65.19                     # [BEX0]
    lid_packing = .58                 # [FLID]
    nh3_packing = .58                 # [FNH3]
    # NMR coil material per unit length [cm^2], DATA PCOIL_MAT(3,5), DCOIL_MAT(3,3) stored
    # [set-1][row-1]; row 1 = Al, rows 2 + 3 = CuNi.
    proton_coil_material = ((0.0, 0.0, 0.0), (0.00122849, 0.0, 0.0), (0.0, 0.00076449, 0.00032764),
                            (0.00286733, 0.0, 0.0), (0.0, 0.00178434, 0.00076472))
    deuteron_coil_material = ((0.0, 0.0, 0.0), (0.0143392, 0.0, 0.0), (0.0, 0.00892329, 0.00382427))
    # spectrometers: Al window, Mylar or polyethylene window, He gas, air
    spect_al_window_thickness = 0.00254   # [ALWINDOWL] [cm]
    spectrometer_2p75deg = E155Spectrometer(153.8, 877.0, 0.01016, 1.39, 39.95)   # 1: Mylar
    spectrometer_5p5deg = E155Spectrometer(34.2, 426.0, 0.01016, 1.39, 39.95)     # 2: Mylar
    spectrometer_10p5deg = E155Spectrometer(325.0, 225.0, 0.01524, 0.935, 44.8)   # 3: polyethylene


class eg1:
    """JLab CLAS EG1a/EG1b target (rleg1.f, rleg1b.f).  CLAS frame: target centre at z = -55 cm."""
    # windows [radiation lengths]
    beam_entrance_rl = 0.0008             # [BEAMENTERRL] upstream vacuum vessel entrance, 71 um Al
    heat_shield_entrance_rl = 0.0000113   # [HEATSLDBRL] 10 um Al
    banjo_entrance_rl = 0.0008            # [BANJOENTRL] 71 um Al
    minicup_entrance_rl = 0.000445        # [MINICUPENTRL] EG1b: Kapton, 127 um
    cell_entrance_rl = 0.0000124          # [TARGETENTRL] 11 um Al
    lhe_before_cell_rl = 0.000384         # [HELIUMENTRL] 0.25 cm of He before the cell
    cell_exit_rl_eg1a = 0.000158          # [TARGETEXITRL] EG1a: 45 um Kapton
    cell_exit_rl_eg1b = 0.000176          # [TARGETEXITRL] EG1b: 50 um Kapton
    minicup_exit_rl = 0.000445            # [MINICUPEXITRL] EG1b: Kapton, 127 um
    banjo_exit_rl = 0.0008                # [BANJOEXITRL] 71 um Al
    shield_4K_rl_1, shield_4K_rl_2, shield_4K_rl_3 = 0.00022, 0.0012, 0.00084       # [FOURKSLDRL1..3]
    shield_100K_rl_1, shield_100K_rl_2, shield_100K_rl_3 = 0.00022, 0.00136, 0.001  # [HUNKSLDRL1..3]
    superinsulation_rl_1 = 0.000001       # [SUPERINSRL1] one sheet
    superinsulation_rl_2 = 0.0000362      # [SUPERINSRL2] 13 sheets
    ovc_exit_rl = 0.0031                  # [OVCEXITRL]
    rest_to_drift_chambers_rl = 0.01143   # [0.01143] lumped material up to the CLAS drift chambers
    # cell [cm]
    cell_length = 1.0                     # [CHAMBERL]
    cell_radius = 0.73                    # [CHAMBERR]
    wall_thickness = 0.02                 # [WALLT]
    carbon_length = 0.227                 # [CARBONL]
    nmr_thickness = 0.00838               # [NMRT] effective thickness of the NMR coils
    cell_center_z = -55.                  # [-55.] centre of the cell
    cell_entrance_z = -55.5               # [-55.5] upstream end of the cell
    # materials specific to EG1
    pctfe_density = 2.2                   # [PCTFED]
    pctfe_X0 = 34.84                      # [PCTFEXO]
    nmr_density = 6.391                   # [NMRD] = 0.38 FEPD + 0.62 CUD
    cu_X0 = 12.8616                       # [CUXO]
    fep_X0 = 37.84                        # [FEPXO]
    nmr_X0 = 0.38 * fep_X0 + 0.62 * cu_X0   # [NMRXO]
    nh3_X0 = 43.26                        # [NH3XO]
    nd3_X0 = 50.5002                      # [ND3XO]
    nd3_packing = 0.58                    # [FND3]
    nh3_packing = 0.58                    # [FNH3]
    # z of the layers after the target and their acceptance radii [cm]
    cell_exit_z = -54.5                   # [TARGETEXITZ]
    carbon_exit_z = -55.5 + carbon_length  # [CARBONEXITZ]
    banjo_exit_z = -54.25                 # [BANJOEXITZ]
    banjo_exit_radius = 2.1               # [BANJOEXITR]
    shield_4K_z = -46.0                   # [FOURKSLDZ]
    shield_4K_radius, shield_4K_radius_1, shield_4K_radius_2 = 12.9, 2.05, 2.55        # [FOURKSLDR, R1, R2]
    shield_100K_z = -36.0                 # [HUNKSLDZ]
    shield_100K_radius, shield_100K_radius_1, shield_100K_radius_2 = 27.1, 2.55, 3.8  # [HUNKSLDR, R1, R2]
    superinsulation_z = -35.0             # [SUPERINSZ]
    superinsulation_radius = 27.1         # [SUPERINSR]
    ovc_exit_z = -30.6                    # [OVCEXITZ]
    ovc_exit_radius = 34.8                # [OVCEXITR]


class RadiatorE143:
    """SLAC E143 polarized target (inte143.f).  Stateless.

    Geometry: 3 cm long, 1.27 cm radius cell (Torlon wall), aluminium holder; the
    scattered electron leaves either through the downstream end cap or through the side
    wall.  All constants in the Fortran are REAL*4 literals (no D exponent) and end_cap_rl
    is evaluated in single precision there; here everything is double (as in the C++).
    Constants: namespaces ``materials`` and ``e143``.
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
        M, T = materials, e143
        path = RadiatorE143.path_to_cylinder
        t_after = 0.0
        t_before = 0.0
        # NMR coil, smeared over the cell cross section and length
        nmr_coil_rl = T.nmr_coil_volume * (M.cuni_density / M.cuni_X0 - M.lhe_density / M.lhe_X0) / (
            T.pi * T.cell_radius * T.cell_radius)
        if r_vertex > T.cell_radius or r_vertex < -0.0001 or z_vertex > T.cell_length + 0.0001 or z_vertex < -0.0001:
            print(" ERROR:SCATTERING POINT OUTSIDE TARGET")
            return t_after, t_before
        # ammonia targets: 1 = ND3, 2 = NH3
        ammonia = material in (1, 2)
        packing = T.nd3_packing if material == 1 else T.nh3_packing
        ammonia_density = M.nd3_density if material == 1 else M.nh3_density
        ammonia_X0 = T.nd3_X0 if material == 1 else T.nh3_X0

        # ---- before the vertex ----
        t_before = T.collimator_exit_rl + T.tank_entrance_rl + T.n2_shield_entrance_rl + T.tail_piece_rl + T.end_cap_rl
        cos_exit = cos(theta_h) * cos(phi_out)
        skip_cell_exit = False
        if ammonia:
            # NOTE: (1-FND3) also for NH3 -- harmless typo, both are 0.54 (defect B41)
            t_before = (t_before + z_vertex * packing * ammonia_density / ammonia_X0
                        + (z_vertex * (1 - T.nd3_packing) + T.lhe_before_cell) * M.lhe_density / M.lhe_X0
                        + nmr_coil_rl * z_vertex / T.cell_length)
        elif material == 3:
            t_before = (t_before + (z_vertex + T.lhe_before_cell) * M.lhe_density / M.lhe_X0
                        + nmr_coil_rl * z_vertex / T.cell_length)
        elif material in (4, 5):   # solid carbon or aluminium target
            solid_length = T.carbon_length if material == 4 else T.al_length
            solid_density = M.carbon_density if material == 4 else M.al_density
            solid_X0 = M.carbon_X0 if material == 4 else M.al_X0
            if z_vertex > solid_length:
                print(" ERROR:SCATTERING POINT OUTSIDE TARGET")
                return t_after, t_before
            t_before = (t_before - T.end_cap_rl + T.lhe_before_cell * M.lhe_density / M.lhe_X0
                        + z_vertex * solid_density / solid_X0)
            t_after = div((solid_length - z_vertex) * (solid_density / solid_X0 - M.lhe_density / M.lhe_X0), cos_exit)
            skip_cell_exit = True

        if not skip_cell_exit:
            # ---- after the vertex: end cap or side wall ----
            r_track = pow(_sq((T.cell_length - z_vertex) * tan(theta_h) + r_vertex * cos(phi_vertex))
                          + _sq((T.cell_length - z_vertex) * sin(phi_out) / (cos(phi_out) * cos(theta_h))
                                + r_vertex * sin(phi_vertex)), 0.5)
            if r_track < T.cell_radius:   # leaves through the end cap
                if ammonia:
                    t_after = T.end_cap_rl / cos_exit + (T.cell_length - z_vertex) * packing * (
                        ammonia_density / ammonia_X0 - M.lhe_density / M.lhe_X0) / cos_exit
                elif material == 3:
                    t_after = T.end_cap_rl / cos_exit
                t_after = t_after + nmr_coil_rl * (T.cell_length - z_vertex) / (cos_exit * T.cell_length)
            else:                         # leaves through the side wall
                path_in_cell = path(theta_h, phi_vertex, phi_out, r_vertex, T.cell_radius)
                t_after = (path(theta_h, phi_vertex, phi_out, r_vertex, T.cell_radius + T.wall_thickness)
                           - path_in_cell) * (T.torlon_density / T.torlon_X0 - M.lhe_density / M.lhe_X0)
                if ammonia:
                    t_after = t_after + path_in_cell * packing * (ammonia_density / ammonia_X0 - M.lhe_density / M.lhe_X0)
                t_after = t_after + nmr_coil_rl * path_in_cell / T.cell_length
                if holder == 'A':     # aluminium holder
                    if fabs(sin(phi_out) / (cos(phi_out) * cos(theta_h)) + r_vertex * sin(phi_vertex)) > T.al_holder_y_limit:
                        t_after = t_after + T.al_holder_thick / cos_exit * (M.al_density / M.al_X0 - M.lhe_density / M.lhe_X0)
                    else:
                        t_after = t_after + T.al_holder_thin / cos_exit * (M.al_density / M.al_X0 - M.lhe_density / M.lhe_X0)
                elif holder == 'T':   # Torlon holder
                    t_after = t_after + T.torlon_holder_thickness * T.torlon_density / T.torlon_X0
                else:
                    print(" WRONG HOLDER!")

        # ---- label 100: helium after the cell, tail piece, N2 shield, tank exit ----
        t_after = (t_after + (T.cell_length + T.lhe_before_cell - z_vertex) * M.lhe_density
                   / (M.lhe_X0 * cos(theta_h) * cos(phi_out)) + T.tail_piece_rl / cos_exit)
        r_track = pow(_sq((T.n2_exit_distance + T.cell_length / 2 - z_vertex) * tan(theta_h) * cos(phi_out)
                          + r_vertex * cos(phi_vertex))
                      + _sq((T.n2_exit_distance + T.cell_length / 2 - z_vertex) * tan(phi_out) / cos(theta_h)
                            + r_vertex * sin(phi_vertex)), 0.5)
        if r_track < T.n2_exit_thin_radius:
            t_after = t_after + T.n2_exit_thin_rl
        else:
            t_after = t_after + T.n2_exit_thick_rl
        t_after = t_after + T.tank_exit_rl

        # ---- spectrometer: He bag, its windows, air ----
        sp = T.spectrometer_4p5deg if spectrometer == 1 else T.spectrometer_7deg
        t_after = (t_after + T.he_bag_al_windows_rl / (cos(phi_out) * cos(theta_h))
                   + T.bag_window_length * T.bag_window_density / T.bag_window_X0
                   + sp.window2_length * sp.window2_density / sp.window2_X0
                   + sp.he_bag_length * M.he_gas_density / M.lhe_X0 + sp.air_length * M.air_density / M.air_X0)
        return t_after, t_before


class RadiatorE155:
    """SLAC E155/E155x polarized target (rle155.f).

    Geometry (cm): 3 cm long cell of radius 1.3564 cm with a stepped front, Al hanger,
    tail piece with flange, 4 K shield, N2 shield, OVC tank exit (thin/thick parts) and the
    spectrometer-specific He bag, Mylar/polyethylene windows and air.  All constants carry a
    D exponent in rle155.f (REAL*8).  Constants: namespaces ``materials`` and ``e155``.
    """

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
        M, T = materials, e155
        pc = T.proton_coil_material[proton_coil_set - 1]
        dc = T.deuteron_coil_material[deuteron_coil_set - 1]
        lhe_density, lhe_X0 = M.lhe_density, M.lhe_X0
        cell_length, cell_radius, wall_thickness = T.cell_length, T.cell_radius, T.wall_thickness
        front_inner_radius, front_outer_radius = T.front_inner_radius, T.front_outer_radius
        front_step3_z, front_step4_z = T.front_step3_z, T.front_step4_z
        hanger_thickness, hanger_half_width = T.hanger_thickness, T.hanger_half_width
        solid_target_back_z, end_cap_rl = T.solid_target_back_z, T.end_cap_rl

        t_after = 0.0
        t_before = 0.0
        coil_al_area = pc[0] + dc[0]
        coil_cuni_area = pc[1] + pc[2] + dc[1] + dc[2]
        nmr_coil_rl_per_cm = (coil_al_area * (M.al_density / M.al_X0 - lhe_density / lhe_X0)
                              + coil_cuni_area * (M.cuni_density / M.cuni_X0 - lhe_density / lhe_X0)) / cell_length

        if r_vertex > front_inner_radius or r_vertex < -0.0001 or z_vertex > cell_length + .0001 or z_vertex < -.0001:
            print(" ERROR:SCATTERING POINT OUTSIDE TARGET[1]")
            return t_after, t_before
        elif material in (3, 5):
            if r_vertex > T.carbon_radius or z_vertex < cell_length - T.carbon_small_length:
                print(" ERROR:SCATTERING POINT OUTSIDE TARGET[2]")
                return t_after, t_before
        elif material in (4, 6):
            if z_vertex - front_step3_z < -.0001 or z_vertex > solid_target_back_z:
                print(" ERROR:SCATTERING POINT OUTSIDE TARGET[3]")
                return t_after, t_before

        if tail_piece_window == 1:
            self.tail_piece_rl = T.tail_piece3_rl
        elif tail_piece_window == 2:
            self.tail_piece_rl = T.tail_piece2_rl
        else:
            print(" ERROR:INVALID FLAG (K=1or2 TO CHOOSE     APPROPRIATE TAILPIECE)")
            return t_after, t_before
        tail_piece_rl = self.tail_piece_rl

        # ---- before the vertex ----
        t_before = (T.collimator_exit_rl + T.tank_entrance_rl + T.n2_shield_entrance_rl + T.shield_4K_rl
                    + tail_piece_rl + end_cap_rl)
        # polarized targets: 1 = LiD, 2 = NH3; solid targets: 3/4 small/large carbon, 5/6 small/large Be
        packing = T.lid_packing if material == 1 else T.nh3_packing
        pol_density = T.lid_density if material == 1 else M.nh3_density
        pol_X0 = T.lid_X0 if material == 1 else T.nh3_X0
        solid_density = M.carbon_density if material in (3, 4) else T.be_density
        solid_X0 = M.carbon_X0 if material in (3, 4) else T.be_X0
        small_length = T.carbon_small_length if material == 3 else T.be_small_length
        if material in (1, 2):
            t_before = (t_before + z_vertex * packing * pol_density / pol_X0
                        + (z_vertex * (1 - packing) + T.lhe_before_cell) * lhe_density / lhe_X0
                        + nmr_coil_rl_per_cm * z_vertex)
        elif material in (3, 5):
            t_before = (t_before + (z_vertex - (cell_length - small_length)) * solid_density / solid_X0
                        + (cell_length - small_length + T.lhe_before_cell) * lhe_density / lhe_X0 - end_cap_rl)
        elif material in (4, 6):
            t_before = (t_before + (T.lhe_before_cell + front_step3_z) * lhe_density / lhe_X0
                        + (z_vertex - front_step3_z) * solid_density / solid_X0)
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
        if material in (1, 2):
            self.pol_target_rl_per_cm = packing * (pol_density / pol_X0 - lhe_density / lhe_X0) + nmr_coil_rl_per_cm
        elif 3 <= material <= 6:
            self.solid_target_rl_per_cm = solid_density / solid_X0 - lhe_density / lhe_X0
        pol_rl, solid_rl = self.pol_target_rl_per_cm, self.solid_target_rl_per_cm
        cos_exit = cos(theta_h) * cos(phi_out)
        al_he = M.al_density / M.al_X0 - lhe_density / lhe_X0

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
        t_after = t_after + (cell_length + T.lhe_before_cell - z_vertex) * lhe_density / (lhe_X0 * cos(theta_h) * cos(phi_out))

        # tail-piece exit window flange (beam axis offset tail_piece_x_offset, no y offset)
        def flange_track(z):
            x, y = track(z, T.tail_piece_x_offset, 0.0)
            return pow(_sq(x) + _sq(y), .5)
        r1, r2, r3, r4 = (flange_track(z) for z in (T.flange_z1, T.flange_z2, T.flange_z3, T.flange_z4))

        def pt(rxy):
            return self.path_to_circle(theta_h, phi_vertex, phi_out, r_vertex, rxy, T.tail_piece_x_offset, .0)
        al_rl = M.al_density / M.al_X0
        A, B, D = T.flange_radius_a, T.flange_radius_b, T.flange_radius_d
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
        t_after = t_after + T.shield_4K_rl / cos_exit

        # N2 shield: thin part inside radius N2EXR
        dz = T.n2_exit_distance + cell_length / 2 - z_vertex
        r_track = pow(_sq(dz * tan_theta_h + x_vertex) + _sq(dz * tan_phi_out / cos_theta_h + y_vertex), .5)
        t_after = t_after + (T.n2_exit_thin_rl if r_track < T.n2_exit_thin_radius else T.n2_exit_thick_rl)

        # OVC tank exit window: thin inner part [A], thick outer part [B]
        dz = T.tank_radius + T.exit_flange_z + cell_length / 2 - z_vertex
        r_track = pow(_sq(dz * tan_theta_h + x_vertex) + _sq(dz * tan_phi_out / cos_theta_h + y_vertex), .5)
        if r_track < T.tank_exit_thin_radius:
            t_after = t_after + T.tank_exit_thin_rl
        elif r_track < T.exit_flange_inner_diameter / 2:
            t_after = t_after + T.tank_exit_thick_rl

        # ---- label 150: spectrometer (Al window, Mylar/polyethylene, He gas, air) ----
        if spectrometer not in (1, 2, 3):
            print(" ERROR:INVALID SPECTROMETER VALUE (J=1,2,or3)")
            return t_after, t_before
        sp = (T.spectrometer_2p75deg, T.spectrometer_5p5deg, T.spectrometer_10p5deg)[spectrometer - 1]
        t_after = (t_after + T.spect_al_window_thickness * M.al_density / (M.al_X0 * cos(phi_out) * cos(theta_h))
                   + sp.window_thickness * sp.window_density / sp.window_X0
                   + sp.he_bag_length * M.he_gas_density / lhe_X0 + sp.air_length * M.air_density / M.air_X0)
        return t_after, t_before


class RadiatorEG1:
    """JLab CLAS EG1a / EG1b polarized target (rleg1.f / rleg1b.f).  The two Fortran files
    differ only in the Kapton mini-cup windows (EG1b) and the cell exit window (EG1a 45 um,
    EG1b 50 um Kapton).

    Geometry (CLAS frame, cm): 1 cm long cell of radius 0.73 cm centred at z = -55, PCTFE
    wall, NMR coil, banjo (He bath) exit window at z = -54.25, 4 K shield (z = -46), 100 K
    shield (z = -36), super-insulation (z = -35), OVC exit (z = -30.6).  Constants:
    namespaces ``materials`` and ``eg1``.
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
        M, T = materials, eg1
        lhe_density, lhe_X0 = M.lhe_density, M.lhe_X0
        cell_length, cell_radius, wall_thickness = T.cell_length, T.cell_radius, T.wall_thickness
        cell_exit_z, carbon_exit_z = T.cell_exit_z, T.carbon_exit_z
        cell_exit_rl = T.cell_exit_rl_eg1b if eg1b else T.cell_exit_rl_eg1a

        # layer_z[n] = z of layer n, layer_r[n] = radius at which the track crosses it [cm]
        layer_z = [0.0, carbon_exit_z if material == 3 else cell_exit_z, T.banjo_exit_z, T.shield_4K_z,
                   T.shield_100K_z, T.superinsulation_z, T.ovc_exit_z]
        layer_r = [0.0] + [self.radius_at_plane(theta_h, phi_out, x_vertex, y_vertex, z_vertex, layer_z[n])
                           for n in range(1, 7)]
        t_after = 0.0
        t_before = 0.0
        if material == 3:
            r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
            if (r_vertex > cell_radius or z_vertex < T.cell_center_z - cell_length / 2
                    or z_vertex > T.cell_center_z - cell_length / 2 + T.carbon_length):
                print(" ERROR:SCATTERING POINT OUTSIDE C12 TARGET")
                return t_after, t_before
        r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
        if (r_vertex > cell_radius or z_vertex > T.cell_center_z + cell_length / 2
                or z_vertex < T.cell_center_z - cell_length / 2):
            print(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]")
            return t_after, t_before

        # ---- before the vertex ----
        if eg1b:
            t_before = (T.beam_entrance_rl + T.heat_shield_entrance_rl + T.banjo_entrance_rl + T.minicup_entrance_rl
                        + T.lhe_before_cell_rl + T.cell_entrance_rl)
        else:
            t_before = (T.beam_entrance_rl + T.heat_shield_entrance_rl + T.banjo_entrance_rl
                        + T.lhe_before_cell_rl + T.cell_entrance_rl)
        path_before = fabs(T.cell_entrance_z - z_vertex)   # path in the cell before the vertex
        # polarized targets: 1 = ND3, 2 = NH3
        packing = T.nd3_packing if material == 1 else T.nh3_packing
        pol_density = M.nd3_density if material == 1 else M.nh3_density
        pol_X0 = T.nd3_X0 if material == 1 else T.nh3_X0
        if material in (1, 2):
            t_before = (t_before + path_before * packing * pol_density / pol_X0
                        + path_before * (1 - packing) * lhe_density / lhe_X0)
        elif material == 3:
            t_before = t_before + path_before * M.carbon_density / M.carbon_X0
        elif material == 4:
            t_before = t_before + path_before * lhe_density / lhe_X0
        else:
            print(" ERROR:INVALID FLAG (I=1to4 only)")
            return t_after, t_before

        # target material per cm (SAVEd: for I = 3, 4 the stale/zero value is used, defect B40)
        if material in (1, 2):
            self.pol_target_rl_per_cm = packing * (pol_density / pol_X0) + (1 - packing) * (lhe_density / lhe_X0)
        pol_rl = self.pol_target_rl_per_cm
        cos_exit_abs = fabs(cos(theta_h) * cos(phi_out))
        L1 = layer_r[1]
        pctfe = T.pctfe_density / T.pctfe_X0
        nmr = T.nmr_density / T.nmr_X0
        nmr_thickness = T.nmr_thickness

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
                    t_after = t_after + pol_rl * path_in_target + pctfe * path_in_wall + nmr * path_in_nmr
                else:
                    path_outside = div(L1 - (cell_radius + wall_thickness + nmr_thickness), s)
                    path_in_nmr = div(L1 - cell_radius - wall_thickness, s) - path_outside
                    path_in_wall = div(L1 - cell_radius, s) - path_in_nmr - path_outside
                    path_in_target = path_to_plane - path_in_wall - path_in_nmr - path_outside
                    t_after = (t_after + pol_rl * path_in_target + pctfe * path_in_wall
                               + nmr * path_in_nmr + (lhe_density / lhe_X0) * path_outside)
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
        if layer_r[2] > T.banjo_exit_radius:
            print(" PARTICLE OUTSIDE OF BANJO EXIT WINDOW RANGE" if material != 3
                  else " PARTICLE OUTSDIE OF BANJO EXIT WINDOW RANGE")
            return t_after, t_before
        r_vertex = pow(_sq(x_vertex) + _sq(y_vertex), 0.5)
        path_to_plane = pow(_sq(layer_r[2] - r_vertex) + _sq(T.banjo_exit_z - z_vertex), 0.5)
        exit_z = cell_exit_z if material != 3 else carbon_exit_z
        path_in_target = pow(_sq(L1 - r_vertex) + _sq(exit_z - z_vertex), 0.5)
        path_outside = path_to_plane - path_in_target
        banjo_exit_rl, minicup_exit_rl = T.banjo_exit_rl, T.minicup_exit_rl
        if material != 3:
            if eg1b:
                t_after = (t_after + ((banjo_exit_rl + minicup_exit_rl) / cos_exit_abs)
                           + path_outside * lhe_density / lhe_X0)
            else:
                t_after = t_after + (banjo_exit_rl / cos_exit_abs) + path_outside * lhe_density / lhe_X0
        else:
            if eg1b:
                t_after = t_after + ((banjo_exit_rl + minicup_exit_rl) / cos_exit_abs
                                     + path_outside * lhe_density / lhe_X0)
            else:   # (no fabs here in the Fortran)
                t_after = t_after + (banjo_exit_rl / (cos(theta_h) * cos(phi_out)) + path_outside * lhe_density / lhe_X0)

        def cross_shield(t_after, r, r_out, r1, r2, rl1, rl2, rl3, message):
            """A heat shield: inner foil (r < r1), foil/tape overlap (r < r2), outer part.
            Returns (t_after, crossed); crossed is False if the track misses the window."""
            if r > r_out:
                print(message)
                return t_after, False
            if r < r1:
                t_after = t_after + rl1 / cos_exit_abs
            elif r < r2:
                t_after = t_after + rl2 / cos_exit_abs
            else:
                t_after = t_after + rl3 / cos_exit_abs
            return t_after, True

        # ---- 4 K shield: inner foil / tape overlap / outer part ----
        t_after, crossed = cross_shield(t_after, layer_r[3], T.shield_4K_radius, T.shield_4K_radius_1,
                                        T.shield_4K_radius_2, T.shield_4K_rl_1, T.shield_4K_rl_2, T.shield_4K_rl_3,
                                        " PARTICLE OUTSDIE OF 4K SHIELD WINDOW RANGE")
        if not crossed:
            return t_after, t_before
        # ---- 100 K shield ----
        t_after, crossed = cross_shield(t_after, layer_r[4], T.shield_100K_radius, T.shield_100K_radius_1,
                                        T.shield_100K_radius_2, T.shield_100K_rl_1, T.shield_100K_rl_2,
                                        T.shield_100K_rl_3, " PARTICLE OUTSDIE OF 100K SHIELD RANGE")
        if not crossed:
            return t_after, t_before
        # ---- super-insulation ----
        if layer_r[5] > T.superinsulation_radius:
            print(" PARTICLE OUTSDIE OF SUPERINSULATION RANGE")
            return t_after, t_before
        # BUG (defect B39): compares the radius with the radiation length SUPERINSRL1 (1e-6)
        # instead of the hole radius (3.5 cm, SUPERINSR1), so the thick part is always used.
        if layer_r[5] < T.superinsulation_rl_1:
            t_after = t_after + T.superinsulation_rl_1 / cos_exit_abs
        else:
            t_after = t_after + T.superinsulation_rl_2 / cos_exit_abs
        # ---- OVC exit window ----
        if layer_r[6] > T.ovc_exit_radius:
            print(" PARTICLE OUTSDIE OF OVC WINDOW RANGE")
            return t_after, t_before
        t_after = t_after + T.ovc_exit_rl / cos_exit_abs
        # remaining material up to the CLAS drift chambers (lumped constant)
        t_after = t_after + T.rest_to_drift_chambers_rl
        return t_after, t_before
