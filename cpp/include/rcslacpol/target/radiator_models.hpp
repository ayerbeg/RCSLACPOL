/*
 * radiator_models.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: inte143.f, rle155.f, rleg1.f, rleg1b.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file radiator_models.hpp
 * @brief Target radiator models: the material (in radiation lengths) that the electron
 *        crosses before (t_before) and after (t_after) the scattering vertex, for the
 *        polarized targets of SLAC E143, E155/E155x and JLab CLAS EG1a/EG1b.
 *
 * These numbers feed the external radiative correction (include/rcslacpol/rc/external_rc.hpp).  Each model
 * describes the target cell, the target material (with its packing fraction in liquid
 * helium), the windows and shields of the cryostat and, after the target, the windows,
 * helium bags and air of the spectrometer.  All geometry and material constants are
 * defined below, in the namespaces materials (values common to the three Fortran files),
 * e143, e155 and eg1 (cm, g/cm^3, g/cm^2; Fortran name in brackets): that is where a user
 * would update a target description.  The values are those of the Fortran; the same
 * material can have different values in different experiments (e.g. X0 of NH3: 40.99 in
 * E143, 43.26 in E155 and EG1).
 *
 * Ports of (Fortran file: routines)
 *  - inte143.f: RLE143, L143    SLAC E143 NH3/ND3 target, 3 cm cell, Al or Torlon holder
 *  - rle155.f:  RLE155, L, ZEE, L2   SLAC E155/E155x NH3/LiD target
 *  - rleg1.f:   RLEG1, RADXY    JLab CLAS EG1a target
 *  - rleg1b.f:  RLEG1B, RADXY1  JLab CLAS EG1b target (adds the Kapton mini-cup windows)
 *
 * Common arguments
 *  - t_after, t_before : output [radiation lengths]
 *  - r_vertex, z_vertex, phi_vertex : vertex in cylindrical coordinates around the beam
 *        [cm, cm, rad]; E143/E155: z from the upstream end cap (0 <= z <= 3 cm)
 *  - x_vertex, y_vertex, z_vertex : EG1, CLAS frame [cm] (target centre at z = -55 cm)
 *  - theta_h, phi_out : direction of the scattered electron: horizontal (in-plane) angle
 *        and out-of-plane angle [rad]
 *  - material : E143: 1 ND3, 2 NH3, 3 empty, 4 carbon, 5 aluminium;
 *               E155: 1 LiD, 2 NH3, 3/4 small/large carbon, 5/6 small/large beryllium;
 *               EG1:  1 ND3, 2 NH3, 3 carbon, 4 empty
 *  - spectrometer : E143: 1 = 4.5 deg, otherwise 7 deg;
 *                   E155: 1 = 2.75 deg, 2 = 5.5 deg, 3 = 10.5 deg
 *
 * Behaviour of the original kept on purpose: on an error (vertex outside the target,
 * track outside a window) the function prints a message and returns whatever t_after,
 * t_before hold at that point; locals that the Fortran can read before setting them in a
 * call (static storage) are class members, so that their old values are reproduced
 * (defect B40, B42).  `x**0.5` of the Fortran is std::pow(x, 0.5), SQRT is std::sqrt.
 */
#pragma once

namespace rcslacpol::target {

/// Materials with the same value in inte143.f, rle155.f and rleg1(b).f (densities in
/// g/cm^3, radiation lengths X0 in g/cm^2).
namespace materials {
inline constexpr double lhe_density = 0.145;       ///< [LHED] liquid 4He
inline constexpr double lhe_X0 = 94.32;            ///< [LHEX0, LHEXO] 4He (also used for the He gas of the bags)
inline constexpr double nh3_density = 0.917;       ///< [NH3D] solid NH3
inline constexpr double nd3_density = 1.056;       ///< [ND3D] solid ND3 (E143, EG1)
inline constexpr double carbon_density = 2.265;    ///< [CARBOND]
inline constexpr double carbon_X0 = 42.70;         ///< [CARBONX0, CARBONXO]
inline constexpr double al_density = 2.7;          ///< [ALD, NMRALD] aluminium
inline constexpr double al_X0 = 24.01;             ///< [ALX0, NMRALX0]
inline constexpr double cuni_density = 8.90;       ///< [NMRD, NMRCUNID] CuNi of the NMR coils (E143, E155)
inline constexpr double cuni_X0 = 12.76;           ///< [NMRX0, NMRCUNIX0]
inline constexpr double air_density = 0.00129;     ///< [AIRD]
inline constexpr double air_X0 = 36.66;            ///< [AIRX0, AIRXO]
inline constexpr double he_gas_density = 0.000178; ///< [HEGASD] He gas of the spectrometer bags
}  // namespace materials

/// SLAC E143 target and spectrometers (inte143.f, RLE143).
namespace e143 {
// windows crossed by the beam / the scattered electron [radiation lengths]
inline constexpr double collimator_exit_rl = 0.00086;     ///< [COLLIEXRADL]
inline constexpr double tank_entrance_rl = 0.00088;       ///< [TANKETRADL]
inline constexpr double tank_exit_rl = 0.00410;           ///< [TANKEXRADL] thick part of the tank exit window
inline constexpr double tail_piece_rl = 0.00100;          ///< [TAILPIECERADL]
inline constexpr double n2_shield_entrance_rl = 0.00044;  ///< [N2ETRADL]
inline constexpr double n2_exit_thick_rl = 0.00171;       ///< [N2EXTHICKRADL]
inline constexpr double n2_exit_thin_rl = 0.00043;        ///< [N2EXTHINRADL]
/// [ENDCAPRADL] 0.00381 cm Al end cap replacing helium (REAL*4 arithmetic in the Fortran)
inline constexpr double end_cap_rl = 0.00381 * (2.7 / 24.01 - 0.145 / 94.32);
// cell [cm]
inline constexpr double cell_length = 3.0;    ///< [CHAMBERL] inner length of the target chamber
inline constexpr double cell_radius = 1.27;   ///< [CHAMBERR] inner radius
inline constexpr double wall_thickness = 0.0127;  ///< [WALLT] Torlon wall
inline constexpr double lhe_before_cell = 0.2;    ///< [.2] liquid helium in front of (and behind) the cell
inline constexpr double n2_exit_thin_radius = 3.33375;  ///< [N2EXR] radius of the thin part of the N2 shield exit
inline constexpr double n2_exit_distance = 41.91;       ///< [N2R] radius of the N2 shield
inline constexpr double carbon_length = 0.762;          ///< [CARBONL] carbon target
inline constexpr double al_length = 0.6604;             ///< [ALL] aluminium target
inline constexpr double torlon_holder_thickness = 0.2921;  ///< [TTORLONT]
inline constexpr double al_holder_y_limit = 1.016;      ///< [1.016] |y| beyond which the Al holder is thick
inline constexpr double al_holder_thick = 0.3175;       ///< [.3175] Al holder, thick part
inline constexpr double al_holder_thin = 0.10168;       ///< [.10168] Al holder, thin part
inline constexpr double nmr_coil_volume = 0.0475;       ///< [.0475] CuNi of the NMR coil, smeared over the cell [cm^3]
inline constexpr double pi = 3.14159;                   ///< [3.14159] in NMRTL
// materials specific to E143
inline constexpr double torlon_density = 1.4;  ///< [TORLOND]
inline constexpr double torlon_X0 = 48;        ///< [TORLONX0] "NEED TO BE UPDATED" (Fortran comment)
inline constexpr double nh3_X0 = 40.99;        ///< [NH3X0]
inline constexpr double nd3_X0 = 48.22;        ///< [ND3X0]
inline constexpr double nd3_packing = 0.54;    ///< [FND3] packing fraction
inline constexpr double nh3_packing = 0.54;    ///< [FNH3]
// spectrometers: He bag with an Al window and a wall, then air
inline constexpr double he_bag_al_windows_rl = 0.000571;  ///< [HEBAGALRADL]
inline constexpr double bag_window_length = 0.00889;      ///< [WALLL] bag wall right after the target [cm]
inline constexpr double bag_window_X0 = 47.9;             ///< [WALLX0]
inline constexpr double bag_window_density = 0.935;       ///< [WALLD]
struct Spectrometer {
  double he_bag_length, air_length;                   ///< [HEGAS?L, AIR?L] [cm]
  double window2_length, window2_density, window2_X0;  ///< [WALL?L, WALL?D, WALL?X0]
};
inline constexpr Spectrometer spectrometer_4p5deg = {312.4, 483.9, 0.00889, 0.936, 47.9};  ///< spectrometer = 1
inline constexpr Spectrometer spectrometer_7deg = {316.2, 240., 0.00889, 0.936, 47.9};     ///< any other value
}  // namespace e143

/// SLAC E155/E155x target and spectrometers (rle155.f, RLE155).
namespace e155 {
// windows [radiation lengths]
inline constexpr double collimator_exit_rl = .00086;     ///< [COLLIEXRADL] 0.003" Al collimator exit
inline constexpr double tank_entrance_rl = .00086;       ///< [TANKETRADL] 0.003" Al tank entrance
inline constexpr double tail_piece2_rl = .00086;         ///< [TAILPIECE2RADL] 0.003" Al tail piece #2 window
inline constexpr double tail_piece3_rl = .00143;         ///< [TAILPIECE3RADL] 0.005" Al tail piece #3 window
inline constexpr double n2_shield_entrance_rl = .000428; ///< [N2ETRADL] 0.0015" Al
inline constexpr double shield_4K_rl = .000286;          ///< [FKETRADL] 0.001" Al 4 K shield window
inline constexpr double end_cap_rl = .00254 * (2.7 / 24.01 - .145 / 94.32);  ///< [ENDCAPRADL] 0.00254 cm Al minus He
inline constexpr double n2_exit_thick_rl = .001857;      ///< [N2EXTHICKRADL] 0.0015" + 0.005" Al
inline constexpr double n2_exit_thin_rl = .000428;       ///< [N2EXTHINRADL] 0.0015" Al
inline constexpr double tank_exit_thin_rl = .001143;     ///< [TANKEXRADLTHIN] 0.004" Al
inline constexpr double tank_exit_thick_rl = .00428;     ///< [TANKEXRADLTHICK] 0.011" + 0.004" Al
// cell and flanges [cm]
inline constexpr double cell_length = 3.0;          ///< [CHAMBERL]
inline constexpr double cell_radius = 1.3564;       ///< [CHAMBERR]
inline constexpr double wall_thickness = 0.06731;   ///< [WALLT] average
inline constexpr double lhe_before_cell = .192;     ///< [.192] liquid helium in front of (and behind) the cell
inline constexpr double hanger_thickness = 0.3175;  ///< [HANGERT] Al hanger
inline constexpr double hanger_half_width = 1.50876;  ///< [HANGERW] half width in x of the hanger
inline constexpr double front_inner_radius = 1.31826;  ///< [FRONTR]
inline constexpr double front_outer_radius = 1.39065;  ///< [FRONTT]
inline constexpr double front_step3_z = 0.7747;     ///< [FRONT3L]
inline constexpr double front_step4_z = 0.6604;     ///< [FRONT4L]
inline constexpr double flange_z1 = 3.2, flange_z2 = 3.685, flange_z3 = 4.64, flange_z4 = 4.874;  ///< [RCOMPZ1..4] tail-piece exit flange
inline constexpr double flange_radius_a = 1.75;     ///< [AAA]
inline constexpr double flange_radius_b = 1.651;    ///< [BBB]
inline constexpr double flange_radius_d = 2.22;     ///< [DDD] (CCC = 1.845 is declared but never used)
inline constexpr double tail_piece_x_offset = -.12; ///< [XSHIFTTAIL]
inline constexpr double n2_exit_thin_radius = 2.54; ///< [N2EXR] 1" hole in the N2 shield
inline constexpr double n2_exit_distance = 41.91;   ///< [N2R] radius of the N2 shield can
inline constexpr double tank_radius = 46.355;       ///< [TANKR] OVC tank exit
inline constexpr double tank_exit_thin_radius = 1.651;      ///< [TANKEXRTHIN]
inline constexpr double exit_flange_inner_diameter = 31.2;  ///< [EXFLANGEID]
inline constexpr double exit_flange_z = 2.4;                ///< [EXFLANGEZ2]
inline constexpr double carbon_radius = .5004;        ///< [CARBONR] small carbon (and Be: BER)
inline constexpr double carbon_small_length = .6883;  ///< [CARBONLSMALL]
inline constexpr double be_small_length = .6883;      ///< [BELSMALL]
inline constexpr double solid_target_back_z = 1.463;  ///< [ZBACK] from the front end-cap window
// materials specific to E155
inline constexpr double lid_density = .82;  ///< [LIDD]
inline constexpr double be_density = 1.85;  ///< [BED]
inline constexpr double nh3_X0 = 43.26;     ///< [NH3X0]
inline constexpr double lid_X0 = 80.42;     ///< [LIDX0]
inline constexpr double be_X0 = 65.19;      ///< [BEX0]
inline constexpr double lid_packing = .58;  ///< [FLID]
inline constexpr double nh3_packing = .58;  ///< [FNH3]
/// NMR coil material per unit length [cm^2], DATA PCOIL_MAT(3,5), DCOIL_MAT(3,3) stored
/// [set-1][row-1]; row 1 = Al, rows 2 + 3 = CuNi.
inline constexpr double proton_coil_material[5][3] = {{0.0, 0.0, 0.0},
                                                      {0.00122849, 0.0, 0.0},
                                                      {0.0, 0.00076449, 0.00032764},
                                                      {0.00286733, 0.0, 0.0},
                                                      {0.0, 0.00178434, 0.00076472}};
inline constexpr double deuteron_coil_material[3][3] = {{0.0, 0.0, 0.0}, {0.0143392, 0.0, 0.0}, {0.0, 0.00892329, 0.00382427}};
// spectrometers: Al window, Mylar or polyethylene window, He gas, air
inline constexpr double spect_al_window_thickness = 0.00254;  ///< [ALWINDOWL] [cm]
struct Spectrometer {
  double air_length, he_bag_length;                  ///< [AIR?L, HEGAS?L] [cm]
  double window_thickness, window_density, window_X0;  ///< Mylar [MYLARWINDOW?L, MYLARD, MYLARX0] or polyethylene [POLY...]
};
inline constexpr Spectrometer spectrometer_2p75deg = {153.8, 877, 0.01016, 1.39, 39.95};  ///< spectrometer = 1
inline constexpr Spectrometer spectrometer_5p5deg = {34.2, 426, 0.01016, 1.39, 39.95};    ///< spectrometer = 2
inline constexpr Spectrometer spectrometer_10p5deg = {325, 225, 0.01524, 0.935, 44.8};    ///< spectrometer = 3
}  // namespace e155

/// JLab CLAS EG1a/EG1b target (rleg1.f, rleg1b.f).  CLAS frame: target centre at z = -55 cm.
namespace eg1 {
// windows [radiation lengths]
inline constexpr double beam_entrance_rl = 0.0008;           ///< [BEAMENTERRL] upstream vacuum vessel entrance, 71 um Al
inline constexpr double heat_shield_entrance_rl = 0.0000113; ///< [HEATSLDBRL] 10 um Al
inline constexpr double banjo_entrance_rl = 0.0008;          ///< [BANJOENTRL] 71 um Al
inline constexpr double minicup_entrance_rl = 0.000445;      ///< [MINICUPENTRL] EG1b: Kapton, 127 um
inline constexpr double cell_entrance_rl = 0.0000124;        ///< [TARGETENTRL] 11 um Al
inline constexpr double lhe_before_cell_rl = 0.000384;       ///< [HELIUMENTRL] 0.25 cm of He before the cell
inline constexpr double cell_exit_rl_eg1a = 0.000158;        ///< [TARGETEXITRL] EG1a: 45 um Kapton
inline constexpr double cell_exit_rl_eg1b = 0.000176;        ///< [TARGETEXITRL] EG1b: 50 um Kapton
inline constexpr double minicup_exit_rl = 0.000445;          ///< [MINICUPEXITRL] EG1b: Kapton, 127 um
inline constexpr double banjo_exit_rl = 0.0008;              ///< [BANJOEXITRL] 71 um Al
inline constexpr double shield_4K_rl_1 = 0.00022, shield_4K_rl_2 = 0.0012, shield_4K_rl_3 = 0.00084;  ///< [FOURKSLDRL1..3] inner foil / overlap / outer
inline constexpr double shield_100K_rl_1 = 0.00022, shield_100K_rl_2 = 0.00136, shield_100K_rl_3 = 0.001;  ///< [HUNKSLDRL1..3]
inline constexpr double superinsulation_rl_1 = 0.000001;   ///< [SUPERINSRL1] one sheet
inline constexpr double superinsulation_rl_2 = 0.0000362;  ///< [SUPERINSRL2] 13 sheets
inline constexpr double ovc_exit_rl = 0.0031;              ///< [OVCEXITRL]
inline constexpr double rest_to_drift_chambers_rl = 0.01143;  ///< [0.01143] lumped material up to the CLAS drift chambers
// cell [cm]
inline constexpr double cell_length = 1.0;     ///< [CHAMBERL]
inline constexpr double cell_radius = 0.73;    ///< [CHAMBERR]
inline constexpr double wall_thickness = 0.02; ///< [WALLT]
inline constexpr double carbon_length = 0.227; ///< [CARBONL]
inline constexpr double nmr_thickness = 0.00838;  ///< [NMRT] effective thickness of the NMR coils
inline constexpr double cell_center_z = -55.;     ///< [-55.] centre of the cell
inline constexpr double cell_entrance_z = -55.5;  ///< [-55.5] upstream end of the cell
// materials specific to EG1
inline constexpr double pctfe_density = 2.2;  ///< [PCTFED]
inline constexpr double pctfe_X0 = 34.84;     ///< [PCTFEXO]
inline constexpr double nmr_density = 6.391;  ///< [NMRD] = 0.38 FEPD + 0.62 CUD
inline constexpr double cu_X0 = 12.8616;      ///< [CUXO]
inline constexpr double fep_X0 = 37.84;       ///< [FEPXO]
inline constexpr double nmr_X0 = 0.38 * fep_X0 + 0.62 * cu_X0;  ///< [NMRXO]
inline constexpr double nh3_X0 = 43.26;       ///< [NH3XO]
inline constexpr double nd3_X0 = 50.5002;     ///< [ND3XO]
inline constexpr double nd3_packing = 0.58;   ///< [FND3]
inline constexpr double nh3_packing = 0.58;   ///< [FNH3]
// z of the layers after the target and their acceptance radii [cm]
inline constexpr double cell_exit_z = -54.5;      ///< [TARGETEXITZ]
inline constexpr double carbon_exit_z = -55.5 + carbon_length;  ///< [CARBONEXITZ]
inline constexpr double banjo_exit_z = -54.25;    ///< [BANJOEXITZ]
inline constexpr double banjo_exit_radius = 2.1;  ///< [BANJOEXITR]
inline constexpr double shield_4K_z = -46.0;      ///< [FOURKSLDZ]
inline constexpr double shield_4K_radius = 12.9, shield_4K_radius_1 = 2.05, shield_4K_radius_2 = 2.55;  ///< [FOURKSLDR, R1, R2]
inline constexpr double shield_100K_z = -36.0;    ///< [HUNKSLDZ]
inline constexpr double shield_100K_radius = 27.1, shield_100K_radius_1 = 2.55, shield_100K_radius_2 = 3.8;  ///< [HUNKSLDR, R1, R2]
inline constexpr double superinsulation_z = -35.0;       ///< [SUPERINSZ]
inline constexpr double superinsulation_radius = 27.1;  ///< [SUPERINSR]
inline constexpr double ovc_exit_z = -30.6;       ///< [OVCEXITZ]
inline constexpr double ovc_exit_radius = 34.8;   ///< [OVCEXITR]
}  // namespace eg1

/// SLAC E143 polarized target (inte143.f).  Stateless.
struct RadiatorE143 {
  /// [RLE143] t_after, t_before for a vertex; holder 'A' (aluminium) or 'T' (Torlon).
  static void radiation_lengths(double& t_after, double& t_before, double r_vertex, double z_vertex,
                                double phi_vertex, double theta_h, double phi_out, int material,
                                int spectrometer, char holder);
  /// [L143] path length from the vertex (r_vertex, phi_vertex) to the cylinder of radius
  /// r_cylinder along the direction (theta_h, phi_out) [cm].
  static double path_to_cylinder(double theta_h, double phi_vertex, double phi_out, double r_vertex,
                                 double r_cylinder);
};

/// SLAC E155/E155x polarized target (rle155.f).
class RadiatorE155 {
 public:
  /// [RLE155] t_after, t_before.  x/y_beam_offset: beam position relative to the cell axis
  /// [cm]; tail_piece_window: 1 = 0.005" Al, 2 = 0.003" Al; proton/deuteron_coil_set: NMR
  /// coil configuration (1..5 / 1..3), which sets the Al and CuNi coil material.
  void radiation_lengths(double& t_after, double& t_before, double r_vertex, double z_vertex, double phi_vertex,
                         double theta_h, double phi_out, double x_beam_offset, double y_beam_offset,
                         int material, int spectrometer, int tail_piece_window, int proton_coil_set,
                         int deuteron_coil_set);
  /// [L] path length along the track to the circle of radius r_circle (xy projection)
  /// centred on the shifted beam axis [cm].
  static double path_to_circle(double theta_h, double phi_vertex, double phi_out, double r_vertex, double r_circle,
                               double x_beam_offset, double y_beam_offset);
  /// [ZEE] z at which the track reaches radius r_target (not used by radiation_lengths()).
  static double z_at_radius(double theta_h, double phi_vertex, double phi_out, double z_vertex, double r_vertex,
                            double r_target, double x_beam_offset, double y_beam_offset);
  /// [L2] path length to a circle of radius r_circle in the xz plane (not used).
  static double path_to_circle_xz(double theta_h, double phi_vertex, double phi_out, double z_vertex,
                                  double r_vertex, double r_circle, double cell_length);

 private:
  // Fortran SAVEd locals that can be read before they are set in a call (defect B42)
  double wall_exit_radius_ = 0.0;         ///< [CHAMBERRLIMIT] radius where the track leaves the wall
  double pol_target_rl_per_cm_ = 0.0;     ///< [POLTARGETRL]
  double solid_target_rl_per_cm_ = 0.0;   ///< [SOLTARGETRL]
  double tail_piece_rl_ = 0.0;            ///< [TAILPIECERADL]
};

/// JLab CLAS EG1a / EG1b polarized target (rleg1.f / rleg1b.f).  The two Fortran files
/// differ only in the Kapton mini-cup windows (EG1b) and the cell exit window
/// (EG1a 45 um, EG1b 50 um Kapton).
class RadiatorEG1 {
 public:
  explicit RadiatorEG1(bool eg1b) : eg1b_(eg1b) {}
  /// [RLEG1 / RLEG1B] t_after, t_before for a vertex (x, y, z) in the CLAS frame.
  void radiation_lengths(double& t_after, double& t_before, double x_vertex, double y_vertex, double z_vertex,
                         double theta_h, double phi_out, int material);
  /// [RADXY / RADXY1] distance from the beam axis at which the straight track crosses
  /// the plane z = z_plane [cm].
  static double radius_at_plane(double theta_h, double phi_out, double x_vertex, double y_vertex,
                                double z_vertex, double z_plane);
  bool eg1b() const { return eg1b_; }

 private:
  bool eg1b_;
  /// [POLTARGETRL] SAVEd: for material 3 (carbon) and 4 (empty) it is used but never set
  /// (defect B40).
  double pol_target_rl_per_cm_ = 0.0;
};

}  // namespace rcslacpol::target
