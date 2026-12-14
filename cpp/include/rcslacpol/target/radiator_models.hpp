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
 * named locals at the top of each radiation_lengths() function (cm, g/cm^3, g/cm^2):
 * that is where a user would update a target description.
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
