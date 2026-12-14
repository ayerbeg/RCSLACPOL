/*
 * radiator_e143.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: inte143.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file radiator_e143.cpp
 * @brief SLAC E143 target radiator model: faithful port of RLE143 and L143 (inte143.f).
 *
 * Geometry: 3 cm long, 1.27 cm radius cell (Torlon wall), aluminium holder, the
 * scattered electron leaves either through the downstream end cap or through the side
 * wall.  All constants in the Fortran are REAL*4 literals (no D exponent) and end_cap_rl
 * is evaluated entirely in single precision there; here everything is double.
 * Geometry and material constants: the named locals at the top of radiation_lengths().
 */
#include <cmath>
#include <cstdio>

#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/target/radiator_models.hpp"

namespace rcslacpol::target {

using fc::ipow;

double RadiatorE143::path_to_cylinder(double theta_h, double phi_vertex, double phi_out, double r_vertex, double r_cylinder) {
  // Path length from the vertex (r_vertex, phi_vertex) to the cylinder of radius r_cylinder
  // along the direction (theta_h, phi_out): positive root of the quadratic in the length.
  const double s = std::cos(phi_out) * std::sin(theta_h) * std::cos(phi_vertex) + std::sin(phi_out) * std::sin(phi_vertex);
  return (std::pow(r_vertex * r_vertex * ipow<2>(s) +
                       (r_cylinder * r_cylinder - r_vertex * r_vertex) *
                           ((ipow<2>(std::sin(phi_out)) + ipow<2>(std::cos(phi_out)) * ipow<2>(std::sin(theta_h)))),
                   0.5) -
          r_vertex * s) /
         (ipow<2>(std::cos(phi_out) * std::sin(theta_h)) + ipow<2>(std::sin(phi_out)));
}

void RadiatorE143::radiation_lengths(double& t_after, double& t_before, double r_vertex, double z_vertex, double phi_vertex,
                           double theta_h, double phi_out, int material, int spectrometer, char holder) {
  using namespace materials;  // constants: radiator_models.hpp
  using namespace e143;
  t_after = 0;
  t_before = 0;
  // NMR coil, smeared over the cell cross section and length
  const double nmr_coil_rl = nmr_coil_volume * (cuni_density / cuni_X0 - lhe_density / lhe_X0) / (pi * cell_radius * cell_radius);
  if ((r_vertex > cell_radius) || (r_vertex < -0.0001) || (z_vertex > (cell_length + 0.0001)) || (z_vertex < -0.0001)) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET\n");
    return;
  }
  // ammonia targets: 1 = ND3, 2 = NH3
  const bool ammonia = (material == 1 || material == 2);
  const double packing = (material == 1) ? nd3_packing : nh3_packing;
  const double ammonia_density = (material == 1) ? nd3_density : nh3_density;
  const double ammonia_X0 = (material == 1) ? nd3_X0 : nh3_X0;

  // ---- before the vertex ----
  t_before = collimator_exit_rl + tank_entrance_rl + n2_shield_entrance_rl + tail_piece_rl + end_cap_rl;
  const double cos_exit = std::cos(theta_h) * std::cos(phi_out);
  bool skip_cell_exit = false;
  if (ammonia) {
    // NOTE: (1-FND3) also for NH3 -- harmless typo, both are 0.54 (defect B41)
    t_before = t_before + z_vertex * packing * ammonia_density / ammonia_X0 + (z_vertex * (1 - nd3_packing) + lhe_before_cell) * lhe_density / lhe_X0 +
           nmr_coil_rl * z_vertex / cell_length;
  } else if (material == 3) {
    t_before = t_before + (z_vertex + lhe_before_cell) * lhe_density / lhe_X0 + nmr_coil_rl * z_vertex / cell_length;
  } else if (material == 4 || material == 5) {  // solid carbon or aluminium target
    const double solid_length = (material == 4) ? carbon_length : al_length;
    const double solid_density = (material == 4) ? carbon_density : al_density;
    const double solid_X0 = (material == 4) ? carbon_X0 : al_X0;
    if (z_vertex > solid_length) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET\n");
      return;
    }
    t_before = t_before - end_cap_rl + lhe_before_cell * lhe_density / lhe_X0 + z_vertex * solid_density / solid_X0;
    t_after = (solid_length - z_vertex) * (solid_density / solid_X0 - lhe_density / lhe_X0) / cos_exit;
    skip_cell_exit = true;
  }

  if (!skip_cell_exit) {
    // ---- after the vertex: end cap or side wall ----
    const double r_track = std::pow(
        ipow<2>((cell_length - z_vertex) * std::tan(theta_h) + r_vertex * std::cos(phi_vertex)) +
            ipow<2>((cell_length - z_vertex) * std::sin(phi_out) / (std::cos(phi_out) * std::cos(theta_h)) +
                    r_vertex * std::sin(phi_vertex)),
        0.5);
    if (r_track < cell_radius) {  // leaves through the end cap
      if (ammonia) {
        t_after = end_cap_rl / cos_exit + (cell_length - z_vertex) * packing * (ammonia_density / ammonia_X0 - lhe_density / lhe_X0) / cos_exit;
      } else if (material == 3) {
        t_after = end_cap_rl / cos_exit;
      }
      t_after = t_after + nmr_coil_rl * (cell_length - z_vertex) / (cos_exit * cell_length);
    } else {  // leaves through the side wall
      const double path_in_cell = path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, cell_radius);
      t_after = (path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, (cell_radius + wall_thickness)) - path_in_cell) *
             (torlon_density / torlon_X0 - lhe_density / lhe_X0);
      if (ammonia) t_after = t_after + path_in_cell * packing * (ammonia_density / ammonia_X0 - lhe_density / lhe_X0);
      t_after = t_after + nmr_coil_rl * path_in_cell / cell_length;
      if (holder == 'A') {  // aluminium holder
        if (std::fabs(std::sin(phi_out) / (std::cos(phi_out) * std::cos(theta_h)) + r_vertex * std::sin(phi_vertex)) >
            al_holder_y_limit) {
          t_after = t_after + al_holder_thick / cos_exit * (al_density / al_X0 - lhe_density / lhe_X0);
        } else {
          t_after = t_after + al_holder_thin / cos_exit * (al_density / al_X0 - lhe_density / lhe_X0);
        }
      } else if (holder == 'T') {  // Torlon holder
        t_after = t_after + torlon_holder_thickness * torlon_density / torlon_X0;
      } else {
        std::printf(" WRONG HOLDER!\n");
      }
    }
  }

  // ---- label 100: helium after the cell, tail piece, N2 shield, tank exit ----
  t_after = t_after + (cell_length + lhe_before_cell - z_vertex) * lhe_density / (lhe_X0 * std::cos(theta_h) * std::cos(phi_out)) +
         tail_piece_rl / cos_exit;
  const double r_track = std::pow(
      ipow<2>((n2_exit_distance + cell_length / 2 - z_vertex) * std::tan(theta_h) * std::cos(phi_out) + r_vertex * std::cos(phi_vertex)) +
          ipow<2>((n2_exit_distance + cell_length / 2 - z_vertex) * std::tan(phi_out) / std::cos(theta_h) + r_vertex * std::sin(phi_vertex)),
      0.5);
  if (r_track < n2_exit_thin_radius) {
    t_after = t_after + n2_exit_thin_rl;
  } else {
    t_after = t_after + n2_exit_thick_rl;
  }
  t_after = t_after + tank_exit_rl;

  // ---- spectrometer: He bag, its windows, air ----
  const Spectrometer& sp = (spectrometer == 1) ? spectrometer_4p5deg : spectrometer_7deg;
  t_after = t_after + he_bag_al_windows_rl / (std::cos(phi_out) * std::cos(theta_h)) + bag_window_length * bag_window_density / bag_window_X0 +
         sp.window2_length * sp.window2_density / sp.window2_X0 + sp.he_bag_length * he_gas_density / lhe_X0 + sp.air_length * air_density / air_X0;
}

}  // namespace rcslacpol::target
