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
  // ---- materials (REAL*4 literals stored in REAL*8 variables) ----
  const double collimator_exit_rl = 0.00086;
  const double tank_entrance_rl = 0.00088;
  const double tank_exit_rl = 0.00410;  // thick part of the tank exit window
  const double tail_piece_rl = 0.00100;
  const double n2_shield_entrance_rl = 0.00044;
  const double end_cap_rl = 0.00381 * (2.7 / 24.01 - 0.145 / 94.32);  // (REAL*4 arithmetic in the Fortran)
  const double cell_length = 3.0;   // inner length of the target chamber [cm]
  const double cell_radius = 1.27;  // inner radius [cm]
  const double lhe_density = 0.145, nh3_density = 0.917, nd3_density = 1.056, al_density = 2.7, carbon_density = 2.265,
               torlon_density = 1.4;
  const double lhe_X0 = 94.32, nh3_X0 = 40.99, nd3_X0 = 48.22, carbon_X0 = 42.70,
               torlon_X0 = 48, al_X0 = 24.01;
  const double nd3_packing = 0.54, nh3_packing = 0.54;  // packing fractions
  const double wall_thickness = 0.0127;               // Torlon wall thickness
  const double n2_exit_thick_rl = 0.00171, n2_exit_thin_rl = 0.00043;
  const double n2_exit_thin_radius = 3.33375, n2_exit_distance = 41.91;
  const double carbon_length = 0.762, al_length = 0.6604, torlon_holder_thickness = 0.2921;
  const double nmr_density = 8.90, nmr_X0 = 12.76;
  t_after = 0;
  t_before = 0;
  // NMR coil, smeared over the cell cross section and length
  const double nmr_coil_rl =
      0.0475 * (nmr_density / nmr_X0 - lhe_density / lhe_X0) / (3.14159 * cell_radius * cell_radius);
  if ((r_vertex > cell_radius) || (r_vertex < -0.0001) || (z_vertex > (cell_length + 0.0001)) || (z_vertex < -0.0001)) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET\n");
    return;
  }

  // ---- before the vertex ----
  t_before = collimator_exit_rl + tank_entrance_rl + n2_shield_entrance_rl + tail_piece_rl + end_cap_rl;
  const double cos_exit = std::cos(theta_h) * std::cos(phi_out);
  bool skip_cell_exit = false;
  if (material == 1) {
    t_before = t_before + z_vertex * nd3_packing * nd3_density / nd3_X0 + (z_vertex * (1 - nd3_packing) + 0.2) * lhe_density / lhe_X0 +
           nmr_coil_rl * z_vertex / cell_length;
  } else if (material == 2) {
    // NOTE: (1-FND3) instead of (1-FNH3) -- harmless typo, both are 0.54 (defect B41)
    t_before = t_before + z_vertex * nh3_packing * nh3_density / nh3_X0 + (z_vertex * (1 - nd3_packing) + 0.2) * lhe_density / lhe_X0 +
           nmr_coil_rl * z_vertex / cell_length;
  } else if (material == 3) {
    t_before = t_before + (z_vertex + 0.2) * lhe_density / lhe_X0 + nmr_coil_rl * z_vertex / cell_length;
  } else if (material == 4) {
    if (z_vertex > carbon_length) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET\n");
      return;
    }
    t_before = t_before - end_cap_rl + 0.2 * lhe_density / lhe_X0 + z_vertex * carbon_density / carbon_X0;
    t_after = (carbon_length - z_vertex) * (carbon_density / carbon_X0 - lhe_density / lhe_X0) / (std::cos(theta_h) * std::cos(phi_out));
    skip_cell_exit = true;
  } else if (material == 5) {
    if (z_vertex > al_length) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET\n");
      return;
    }
    t_before = t_before - end_cap_rl + 0.2 * lhe_density / lhe_X0 + z_vertex * al_density / al_X0;
    t_after = (al_length - z_vertex) * (al_density / al_X0 - lhe_density / lhe_X0) / (std::cos(theta_h) * std::cos(phi_out));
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
      if (material == 1) {
        t_after = end_cap_rl / cos_exit + (cell_length - z_vertex) * nd3_packing * (nd3_density / nd3_X0 - lhe_density / lhe_X0) / cos_exit;
      } else if (material == 2) {
        t_after = end_cap_rl / cos_exit + (cell_length - z_vertex) * nh3_packing * (nh3_density / nh3_X0 - lhe_density / lhe_X0) / cos_exit;
      } else if (material == 3) {
        t_after = end_cap_rl / cos_exit;
      }
      t_after = t_after + nmr_coil_rl * (cell_length - z_vertex) / (cos_exit * cell_length);
    } else {  // leaves through the side wall
      t_after = (path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, (cell_radius + wall_thickness)) - path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, cell_radius)) *
             (torlon_density / torlon_X0 - lhe_density / lhe_X0);
      if (material == 1) {
        t_after = t_after + path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, cell_radius) * nd3_packing * (nd3_density / nd3_X0 - lhe_density / lhe_X0);
      } else if (material == 2) {
        t_after = t_after + path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, cell_radius) * nh3_packing * (nh3_density / nh3_X0 - lhe_density / lhe_X0);
      }
      t_after = t_after + nmr_coil_rl * path_to_cylinder(theta_h, phi_vertex, phi_out, r_vertex, cell_radius) / cell_length;
      if (holder == 'A') {  // aluminium holder
        if (std::fabs(std::sin(phi_out) / (std::cos(phi_out) * std::cos(theta_h)) + r_vertex * std::sin(phi_vertex)) >
            1.016) {
          t_after = t_after + 0.3175 / cos_exit * (al_density / al_X0 - lhe_density / lhe_X0);
        } else {
          t_after = t_after + 0.10168 / cos_exit * (al_density / al_X0 - lhe_density / lhe_X0);
        }
      } else if (holder == 'T') {  // Torlon holder
        t_after = t_after + torlon_holder_thickness * torlon_density / torlon_X0;
      } else {
        std::printf(" WRONG HOLDER!\n");
      }
    }
  }

  // ---- label 100: helium after the cell, tail piece, N2 shield, tank exit ----
  t_after = t_after + (cell_length + 0.2 - z_vertex) * lhe_density / (lhe_X0 * std::cos(theta_h) * std::cos(phi_out)) +
         tail_piece_rl / (std::cos(theta_h) * std::cos(phi_out));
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
  const double air_X0 = 36.66, air_density = 0.00129, he_gas_density = 0.000178;
  const double air_length_4p5deg = 483.9, air_length_7deg = 240., he_bag_length_4p5deg = 312.4, he_bag_length_7deg = 316.2;
  const double he_bag_al_windows_rl = 0.000571;
  const double bag_window_length = 0.00889, bag_window_X0 = 47.9, bag_window_density = 0.935;
  const double bag_window2_length_4p5deg = 0.00889, bag_window2_length_7deg = 0.00889, bag_window2_X0_4p5deg = 47.9, bag_window2_X0_7deg = 47.9,
               bag_window2_density_7deg = 0.936, bag_window2_density_4p5deg = 0.936;
  if (spectrometer == 1) {
    t_after = t_after + he_bag_al_windows_rl / (std::cos(phi_out) * std::cos(theta_h)) + bag_window_length * bag_window_density / bag_window_X0 +
           bag_window2_length_4p5deg * bag_window2_density_4p5deg / bag_window2_X0_4p5deg + he_bag_length_4p5deg * he_gas_density / lhe_X0 + air_length_4p5deg * air_density / air_X0;
  } else {
    t_after = t_after + he_bag_al_windows_rl / (std::cos(phi_out) * std::cos(theta_h)) + bag_window_length * bag_window_density / bag_window_X0 +
           bag_window2_length_7deg * bag_window2_density_7deg / bag_window2_X0_7deg + he_bag_length_7deg * he_gas_density / lhe_X0 + air_length_7deg * air_density / air_X0;
  }
}

}  // namespace rcslacpol::target
