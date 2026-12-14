/*
 * radiator_e155.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rle155.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file radiator_e155.cpp
 * @brief SLAC E155/E155x target radiator model: faithful port of RLE155, L, ZEE, L2
 *        (rle155.f).
 *
 * Geometry (all lengths in cm): 3 cm long cell of radius 1.3564 cm with a stepped
 * front (front_step3_z/front_step4_z, front_inner/outer_radius), Al hanger, tail piece with flange
 * (AAA..DDD), 4 K shield, N2 shield, OVC tank exit (thin/thick parts) and the
 * spectrometer-specific He bag, Mylar/polyethylene windows and air.
 * All constants carry a D exponent in rle155.f (REAL*8), except the integer lengths
 * AIR10L/HEGAS*L and the `**.5` exponents (0.5 is exact in REAL*4).
 */
#include <cmath>
#include <cstdio>

#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/target/radiator_models.hpp"

namespace rcslacpol::target {

using fc::ipow;

double RadiatorE155::path_to_circle(double theta_h, double phi_vertex, double phi_out, double r_vertex, double r_circle,
                       double x_beam_offset, double y_beam_offset) {
  // Path length (projected on the xy plane through the 3-D direction) from the vertex
  // to the circle of radius RXY centred on the (shifted) beam axis.
  const double a_coef = ipow<2>(std::cos(phi_out)) * ipow<2>(std::sin(theta_h)) + ipow<2>(std::sin(phi_out));
  const double b_coef = 2 * (std::cos(phi_out) * std::sin(theta_h) * (r_vertex * std::cos(phi_vertex) - x_beam_offset) +
                        std::sin(phi_out) * (r_vertex * std::sin(phi_vertex) - y_beam_offset));
  const double c_coef = ipow<2>(r_vertex * std::cos(phi_vertex) - x_beam_offset) + ipow<2>(r_vertex * std::sin(phi_vertex) - y_beam_offset) -
                   ipow<2>(r_circle);
  return (-b_coef + std::pow(ipow<2>(b_coef) - 4 * a_coef * c_coef, 0.5)) / (2 * a_coef);
}

double RadiatorE155::z_at_radius(double theta_h, double phi_vertex, double phi_out, double z_vertex, double r_vertex,
                         double r_target, double x_beam_offset, double y_beam_offset) {
  const double a_coef = ipow<2>(std::tan(theta_h)) + ipow<2>(std::tan(phi_out) / std::cos(theta_h));
  const double b_coef = 2 * (std::tan(theta_h) * (r_vertex * std::cos(phi_vertex) - x_beam_offset) +
                        (std::tan(phi_out) / std::cos(theta_h)) * (r_vertex * std::sin(phi_vertex) - y_beam_offset));
  const double c_coef = (ipow<2>(r_vertex * std::cos(phi_vertex) - x_beam_offset) + ipow<2>(r_vertex * std::sin(phi_vertex) - y_beam_offset) -
                    ipow<2>(r_target));
  return (-b_coef + std::pow(ipow<2>(b_coef) - 4 * a_coef * c_coef, 0.5)) / (2 * a_coef) + z_vertex;
}

double RadiatorE155::path_to_circle_xz(double theta_h, double phi_vertex, double phi_out, double z_vertex, double r_vertex, double r_circle,
                        double cell_length) {
  const double a_coef = ipow<2>(std::cos(phi_out));
  const double b_coef =
      2 * std::cos(phi_out) * (r_vertex * std::sin(theta_h) * std::cos(phi_vertex) - (cell_length / 2 * std::cos(theta_h)));
  const double c_coef = ipow<2>(r_vertex * std::cos(phi_vertex)) + ipow<2>(cell_length / 2 - z_vertex) - ipow<2>(r_circle);
  return (-b_coef + std::pow(ipow<2>(b_coef) - 4 * a_coef * c_coef, 0.5)) / (2 * a_coef);
}

void RadiatorE155::radiation_lengths(double& t_after, double& t_before, double r_vertex, double z_vertex, double phi_vertex,
                           double theta_h, double phi_out, double x_beam_offset, double y_beam_offset, int material, int spectrometer,
                           int tail_piece_window, int proton_coil_set, int deuteron_coil_set) {
  using namespace materials;  // constants: radiator_models.hpp
  using namespace e155;
  auto proton_coil_area = [&](int row, int set) { return proton_coil_material[set - 1][row - 1]; };
  auto deuteron_coil_area = [&](int row, int set) { return deuteron_coil_material[set - 1][row - 1]; };

  t_after = 0.0;
  t_before = 0.0;
  const double coil_al_area = proton_coil_area(1, proton_coil_set) + deuteron_coil_area(1, deuteron_coil_set);
  const double coil_cuni_area = proton_coil_area(2, proton_coil_set) + proton_coil_area(3, proton_coil_set) + deuteron_coil_area(2, deuteron_coil_set) + deuteron_coil_area(3, deuteron_coil_set);
  const double nmr_coil_rl_per_cm =
      (coil_al_area * (al_density / al_X0 - lhe_density / lhe_X0) + coil_cuni_area * (cuni_density / cuni_X0 - lhe_density / lhe_X0)) /
      cell_length;

  if ((r_vertex > front_inner_radius) || (r_vertex < -0.0001) || (z_vertex > (cell_length + .0001)) || (z_vertex < -.0001)) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[1]\n");
    return;
  } else if ((material == 3) || (material == 5)) {
    if ((r_vertex > carbon_radius) || (z_vertex < (cell_length - carbon_small_length))) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[2]\n");
      return;
    }
  } else if ((material == 4) || (material == 6)) {
    if (((z_vertex - front_step3_z) < -.0001) || (z_vertex > solid_target_back_z)) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[3]\n");
      return;
    }
  }

  if (tail_piece_window == 1) {
    tail_piece_rl_ = tail_piece3_rl;
  } else if (tail_piece_window == 2) {
    tail_piece_rl_ = tail_piece2_rl;
  } else {
    std::printf(" ERROR:INVALID FLAG (K=1or2 TO CHOOSE     APPROPRIATE TAILPIECE)\n");
    return;
  }
  const double tail_piece_rl = tail_piece_rl_;

  // ---- before the vertex ----
  t_before = collimator_exit_rl + tank_entrance_rl + n2_shield_entrance_rl + shield_4K_rl + tail_piece_rl + end_cap_rl;
  // polarized targets: 1 = LiD, 2 = NH3; solid targets: 3/4 small/large carbon, 5/6 small/large Be
  const double packing = (material == 1) ? lid_packing : nh3_packing;
  const double pol_density = (material == 1) ? lid_density : nh3_density;
  const double pol_X0 = (material == 1) ? lid_X0 : nh3_X0;
  const double solid_density = (material == 3 || material == 4) ? carbon_density : be_density;
  const double solid_X0 = (material == 3 || material == 4) ? carbon_X0 : be_X0;
  const double small_length = (material == 3) ? carbon_small_length : be_small_length;
  if (material == 1 || material == 2) {
    t_before = t_before + z_vertex * packing * pol_density / pol_X0 + (z_vertex * (1 - packing) + lhe_before_cell) * lhe_density / lhe_X0 + nmr_coil_rl_per_cm * z_vertex;
  } else if (material == 3 || material == 5) {
    t_before = t_before + (z_vertex - (cell_length - small_length)) * solid_density / solid_X0 +
           (cell_length - small_length + lhe_before_cell) * lhe_density / lhe_X0 - end_cap_rl;
  } else if (material == 4 || material == 6) {
    t_before = t_before + (lhe_before_cell + front_step3_z) * lhe_density / lhe_X0 + (z_vertex - front_step3_z) * solid_density / solid_X0;
  } else {
    std::printf(" ERROR:INVALID FLAG (I=1to6 only)\n");
    return;
  }

  // ---- transverse positions of the track at the relevant z planes ----
  const double tan_theta_h = std::tan(theta_h), tan_phi_out = std::tan(phi_out), cos_theta_h = std::cos(theta_h);
  const double x_vertex = r_vertex * std::cos(phi_vertex), y_vertex = r_vertex * std::sin(phi_vertex);
  // transverse position of the track after a distance dz along the beam, relative to an
  // axis shifted by (x_off, y_off)
  struct TrackPoint {
    double x, y, r;
  };
  auto radius = [](double x, double y) { return std::pow(ipow<2>(x) + ipow<2>(y), 0.5); };
  auto track_at = [&](double dz, double x_off, double y_off) {
    TrackPoint p;
    p.x = dz * tan_theta_h + x_vertex - x_off;
    p.y = dz * tan_phi_out / cos_theta_h + y_vertex - y_off;
    p.r = radius(p.x, p.y);
    return p;
  };
  // downstream of the vertex: the track; upstream: the vertex itself (no beam offset, as the Fortran)
  auto track_or_vertex = [&](bool downstream, double dz) {
    if (downstream) return track_at(dz, x_beam_offset, y_beam_offset);
    return TrackPoint{x_vertex, y_vertex, radius(x_vertex, y_vertex)};
  };
  const TrackPoint t0 = track_at(solid_target_back_z - z_vertex, x_beam_offset, y_beam_offset);
  TrackPoint t1 = track_at(cell_length - z_vertex, x_beam_offset, y_beam_offset);
  TrackPoint t2 = track_or_vertex(z_vertex < (cell_length - hanger_thickness), cell_length - z_vertex - hanger_thickness);
  TrackPoint t3 = track_or_vertex(z_vertex < (front_step3_z), front_step3_z - z_vertex);
  TrackPoint t4 = track_or_vertex(z_vertex < (front_step4_z), front_step4_z - z_vertex);
  const double r_track_0 = t0.r;
  double x_track_1 = t1.x, y_track_1 = t1.y, r_track_1 = t1.r;
  double x_track_2 = t2.x, r_track_2 = t2.r;
  double r_track_3 = t3.r, r_track_4 = t4.r;

  // target material minus the helium it displaces [X0/cm]
  if (material == 1 || material == 2) {
    pol_target_rl_per_cm_ = packing * (pol_density / pol_X0 - lhe_density / lhe_X0) + nmr_coil_rl_per_cm;
  } else if (material >= 3 && material <= 6) {
    solid_target_rl_per_cm_ = (solid_density / solid_X0 - lhe_density / lhe_X0);
  }
  const double pol_target_rl_per_cm = pol_target_rl_per_cm_, solid_target_rl_per_cm = solid_target_rl_per_cm_;
  const double cos_exit = std::cos(theta_h) * std::cos(phi_out);
  const double al_minus_he_rl_per_cm = (al_density / al_X0 - lhe_density / lhe_X0);
  auto path = [&](double rxy) { return path_to_circle(theta_h, phi_vertex, phi_out, r_vertex, rxy, x_beam_offset, y_beam_offset); };

  bool skip_cell_exit = false;
  if (r_track_1 < cell_radius) {  // RefC:A -- leaves through the end cap
    if ((material == 1) || (material == 2)) {
      t_after = t_after + end_cap_rl / cos_exit + (cell_length - z_vertex) * pol_target_rl_per_cm / cos_exit;
      skip_cell_exit = true;
    } else if ((material == 4) || (material == 6)) {
      t_after = t_after + end_cap_rl / cos_exit + (solid_target_back_z - z_vertex) * solid_target_rl_per_cm / cos_exit;
      skip_cell_exit = true;
    } else if ((material == 3) || (material == 5)) {
      t_after = t_after + (cell_length - z_vertex) * solid_target_rl_per_cm / cos_exit;
      skip_cell_exit = true;
    }
  } else {
    // RefC:F -- radius at which the track leaves the wall (old value kept if r_track_1
    // equals cell_radius or cell_radius + wall_thickness exactly: SAVEd local, B42)
    if ((r_track_1 > cell_radius) && (r_track_1 < (cell_radius + wall_thickness))) {
      wall_exit_radius_ = r_track_1;
    } else if (r_track_1 > (cell_radius + wall_thickness)) {
      wall_exit_radius_ = cell_radius + wall_thickness;
    }
    const double wall_exit_radius = wall_exit_radius_;
    // RefC:E -- aluminium hanger
    if ((r_track_1 > (cell_radius + wall_thickness)) && (r_track_2 < (cell_radius + wall_thickness))) {
      t_after = t_after + (path((r_track_1)) - path((cell_radius + wall_thickness))) * al_minus_he_rl_per_cm;
    } else if ((r_track_1 > (cell_radius + wall_thickness)) && (std::fabs(x_track_1) < hanger_half_width) &&
               (r_track_2 > (cell_radius + wall_thickness))) {
      t_after = t_after + (hanger_thickness) / cos_exit * al_minus_he_rl_per_cm;
    } else if ((std::fabs(x_track_1) > hanger_half_width) && (std::fabs(x_track_2) < hanger_half_width) &&
               (r_track_2 > (cell_radius + wall_thickness))) {
      // COS(ATAN(.)) is folded by gfortran into 1/SQRT(x*x+1): reproduced exactly
      const double r_hanger_edge = std::fabs(hanger_half_width / fc::cos_atan_gfortran(y_track_1 / x_track_1));
      t_after = t_after + (path(r_hanger_edge) - path(r_track_2)) * al_minus_he_rl_per_cm;
    } else if (std::fabs(x_track_2) > hanger_half_width) {
      t_after = t_after;
    }
    // front steps of the chamber
    if ((material == 4) || (material == 6)) {
      if (r_track_0 < cell_radius) {
        t_after = t_after + path(r_track_0) * solid_target_rl_per_cm + (path((wall_exit_radius)) - path(cell_radius)) * al_minus_he_rl_per_cm;
      } else {
        t_after = t_after + path(cell_radius) * solid_target_rl_per_cm + (path((wall_exit_radius)) - path(cell_radius)) * al_minus_he_rl_per_cm;
      }
    } else if ((material == 1) || (material == 2)) {
      if (r_track_3 < front_inner_radius) {
        t_after = t_after + (path((wall_exit_radius)) - path(cell_radius)) * al_minus_he_rl_per_cm + path(cell_radius) * pol_target_rl_per_cm;
      } else if ((r_track_3 > front_inner_radius) && (r_track_3 < cell_radius)) {
        t_after = t_after + (path((wall_exit_radius)) - path(cell_radius) + path(r_track_3) - path(front_inner_radius)) * al_minus_he_rl_per_cm +
               (path(cell_radius) - path(r_track_3) + path(front_inner_radius)) * pol_target_rl_per_cm;
      } else if ((r_track_3 > cell_radius) && (r_track_4 < front_outer_radius)) {
        t_after = t_after + (path((wall_exit_radius)) - path(front_inner_radius)) * al_minus_he_rl_per_cm + path(front_inner_radius) * pol_target_rl_per_cm;
      } else if ((r_track_4 > front_outer_radius) && (r_track_4 < (cell_radius + wall_thickness))) {
        t_after = t_after + (path(wall_exit_radius) - path(r_track_4) + path(front_outer_radius) - path(front_inner_radius)) * al_minus_he_rl_per_cm +
               (path(r_track_4) - path(front_outer_radius) + path(front_inner_radius)) * pol_target_rl_per_cm;
      } else if (r_track_4 > (cell_radius + wall_thickness)) {
        t_after = t_after + (path(front_outer_radius) - path(front_inner_radius)) * al_minus_he_rl_per_cm + path(front_inner_radius) * pol_target_rl_per_cm;
      }
    }
  }
  (void)skip_cell_exit;

  // ---- label 100: helium inside the tail piece ----
  t_after = t_after + (cell_length + lhe_before_cell - z_vertex) * lhe_density / (lhe_X0 * std::cos(theta_h) * std::cos(phi_out));

  // tail-piece exit window flange (beam axis offset tail_piece_x_offset, no y offset)
  r_track_1 = track_at(flange_z1, tail_piece_x_offset, 0.0).r;
  r_track_2 = track_at(flange_z2, tail_piece_x_offset, 0.0).r;
  r_track_3 = track_at(flange_z3, tail_piece_x_offset, 0.0).r;
  r_track_4 = track_at(flange_z4, tail_piece_x_offset, 0.0).r;
  auto path_tail = [&](double rxy) { return path_to_circle(theta_h, phi_vertex, phi_out, r_vertex, rxy, tail_piece_x_offset, .0); };
  const double al_rl_per_cm = (al_density / al_X0);
  if ((r_track_2 < flange_radius_a) && (r_track_2 >= flange_radius_b) && (r_track_1 >= flange_radius_b) && (r_track_4 < flange_radius_a)) {
    t_after = t_after + (path_tail(r_track_2) - path_tail(r_track_1)) * al_rl_per_cm;
  } else if ((r_track_2 < flange_radius_a) && (r_track_2 >= flange_radius_b) && (r_track_1 < flange_radius_b) && (r_track_4 < flange_radius_a)) {
    t_after = t_after + (path_tail(r_track_2) - path_tail(flange_radius_b)) * al_rl_per_cm;
  } else if ((r_track_2 < flange_radius_a) && (r_track_2 >= flange_radius_b) && (r_track_1 >= flange_radius_b) && (r_track_4 >= flange_radius_a)) {
    t_after = t_after + (path_tail(r_track_2) - path_tail(r_track_1)) * al_rl_per_cm + (path_tail(r_track_4) - path_tail(flange_radius_a)) * al_rl_per_cm;
  } else if ((r_track_2 < flange_radius_a) && (r_track_2 >= flange_radius_b) && (r_track_1 < flange_radius_b) && (r_track_4 >= flange_radius_a)) {
    t_after = t_after + (path_tail(r_track_2) - path_tail(flange_radius_b)) * al_rl_per_cm + (path_tail(r_track_4) - path_tail(flange_radius_a)) * al_rl_per_cm;
  } else if ((r_track_2 >= flange_radius_a) && (r_track_1 >= flange_radius_b) && (r_track_4 < flange_radius_d)) {
    t_after = t_after + (path_tail(r_track_4) - path_tail(r_track_1)) * al_rl_per_cm;
  } else if ((r_track_2 >= flange_radius_a) && (r_track_3 < flange_radius_d) && (r_track_1 >= flange_radius_b) && (r_track_4 >= flange_radius_d)) {
    t_after = t_after + (path_tail(flange_radius_d) - path_tail(r_track_1)) * al_rl_per_cm;
  } else if ((r_track_2 >= flange_radius_a) && (r_track_3 >= flange_radius_d) && (r_track_1 >= flange_radius_b) && (r_track_4 >= flange_radius_d)) {
    t_after = t_after + (path_tail(r_track_3) - path_tail(r_track_1)) * al_rl_per_cm;
  } else if ((r_track_2 < flange_radius_a) && (r_track_3 < flange_radius_d) && (r_track_1 < flange_radius_b) && (r_track_4 >= flange_radius_a)) {
    t_after = t_after + (path_tail(r_track_4) - path_tail(flange_radius_a)) * al_rl_per_cm;
  }
  if (r_track_1 < flange_radius_b) {  // through the tail-piece window
    t_after = t_after + tail_piece_rl / cos_exit;
  }

  // 4 K shield window (always crossed for the three spectrometers)
  t_after = t_after + shield_4K_rl / cos_exit;

  // N2 shield: thin part inside radius N2EXR
  double r_track = std::pow(ipow<2>((n2_exit_distance + cell_length / 2 - z_vertex) * tan_theta_h + x_vertex) +
                              ipow<2>((n2_exit_distance + cell_length / 2 - z_vertex) * tan_phi_out / cos_theta_h + y_vertex),
                          .5);
  if (r_track < n2_exit_thin_radius) {
    t_after = t_after + n2_exit_thin_rl;
  } else {
    t_after = t_after + n2_exit_thick_rl;
  }

  // OVC tank exit window: thin inner part [A], thick outer part [B]
  r_track = std::pow(ipow<2>((tank_radius + exit_flange_z + cell_length / 2 - z_vertex) * tan_theta_h + x_vertex) +
                       ipow<2>((tank_radius + exit_flange_z + cell_length / 2 - z_vertex) * tan_phi_out / cos_theta_h + y_vertex),
                   .5);
  if (r_track < tank_exit_thin_radius) {
    t_after = t_after + tank_exit_thin_rl;
  } else if (r_track < exit_flange_inner_diameter / 2) {
    t_after = t_after + tank_exit_thick_rl;
  }

  // ---- label 150: spectrometer (Al window, Mylar/polyethylene, He gas, air) ----
  if (spectrometer < 1 || spectrometer > 3) {
    std::printf(" ERROR:INVALID SPECTROMETER VALUE (J=1,2,or3)\n");
    return;
  }
  const Spectrometer& sp = (spectrometer == 1) ? spectrometer_2p75deg : (spectrometer == 2) ? spectrometer_5p5deg : spectrometer_10p5deg;
  t_after = t_after + spect_al_window_thickness * al_density / (al_X0 * std::cos(phi_out) * std::cos(theta_h)) +
         sp.window_thickness * sp.window_density / sp.window_X0 + sp.he_bag_length * he_gas_density / lhe_X0 + sp.air_length * air_density / air_X0;
}

}  // namespace rcslacpol::target
