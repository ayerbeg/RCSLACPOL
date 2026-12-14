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
  // NMR coil material [cm^2 per unit length], DATA PCOIL_MAT(3,5), DCOIL_MAT(3,3)
  // (column-major: PCOIL_MAT(row, set)); row 1 = Al, rows 2+3 = CuNi.
  static constexpr double proton_coil_material[5][3] = {{0.0, 0.0, 0.0},
                                             {0.00122849, 0.0, 0.0},
                                             {0.0, 0.00076449, 0.00032764},
                                             {0.00286733, 0.0, 0.0},
                                             {0.0, 0.00178434, 0.00076472}};
  static constexpr double deuteron_coil_material[3][3] = {
      {0.0, 0.0, 0.0}, {0.0143392, 0.0, 0.0}, {0.0, 0.00892329, 0.00382427}};
  auto proton_coil_area = [&](int row, int set) { return proton_coil_material[set - 1][row - 1]; };
  auto deuteron_coil_area = [&](int row, int set) { return deuteron_coil_material[set - 1][row - 1]; };

  // ---- windows before the target [X0] ----
  const double collimator_exit_rl = .00086;     // 0.003" Al collimator exit
  const double tank_entrance_rl = .00086;      // 0.003" Al tank entrance
  const double tail_piece2_rl = .00086;  // 0.003" Al tail piece #2 window
  const double tail_piece3_rl = .00143;  // 0.005" Al tail piece #3 window
  const double n2_shield_entrance_rl = .000428;       // 0.0015" Al N2 shield entrance
  const double shield_4K_rl = .000286;       // 0.001" Al 4 K shield window
  const double end_cap_rl = .00254 * (2.7 / 24.01 - .145 / 94.32);
  // ---- cell ----
  const double cell_length = 3.0, cell_radius = 1.3564, wall_thickness = 0.06731;
  const double hanger_thickness = 0.3175, hanger_half_width = 1.50876;
  const double front_inner_radius = 1.31826, front_outer_radius = 1.39065, front_step3_z = 0.7747, front_step4_z = 0.6604;
  const double flange_z1 = 3.2, flange_z2 = 3.685, flange_z3 = 4.64, flange_z4 = 4.874;
  const double flange_radius_a = 1.75, flange_radius_b = 1.651, flange_radius_c = 1.845 /* declared, never used */, flange_radius_d = 2.22;
  (void)flange_radius_c;
  const double tail_piece_x_offset = -.12;
  // ---- densities [g/cm3] and radiation lengths [g/cm2] ----
  const double lhe_density = .145, nh3_density = .917, lid_density = .82, carbon_density = 2.265, be_density = 1.85, al_density = 2.7;
  const double lhe_X0 = 94.32, nh3_X0 = 43.26, lid_X0 = 80.42, carbon_X0 = 42.70, be_X0 = 65.19,
               al_X0 = 24.01;
  const double lid_packing = .58, nh3_packing = .58;
  // ---- after the target ----
  const double n2_exit_thick_rl = .001857, n2_exit_thin_rl = .000428, n2_exit_thin_radius = 2.54, n2_exit_distance = 41.91;
  const double tank_exit_thin_rl = .001143, tank_exit_thick_rl = .00428, tank_radius = 46.355;
  const double tank_exit_thin_radius = 1.651, exit_flange_inner_diameter = 31.2, exit_flange_z = 2.4;
  const double carbon_radius = .5004, carbon_small_length = .6883, be_small_length = .6883, solid_target_back_z = 1.463;
  const double nmr_cuni_density = 8.90, nmr_cuni_X0 = 12.76, nmr_al_density = 2.7, nmr_al_X0 = 24.01;

  t_after = 0.0;
  t_before = 0.0;
  const double coil_al_area = proton_coil_area(1, proton_coil_set) + deuteron_coil_area(1, deuteron_coil_set);
  const double coil_cuni_area = proton_coil_area(2, proton_coil_set) + proton_coil_area(3, proton_coil_set) + deuteron_coil_area(2, deuteron_coil_set) + deuteron_coil_area(3, deuteron_coil_set);
  const double nmr_coil_rl_per_cm =
      (coil_al_area * (nmr_al_density / nmr_al_X0 - lhe_density / lhe_X0) + coil_cuni_area * (nmr_cuni_density / nmr_cuni_X0 - lhe_density / lhe_X0)) /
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
  if (material == 1) {
    t_before = t_before + z_vertex * lid_packing * lid_density / lid_X0 + (z_vertex * (1 - lid_packing) + .192) * lhe_density / lhe_X0 + nmr_coil_rl_per_cm * z_vertex;
  } else if (material == 2) {
    t_before = t_before + z_vertex * nh3_packing * nh3_density / nh3_X0 + (z_vertex * (1 - nh3_packing) + .192) * lhe_density / lhe_X0 + nmr_coil_rl_per_cm * z_vertex;
  } else if (material == 3) {
    t_before = t_before + (z_vertex - (cell_length - carbon_small_length)) * carbon_density / carbon_X0 +
           (cell_length - carbon_small_length + .192) * lhe_density / lhe_X0 - end_cap_rl;
  } else if (material == 4) {
    t_before = t_before + (.192 + front_step3_z) * lhe_density / lhe_X0 + (z_vertex - front_step3_z) * carbon_density / carbon_X0;
  } else if (material == 5) {
    t_before = t_before + (z_vertex - (cell_length - be_small_length)) * be_density / be_X0 +
           (cell_length - be_small_length + .192) * lhe_density / lhe_X0 - end_cap_rl;
  } else if (material == 6) {
    t_before = t_before + (.192 + front_step3_z) * lhe_density / lhe_X0 + (z_vertex - front_step3_z) * be_density / be_X0;
  } else {
    std::printf(" ERROR:INVALID FLAG (I=1to6 only)\n");
    return;
  }

  // ---- transverse positions of the track at the relevant z planes ----
  const double tan_theta_h = std::tan(theta_h), tan_phi_out = std::tan(phi_out), cos_theta_h = std::cos(theta_h);
  const double x_vertex = r_vertex * std::cos(phi_vertex), y_vertex = r_vertex * std::sin(phi_vertex);
  const double x_track_0 = (solid_target_back_z - z_vertex) * tan_theta_h + x_vertex - x_beam_offset;
  const double y_track_0 = (solid_target_back_z - z_vertex) * tan_phi_out / cos_theta_h + y_vertex - y_beam_offset;
  const double r_track_0 = std::pow(ipow<2>(x_track_0) + ipow<2>(y_track_0), 0.5);
  double x_track_1 = (cell_length - z_vertex) * tan_theta_h + x_vertex - x_beam_offset;
  double y_track_1 = (cell_length - z_vertex) * tan_phi_out / cos_theta_h + y_vertex - y_beam_offset;
  double r_track_1 = std::pow(ipow<2>(x_track_1) + ipow<2>(y_track_1), 0.5);
  double x_track_2, y_track_2;
  if (z_vertex < (cell_length - hanger_thickness)) {
    x_track_2 = (cell_length - z_vertex - hanger_thickness) * tan_theta_h + x_vertex - x_beam_offset;
    y_track_2 = (cell_length - z_vertex - hanger_thickness) * tan_phi_out / cos_theta_h + y_vertex - y_beam_offset;
  } else {
    x_track_2 = x_vertex;
    y_track_2 = y_vertex;
  }
  double r_track_2 = std::pow(ipow<2>(x_track_2) + ipow<2>(y_track_2), 0.5);
  double x_track_3, y_track_3;
  if (z_vertex < (front_step3_z)) {
    x_track_3 = (front_step3_z - z_vertex) * tan_theta_h + x_vertex - x_beam_offset;
    y_track_3 = (front_step3_z - z_vertex) * tan_phi_out / cos_theta_h + y_vertex - y_beam_offset;
  } else {
    x_track_3 = x_vertex;
    y_track_3 = y_vertex;
  }
  double r_track_3 = std::pow(ipow<2>(x_track_3) + ipow<2>(y_track_3), 0.5);
  double x_track_4, y_track_4;
  if (z_vertex < (front_step4_z)) {
    x_track_4 = (front_step4_z - z_vertex) * tan_theta_h + x_vertex - x_beam_offset;
    y_track_4 = (front_step4_z - z_vertex) * tan_phi_out / cos_theta_h + y_vertex - y_beam_offset;
  } else {
    x_track_4 = x_vertex;
    y_track_4 = y_vertex;
  }
  double r_track_4 = std::pow(ipow<2>(x_track_4) + ipow<2>(y_track_4), 0.5);

  // target material minus the helium it displaces [X0/cm]
  if (material == 1) {
    pol_target_rl_per_cm_ = lid_packing * (lid_density / lid_X0 - lhe_density / lhe_X0) + nmr_coil_rl_per_cm;
  } else if (material == 2) {
    pol_target_rl_per_cm_ = nh3_packing * (nh3_density / nh3_X0 - lhe_density / lhe_X0) + nmr_coil_rl_per_cm;
  } else if ((material == 4) || (material == 3)) {
    solid_target_rl_per_cm_ = (carbon_density / carbon_X0 - lhe_density / lhe_X0);
  } else if ((material == 6) || (material == 5)) {
    solid_target_rl_per_cm_ = (be_density / be_X0 - lhe_density / lhe_X0);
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
  t_after = t_after + (cell_length + .192 - z_vertex) * lhe_density / (lhe_X0 * std::cos(theta_h) * std::cos(phi_out));

  // tail-piece exit window flange (beam axis offset tail_piece_x_offset, no y offset)
  x_track_1 = flange_z1 * tan_theta_h + x_vertex - tail_piece_x_offset;
  y_track_1 = flange_z1 * tan_phi_out / cos_theta_h + y_vertex;
  r_track_1 = std::pow(ipow<2>(x_track_1) + ipow<2>(y_track_1), .5);
  x_track_2 = flange_z2 * tan_theta_h + x_vertex - tail_piece_x_offset;
  y_track_2 = flange_z2 * tan_phi_out / cos_theta_h + y_vertex;
  r_track_2 = std::pow(ipow<2>(x_track_2) + ipow<2>(y_track_2), .5);
  x_track_3 = flange_z3 * tan_theta_h + x_vertex - tail_piece_x_offset;
  y_track_3 = flange_z3 * tan_phi_out / cos_theta_h + y_vertex;
  r_track_3 = std::pow(ipow<2>(x_track_3) + ipow<2>(y_track_3), .5);
  x_track_4 = flange_z4 * tan_theta_h + x_vertex - tail_piece_x_offset;
  y_track_4 = flange_z4 * tan_phi_out / cos_theta_h + y_vertex;
  r_track_4 = std::pow(ipow<2>(x_track_4) + ipow<2>(y_track_4), .5);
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
  const double air_X0 = 36.66, mylar_X0 = 39.95, poly_X0 = 44.8;
  const double air_density = .00129, mylar_density = 1.39, he_gas_density = .000178, poly_density = 0.935;
  const double air_length_2p75deg = 153.8, air_length_5p5deg = 34.2, air_length_10p5deg = 325;
  const double he_bag_length_2p75deg = 877, he_bag_length_5p5deg = 426, he_bag_length_10p5deg = 225;
  const double spect_al_window_thickness = 0.00254, mylar_window_thickness_2p75deg = 0.01016, mylar_window_thickness_5p5deg = 0.01016;
  const double poly_window_thickness_10p5deg = 0.01524;
  if (spectrometer == 1) {
    t_after = t_after + spect_al_window_thickness * al_density / (al_X0 * std::cos(phi_out) * std::cos(theta_h)) +
           mylar_window_thickness_2p75deg * mylar_density / mylar_X0 + he_bag_length_2p75deg * he_gas_density / lhe_X0 + air_length_2p75deg * air_density / air_X0;
  } else if (spectrometer == 2) {
    t_after = t_after + spect_al_window_thickness * al_density / (al_X0 * std::cos(phi_out) * std::cos(theta_h)) +
           mylar_window_thickness_5p5deg * mylar_density / mylar_X0 + he_bag_length_5p5deg * he_gas_density / lhe_X0 + air_length_5p5deg * air_density / air_X0;
  } else if (spectrometer == 3) {
    t_after = t_after + spect_al_window_thickness * al_density / (al_X0 * std::cos(phi_out) * std::cos(theta_h)) +
           poly_window_thickness_10p5deg * poly_density / poly_X0 + he_bag_length_10p5deg * he_gas_density / lhe_X0 + air_length_10p5deg * air_density / air_X0;
  } else {
    std::printf(" ERROR:INVALID SPECTROMETER VALUE (J=1,2,or3)\n");
  }
}

}  // namespace rcslacpol::target
