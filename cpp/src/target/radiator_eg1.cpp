/*
 * radiator_eg1.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rleg1.f, rleg1b.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file radiator_eg1.cpp
 * @brief JLab CLAS EG1a/EG1b target radiator model: faithful port of RLEG1 + RADXY
 *        (rleg1.f) and RLEG1B + RADXY1 (rleg1b.f).
 *
 * Geometry (CLAS frame, cm): 1 cm long cell of radius 0.73 cm centred at z = -55,
 * PCTFE wall, NMR coil, banjo (He bath) exit window at z = -54.25, 4 K shield
 * (z = -46), 100 K shield (z = -36), super-insulation (z = -35), OVC exit (z = -30.6).
 * Differences EG1b vs EG1a: mini-cup Kapton entrance/exit windows (127 um each) and a
 * 50 um (instead of 45 um) Kapton target exit window.
 * All constants are REAL*4 literals stored in REAL*8 variables in the Fortran (double here).
 */
#include <cmath>
#include <cstdio>

#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/target/radiator_models.hpp"

namespace rcslacpol::target {

using fc::ipow;

double RadiatorEG1::radius_at_plane(double theta_h, double phi_out, double x_vertex, double y_vertex, double z_vertex, double z_plane) {
  // Straight-line track from the vertex: transverse distance from the axis at z_plane.
  const double x_plane = (((z_plane - z_vertex) * std::tan(theta_h)) + x_vertex);
  const double y_plane = (((z_plane - z_vertex) * std::tan(phi_out)) + y_vertex);
  return std::sqrt((ipow<2>(x_plane)) + (ipow<2>(y_plane)));
}

void RadiatorEG1::radiation_lengths(double& t_after, double& t_before, double x_vertex, double y_vertex, double z_vertex, double theta_h,
                          double phi_out, int material) {
  using namespace materials;  // constants: radiator_models.hpp
  using namespace eg1;
  const double cell_exit_rl = eg1b_ ? cell_exit_rl_eg1b : cell_exit_rl_eg1a;

  // layer[n][1] = z of layer n, layer[n][2] = radius at which the track crosses it [cm]
  double layer[7][3] = {};
  if (material == 3) {
    layer[1][1] = carbon_exit_z;
  } else {
    layer[1][1] = cell_exit_z;  // target exit window
  }
  layer[2][1] = banjo_exit_z;
  layer[3][1] = shield_4K_z;
  layer[4][1] = shield_100K_z;
  layer[5][1] = superinsulation_z;
  layer[6][1] = ovc_exit_z;
  for (int n = 1; n < 7; ++n) layer[n][2] = radius_at_plane(theta_h, phi_out, x_vertex, y_vertex, z_vertex, layer[n][1]);

  t_after = 0.0;
  t_before = 0.0;
  double r_vertex;
  if (material == 3) {
    r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
    if (r_vertex > cell_radius) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE C12 TARGET\n");
      return;
    }
    if (z_vertex < (cell_center_z - cell_length / 2)) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE C12 TARGET\n");
      return;
    }
    if (z_vertex > (cell_center_z - cell_length / 2 + carbon_length)) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE C12 TARGET\n");
      return;
    }
  }
  r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
  if (r_vertex > cell_radius) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]\n");
    return;
  }
  if (z_vertex > (cell_center_z + cell_length / 2)) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]\n");
    return;
  }
  if (z_vertex < (cell_center_z - cell_length / 2)) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]\n");
    return;
  }

  // ---- before the vertex ----
  if (eg1b_) {
    t_before = beam_entrance_rl + heat_shield_entrance_rl + banjo_entrance_rl + minicup_entrance_rl + lhe_before_cell_rl + cell_entrance_rl;
  } else {
    t_before = beam_entrance_rl + heat_shield_entrance_rl + banjo_entrance_rl + lhe_before_cell_rl + cell_entrance_rl;
  }
  const double path_before = std::fabs(cell_entrance_z - z_vertex);  // path in the cell before the vertex
  // polarized targets: 1 = ND3, 2 = NH3
  const double packing = (material == 1) ? nd3_packing : nh3_packing;
  const double pol_density = (material == 1) ? nd3_density : nh3_density;
  const double pol_X0 = (material == 1) ? nd3_X0 : nh3_X0;
  if (material == 1 || material == 2) {
    t_before = t_before + path_before * packing * pol_density / pol_X0 + path_before * (1 - packing) * lhe_density / lhe_X0;
  } else if (material == 3) {
    t_before = t_before + path_before * carbon_density / carbon_X0;
  } else if (material == 4) {
    t_before = t_before + path_before * lhe_density / lhe_X0;
  } else {
    std::printf(" ERROR:INVALID FLAG (I=1to4 only)\n");
    return;
  }

  // target material per cm (SAVEd: for I = 3, 4 the stale/zero value is used, defect B40)
  if (material == 1 || material == 2)
    pol_target_rl_per_cm_ = packing * (pol_density / pol_X0) + (1 - packing) * (lhe_density / lhe_X0);
  const double pol_target_rl_per_cm = pol_target_rl_per_cm_;
  const double cos_exit_abs = std::fabs((std::cos(theta_h) * std::cos(phi_out)));

  // ---- after the vertex: cell exit (end window or side wall + NMR coil) ----
  double path_to_plane, dr_to_plane, angle_to_axis, dr_beyond_cell, path_in_wall, path_in_target, dr_beyond_wall, path_in_nmr, dr_beyond_nmr, path_outside;
  if (material != 3) {
    if (layer[1][2] < cell_radius) {
      t_after = t_after + pol_target_rl_per_cm * std::fabs(cell_exit_z - z_vertex) / cos_exit_abs + cell_exit_rl / cos_exit_abs;
    } else if (layer[1][2] < (cell_radius + wall_thickness)) {
      r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
      dr_to_plane = layer[1][2] - r_vertex;
      path_to_plane = std::pow(ipow<2>(cell_exit_z - z_vertex) + ipow<2>(dr_to_plane), 0.5);
      angle_to_axis = std::asin(dr_to_plane / path_to_plane);
      dr_beyond_cell = layer[1][2] - cell_radius;
      path_in_wall = dr_beyond_cell / std::sin(angle_to_axis);
      path_in_target = path_to_plane - path_in_wall;
      t_after = t_after + pol_target_rl_per_cm * path_in_target + (pctfe_density / pctfe_X0) * path_in_wall + cell_exit_rl / cos_exit_abs;
    } else if (layer[1][2] < (cell_radius + wall_thickness + nmr_thickness)) {
      r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
      dr_to_plane = layer[1][2] - r_vertex;
      path_to_plane = std::pow(ipow<2>(cell_exit_z - z_vertex) + ipow<2>(dr_to_plane), 0.5);
      angle_to_axis = std::asin(dr_to_plane / path_to_plane);
      dr_beyond_wall = layer[1][2] - cell_radius - wall_thickness;
      path_in_nmr = dr_beyond_wall / std::sin(angle_to_axis);
      dr_beyond_cell = layer[1][2] - cell_radius;
      path_in_wall = dr_beyond_cell / std::sin(angle_to_axis) - path_in_nmr;
      path_in_target = path_to_plane - path_in_wall - path_in_nmr;
      t_after = t_after + pol_target_rl_per_cm * path_in_target + (pctfe_density / pctfe_X0) * path_in_wall + (nmr_density / nmr_X0) * path_in_nmr;
    } else {
      r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
      dr_to_plane = layer[1][2] - r_vertex;
      path_to_plane = std::pow(ipow<2>(cell_exit_z - z_vertex) + ipow<2>(dr_to_plane), 0.5);
      angle_to_axis = std::asin(dr_to_plane / path_to_plane);
      dr_beyond_nmr = layer[1][2] - (cell_radius + wall_thickness + nmr_thickness);
      path_outside = dr_beyond_nmr / std::sin(angle_to_axis);
      dr_beyond_wall = layer[1][2] - cell_radius - wall_thickness;
      path_in_nmr = dr_beyond_wall / std::sin(angle_to_axis) - path_outside;
      dr_beyond_cell = layer[1][2] - cell_radius;
      path_in_wall = dr_beyond_cell / std::sin(angle_to_axis) - path_in_nmr - path_outside;
      path_in_target = path_to_plane - path_in_wall - path_in_nmr - path_outside;
      t_after = t_after + pol_target_rl_per_cm * path_in_target + (pctfe_density / pctfe_X0) * path_in_wall + (nmr_density / nmr_X0) * path_in_nmr +
             (lhe_density / lhe_X0) * path_outside;
    }
  }
  if (material == 3) {  // carbon target (POLTARGETRL instead of CARBONTARGETRL: defect B40)
    if (layer[1][2] < cell_radius) {
      t_after = t_after + pol_target_rl_per_cm * std::fabs(carbon_exit_z - z_vertex) / cos_exit_abs + cell_exit_rl / cos_exit_abs;
    } else if (layer[1][2] < (cell_radius + wall_thickness)) {
      r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
      dr_to_plane = layer[1][2] - r_vertex;
      path_to_plane = std::pow(ipow<2>(std::fabs(carbon_exit_z - z_vertex)) + ipow<2>(dr_to_plane), 0.5);
      angle_to_axis = std::asin(dr_to_plane / path_to_plane);
      dr_beyond_cell = layer[1][2] - cell_radius;
      path_in_wall = dr_beyond_cell / std::sin(angle_to_axis);
      path_in_target = path_to_plane - path_in_wall;
      t_after = t_after + pol_target_rl_per_cm * path_in_target + (pctfe_density / pctfe_X0) * path_in_wall + cell_exit_rl / cos_exit_abs;
    } else {
      r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
      dr_to_plane = layer[1][2] - r_vertex;
      path_to_plane = std::pow(ipow<2>(std::fabs(cell_exit_z - z_vertex)) + ipow<2>(dr_to_plane), 0.5);
      angle_to_axis = std::asin(dr_to_plane / path_to_plane);
      dr_beyond_nmr = layer[1][2] - (cell_radius + wall_thickness);
      path_outside = dr_beyond_nmr / std::sin(angle_to_axis);
      dr_beyond_cell = layer[1][2] - cell_radius;
      path_in_wall = dr_beyond_cell / std::sin(angle_to_axis) - path_outside;
      path_in_target = path_to_plane - path_in_wall - path_outside;
      t_after = t_after + pol_target_rl_per_cm * path_in_target + (pctfe_density / pctfe_X0) * path_in_wall + (lhe_density / lhe_X0) * path_outside;
    }
  }

  // ---- helium bath and banjo exit window (with acceptance cut) ----
  if (material != 3) {
    if (layer[2][2] > banjo_exit_radius) {
      std::printf(" PARTICLE OUTSIDE OF BANJO EXIT WINDOW RANGE\n");
      return;
    } else {
      r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
      path_to_plane = std::pow(ipow<2>(layer[2][2] - r_vertex) + ipow<2>(banjo_exit_z - z_vertex), 0.5);
      path_in_target = std::pow(ipow<2>(layer[1][2] - r_vertex) + ipow<2>(cell_exit_z - z_vertex), 0.5);
      path_outside = path_to_plane - path_in_target;
      if (eg1b_) {
        t_after = t_after + ((banjo_exit_rl + minicup_exit_rl) / cos_exit_abs) +
               path_outside * lhe_density / lhe_X0;
      } else {
        t_after = t_after + (banjo_exit_rl / cos_exit_abs) + path_outside * lhe_density / lhe_X0;
      }
    }
  }
  if (material == 3) {
    if (layer[2][2] > banjo_exit_radius) {
      std::printf(" PARTICLE OUTSDIE OF BANJO EXIT WINDOW RANGE\n");
      return;
    } else {
      r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
      path_to_plane = std::pow(ipow<2>(layer[2][2] - r_vertex) + ipow<2>(banjo_exit_z - z_vertex), 0.5);
      path_in_target = std::pow(ipow<2>(layer[1][2] - r_vertex) + ipow<2>(carbon_exit_z - z_vertex), 0.5);
      path_outside = path_to_plane - path_in_target;
      if (eg1b_) {
        t_after = t_after + ((banjo_exit_rl + minicup_exit_rl) / cos_exit_abs +
                       path_outside * lhe_density / lhe_X0);
      } else {
        t_after = t_after + (banjo_exit_rl / (std::cos(theta_h) * std::cos(phi_out)) + path_outside * lhe_density / lhe_X0);  // no fabs here (Fortran)
      }
    }
  }

  // ---- 4 K shield: inner foil / tape overlap / outer part ----
  // A heat shield: inner foil (r < r1), foil/tape overlap (r < r2), outer part; false if
  // the track misses its window (r > r_out).
  auto cross_shield = [&](double r, double r_out, double r1, double r2, double rl1, double rl2, double rl3, const char* message) {
    if (r > r_out) {
      std::printf("%s", message);
      return false;
    }
    if (r < r1) {
      t_after = t_after + rl1 / cos_exit_abs;
    } else if (r < r2) {
      t_after = t_after + rl2 / cos_exit_abs;
    } else {
      t_after = t_after + rl3 / cos_exit_abs;
    }
    return true;
  };
  if (!cross_shield(layer[3][2], shield_4K_radius, shield_4K_radius_1, shield_4K_radius_2, shield_4K_rl_1, shield_4K_rl_2,
                    shield_4K_rl_3, " PARTICLE OUTSDIE OF 4K SHIELD WINDOW RANGE\n"))
    return;
  // ---- 100 K shield ----
  if (!cross_shield(layer[4][2], shield_100K_radius, shield_100K_radius_1, shield_100K_radius_2, shield_100K_rl_1,
                    shield_100K_rl_2, shield_100K_rl_3, " PARTICLE OUTSDIE OF 100K SHIELD RANGE\n"))
    return;
  // ---- super-insulation ----
  if (layer[5][2] > superinsulation_radius) {
    std::printf(" PARTICLE OUTSDIE OF SUPERINSULATION RANGE\n");
    return;
  } else {
    // BUG (defect B39): compares the radius with the radiation length SUPERINSRL1
    // (1e-6) instead of the hole radius (3.5 cm, SUPERINSR1), so the thick part is
    // always used.  Reproduced.
    if (layer[5][2] < superinsulation_rl_1) {
      t_after = t_after + superinsulation_rl_1 / cos_exit_abs;
    } else {
      t_after = t_after + superinsulation_rl_2 / cos_exit_abs;
    }
  }
  // ---- OVC exit window ----
  if (layer[6][2] > ovc_exit_radius) {
    std::printf(" PARTICLE OUTSDIE OF OVC WINDOW RANGE\n");
    return;
  } else {
    t_after = t_after + ovc_exit_rl / cos_exit_abs;
  }
  // remaining material up to the CLAS drift chambers (lumped constant)
  t_after = t_after + rest_to_drift_chambers_rl;
}

}  // namespace rcslacpol::target
