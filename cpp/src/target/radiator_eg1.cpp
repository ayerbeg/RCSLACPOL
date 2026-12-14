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
  // ---- window radiation lengths [X0] ----
  const double beam_entrance_rl = 0.0008;     // upstream vacuum vessel entrance, 71 um Al
  const double heat_shield_entrance_rl = 0.0000113;   // heat shield entrance, 10 um Al
  const double banjo_entrance_rl = 0.0008;      // banjo entrance, 71 um Al
  const double minicup_entrance_rl = 0.000445;  // EG1b: Kapton mini-cup entrance, 127 um
  const double cell_entrance_rl = 0.0000124;  // target cell entrance, 11 um Al
  const double lhe_before_cell_rl = 0.000384;   // 0.25 cm of LHe before the cell
  const double cell_exit_rl = eg1b_ ? double(0.000176)   // EG1b: 50 um Kapton
                                    : double(0.000158);  // EG1a: 45 um Kapton
  const double minicup_exit_rl = 0.000445;  // EG1b: Kapton mini-cup exit, 127 um
  const double banjo_exit_rl = 0.0008;      // banjo exit, 71 um Al
  const double shield_4K_rl_1 = 0.00022, shield_4K_rl_2 = 0.0012, shield_4K_rl_3 = 0.00084;
  const double shield_100K_rl_1 = 0.00022, shield_100K_rl_2 = 0.00136, shield_100K_rl_3 = 0.001;
  const double superinsulation_rl_1 = 0.000001, superinsulation_rl_2 = 0.0000362;
  const double ovc_exit_rl = 0.0031;
  // ---- cell ----
  const double cell_length = 1.0, cell_radius = 0.73, wall_thickness = 0.02, carbon_length = 0.227;
  const double nmr_thickness = 0.00838;
  // ---- densities [g/cm3] and radiation lengths [g/cm2] ----
  const double lhe_density = 0.145, nh3_density = 0.917, nd3_density = 1.056, carbon_density = 2.265, pctfe_density = 2.2;
  const double nmr_density = 6.391;
  const double lhe_X0 = 94.32, nh3_X0 = 43.26, nd3_X0 = 50.5002, carbon_X0 = 42.70,
               pctfe_X0 = 34.84;
  const double cu_X0 = 12.8616, fep_X0 = 37.84;
  const double nmr_X0 = 0.38 * fep_X0 + 0.62 * cu_X0;
  const double nd3_packing = 0.58, nh3_packing = 0.58;  // packing fractions
  // ---- z positions and radii [cm] ----
  const double cell_exit_z = -54.5;
  const double carbon_exit_z = -55.5 + carbon_length;
  const double banjo_exit_z = -54.25, banjo_exit_radius = 2.1;
  const double shield_4K_radius = 12.9, shield_4K_radius_1 = 2.05, shield_4K_radius_2 = 2.55;
  const double shield_100K_radius = 27.1, shield_100K_radius_1 = 2.55, shield_100K_radius_2 = 3.8;
  const double superinsulation_radius = 27.1;
  const double ovc_exit_radius = 34.8;

  // layer[n][1] = z of layer n, layer[n][2] = radius at which the track crosses it [cm]
  double layer[7][3] = {};
  if (material == 3) {
    layer[1][1] = -55.5 + carbon_length;  // carbon exit
  } else {
    layer[1][1] = -54.5;  // target exit window
  }
  layer[2][1] = -54.25;  // banjo exit window
  layer[3][1] = -46.0;   // 4 K shield
  layer[4][1] = -36.0;   // 100 K shield
  layer[5][1] = -35.0;   // super-insulation
  layer[6][1] = -30.6;   // OVC exit window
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
    if (z_vertex < (-55. - cell_length / 2)) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE C12 TARGET\n");
      return;
    }
    if (z_vertex > (-55. - cell_length / 2 + carbon_length)) {
      std::printf(" ERROR:SCATTERING POINT OUTSIDE C12 TARGET\n");
      return;
    }
  }
  r_vertex = std::pow(ipow<2>(x_vertex) + ipow<2>(y_vertex), 0.5);
  if (r_vertex > cell_radius) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]\n");
    return;
  }
  if (z_vertex > (-55. + cell_length / 2)) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]\n");
    return;
  }
  if (z_vertex < (-55. - cell_length / 2)) {
    std::printf(" ERROR:SCATTERING POINT OUTSIDE TARGET[1,2,4]\n");
    return;
  }

  // ---- before the vertex ----
  if (eg1b_) {
    t_before = beam_entrance_rl + heat_shield_entrance_rl + banjo_entrance_rl + minicup_entrance_rl + lhe_before_cell_rl + cell_entrance_rl;
  } else {
    t_before = beam_entrance_rl + heat_shield_entrance_rl + banjo_entrance_rl + lhe_before_cell_rl + cell_entrance_rl;
  }
  const double path_before = std::fabs(-55.5 - z_vertex);  // path in the cell before the vertex
  if (material == 1) {
    t_before = t_before + path_before * nd3_packing * nd3_density / nd3_X0 + path_before * (1 - nd3_packing) * lhe_density / lhe_X0;
  } else if (material == 2) {
    t_before = t_before + path_before * nh3_packing * nh3_density / nh3_X0 + path_before * (1 - nh3_packing) * lhe_density / lhe_X0;
  } else if (material == 3) {
    t_before = t_before + path_before * carbon_density / carbon_X0;
  } else if (material == 4) {
    t_before = t_before + path_before * lhe_density / lhe_X0;
  } else {
    std::printf(" ERROR:INVALID FLAG (I=1to4 only)\n");
    return;
  }

  // target material per cm (SAVEd: for I = 3, 4 the stale/zero value is used, defect B40)
  if (material == 1) {
    pol_target_rl_per_cm_ = nd3_packing * (nd3_density / nd3_X0) + (1 - nd3_packing) * (lhe_density / lhe_X0);
  } else if (material == 2) {
    pol_target_rl_per_cm_ = nh3_packing * (nh3_density / nh3_X0) + (1 - nh3_packing) * (lhe_density / lhe_X0);
  }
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
    const double cos_exit_abs = std::fabs(std::cos(theta_h) * std::cos(phi_out));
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
        t_after = t_after + ((banjo_exit_rl + minicup_exit_rl) / std::fabs(std::cos(theta_h) * std::cos(phi_out))) +
               path_outside * lhe_density / lhe_X0;
      } else {
        t_after = t_after + (banjo_exit_rl / std::fabs(std::cos(theta_h) * std::cos(phi_out))) + path_outside * lhe_density / lhe_X0;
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
        t_after = t_after + ((banjo_exit_rl + minicup_exit_rl) / std::fabs((std::cos(theta_h) * std::cos(phi_out))) +
                       path_outside * lhe_density / lhe_X0);
      } else {
        t_after = t_after + (banjo_exit_rl / (std::cos(theta_h) * std::cos(phi_out)) + path_outside * lhe_density / lhe_X0);
      }
    }
  }

  // ---- 4 K shield: inner foil / tape overlap / outer part ----
  if (layer[3][2] > shield_4K_radius) {
    std::printf(" PARTICLE OUTSDIE OF 4K SHIELD WINDOW RANGE\n");
    return;
  } else {
    if (layer[3][2] < shield_4K_radius_1) {
      t_after = t_after + shield_4K_rl_1 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
    } else {
      if (layer[3][2] < shield_4K_radius_2) {
        t_after = t_after + shield_4K_rl_2 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
      } else {
        t_after = t_after + shield_4K_rl_3 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
      }
    }
  }
  // ---- 100 K shield ----
  if (layer[4][2] > shield_100K_radius) {
    std::printf(" PARTICLE OUTSDIE OF 100K SHIELD RANGE\n");
    return;
  } else {
    if (layer[4][2] < shield_100K_radius_1) {
      t_after = t_after + shield_100K_rl_1 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
    } else {
      if (layer[4][2] < shield_100K_radius_2) {
        t_after = t_after + shield_100K_rl_2 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
      } else {
        t_after = t_after + shield_100K_rl_3 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
      }
    }
  }
  // ---- super-insulation ----
  if (layer[5][2] > superinsulation_radius) {
    std::printf(" PARTICLE OUTSDIE OF SUPERINSULATION RANGE\n");
    return;
  } else {
    // BUG (defect B39): compares the radius with the radiation length SUPERINSRL1
    // (1e-6) instead of the hole radius (3.5 cm, SUPERINSR1), so the thick part is
    // always used.  Reproduced.
    if (layer[5][2] < superinsulation_rl_1) {
      t_after = t_after + superinsulation_rl_1 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
    } else {
      t_after = t_after + superinsulation_rl_2 / std::fabs(std::cos(theta_h) * std::cos(phi_out));
    }
  }
  // ---- OVC exit window ----
  if (layer[6][2] > ovc_exit_radius) {
    std::printf(" PARTICLE OUTSDIE OF OVC WINDOW RANGE\n");
    return;
  } else {
    t_after = t_after + ovc_exit_rl / std::fabs(std::cos(theta_h) * std::cos(phi_out));
  }
  // remaining material up to the CLAS drift chambers (lumped constant)
  t_after = t_after + 0.01143;
}

}  // namespace rcslacpol::target
