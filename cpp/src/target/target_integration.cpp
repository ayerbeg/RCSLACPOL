/*
 * target_integration.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f, inte143.f, inte155.f, integ1.f, integ1b.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file target_integration.cpp
 * @brief Target averaging of the fully radiated cross section (see the header): ports of
 *        RADCROSS, INTSIMPLE, INTE142, INTE154 (rcslacpol.f), INTE143 (inte143.f),
 *        INTE155 (inte155.f), INTEG1 (integ1.f), INTEG1B (integ1b.f).
 */
#include "rcslacpol/target/target_integration.hpp"

#include <cmath>
#include <cstdio>

#include "rcslacpol/core/constants.hpp"

namespace rcslacpol::target {

using constants::pi;

// ---------------------------------------------------------------------------------------
// Shared pieces
// ---------------------------------------------------------------------------------------

void TargetIntegration::internal_at_point(int point_index, double& Q2_out) {
  auto& flags = ctx_.flags;
  diag_ = PointDiagnostics{};
  internal_.slot = point_index;
  flags.do_polarized = true;
  flags.do_unpolarized = true;
  internal_.in_external_rc = false;  // "turn off momentarily": internal RC only, row point_index
  (void)internal_.sigma_radiated(internal_.point.E_beam, internal_.point.E_prime, internal_.point.theta_deg);
  Q2_out = internal_.point.Q2;
  // Diagnostics (not in the Fortran): the internally radiated cross sections of the row are
  // overwritten below by the fully radiated ones, so keep a copy for the output record.
  diag_.sigma_int_unpol = internal_.results.radiated_unpol[point_index];
  diag_.sigma_int_pol = internal_.results.radiated_pol[point_index];
  internal_.in_external_rc = true;
  internal_.slot = 500;  // the sigma_radiated() calls of the external RC use the scratch row 500
}

double TargetIntegration::radiator_multiplier() const {
  const auto& flags = ctx_.flags;
  // radiators_minus/plus_5pct (TARGNEG/TARGPOS): thicknesses scaled by -/+ 5 % (systematics);
  // otherwise the generalised factor (1.0 = nominal, exact identity).
  double multiplier = flags.radiator_scale;
  if (flags.radiators_minus_5pct || flags.radiators_plus_5pct) {
    if (flags.radiators_minus_5pct) multiplier = 0.95;
    if (flags.radiators_plus_5pct) multiplier = 1.05;
  }
  return multiplier;
}

void TargetIntegration::fully_radiated(double t_before, double t_after, double& sig_unpol, double& sig_unpol_no_tails,
                                 double& sig_pol) {
  auto& flags = ctx_.flags;
  const double multiplier = radiator_multiplier();
  const double t_before_scaled = t_before * multiplier;
  const double t_after_scaled = t_after * multiplier;
  note_radiators(t_before_scaled, t_after_scaled);
  const double x_cut = internal_.point.x_cut;

  if (t_before > 0.0) {  // full external calculation (radiators before and after the vertex)
    flags.do_polarized = false;
    flags.do_unpolarized = true;
    if (flags.external_code == 1) sig_unpol = external_.sigma_external_old(t_before_scaled, t_after_scaled);
    if (flags.external_code == 2) sig_unpol = external_.sigma_external_new(t_before_scaled, t_after_scaled);
    if (x_cut < 1.0) {  // same without the radiative tails (for the dilution FRC)
      flags.tails_on = false;
      if (flags.external_code == 1) sig_unpol_no_tails = external_.sigma_external_old(t_before_scaled, t_after_scaled);
      if (flags.external_code == 2) sig_unpol_no_tails = external_.sigma_external_new(t_before_scaled, t_after_scaled);
      flags.tails_on = true;
    }
    flags.do_polarized = true;
    flags.do_unpolarized = false;
    if (flags.external_code == 1) sig_pol = external_.sigma_external_old(t_before_scaled, t_after_scaled);
    if (flags.external_code == 2) sig_pol = external_.sigma_external_new(t_before_scaled, t_after_scaled);
  } else {  // external radiation after the scattering only
    flags.do_polarized = false;
    flags.do_unpolarized = true;
    if (flags.external_code == 1) sig_unpol = external_.sigma_external_old_after_only(t_after_scaled);
    if (flags.external_code == 2) sig_unpol = external_.sigma_external_new_after_only(t_after_scaled);
    if (x_cut < 1.0) {
      flags.tails_on = false;
      if (flags.external_code == 1) sig_unpol_no_tails = external_.sigma_external_old_after_only(t_after_scaled);
      if (flags.external_code == 2) sig_unpol_no_tails = external_.sigma_external_new_after_only(t_after_scaled);
      flags.tails_on = true;
    }
    flags.do_polarized = true;
    flags.do_unpolarized = false;
    if (flags.external_code == 1) sig_pol = external_.sigma_external_old_after_only(t_after_scaled);
    if (flags.external_code == 2) sig_pol = external_.sigma_external_new_after_only(t_after_scaled);
  }
}

// ---------------------------------------------------------------------------------------
// Fixed radiators, E142, E154 (INTSIMPLE, INTE142, INTE154 of rcslacpol.f)
// ---------------------------------------------------------------------------------------

void FixedRadiators::integrate(int point_index, double& Q2_out) {
  internal_at_point(point_index, Q2_out);
  fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
  internal_.results.radiated_unpol[point_index] = sig_unpol_;
  internal_.results.radiated_unpol_no_tails[point_index] = sig_unpol_no_tails_;
  internal_.results.radiated_pol[point_index] = sig_pol_;
}

void TargetE142::integrate(int point_index, double& Q2_out) {
  // radiator segments (t_a [X0], length [cm]) for the 4.5 and 7 degree spectrometers
  static constexpr double t_after_4p5deg[4] = {0.29, 0.16, 0.085, 0.001};
  static constexpr double segment_length_4p5deg[4] = {0.645, 2.055, 16.35, 10.95};
  static constexpr double t_after_7deg[4] = {0.40, 0.27, 0.055, 0.001};
  static constexpr double segment_length_7deg[4] = {2.85, 5.61, 14.52, 7.02};
  const double t_before = 0.0;
  double total_length = 0.0, sum_unpol = 0.0, sum_unpol_no_tails = 0.0, sum_pol = 0.0;
  internal_at_point(point_index, Q2_out);
  const double theta_deg = internal_.point.theta_deg;
  for (int iz = 0; iz < 4; ++iz) {
    if (theta_deg < 5.5) {
      t_after_ = t_after_4p5deg[iz];
      segment_length_ = segment_length_4p5deg[iz];
    } else if (theta_deg > 5.5 && theta_deg < 8.5) {
      t_after_ = t_after_7deg[iz];
      segment_length_ = segment_length_7deg[iz];
    }
    total_length = total_length + segment_length_;
    fully_radiated(t_before, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
    sum_unpol = sum_unpol + sig_unpol_ * segment_length_;
    sum_unpol_no_tails = sum_unpol_no_tails + sig_unpol_no_tails_ * segment_length_;
    sum_pol = sum_pol + sig_pol_ * segment_length_;
  }
  internal_.results.radiated_unpol[point_index] = sum_unpol / total_length;
  internal_.results.radiated_unpol_no_tails[point_index] = sum_unpol_no_tails / total_length;
  internal_.results.radiated_pol[point_index] = sum_pol / total_length;
}

void TargetE154::integrate(int point_index, double& Q2_out) {
  // REAL*8 DATA initialised with REAL*4 constants (no D exponent)
  const double t_before_15deg = 0.0064, t_before_18deg = 0.0064, t_after_15deg = 0.0485, t_after_18deg = 0.0430;
  const double t_before_35deg = 0.00773, t_before_45deg = 0.00758, t_after_35deg = 0.04436, t_after_45deg = 0.03541;
  internal_at_point(point_index, Q2_out);
  const double theta_deg = internal_.point.theta_deg;
  double t_before, t_after;
  if (theta_deg > 15.0 && theta_deg < 16.0) {
    t_before = t_before_15deg;
    t_after = t_after_15deg;
  } else if (theta_deg > 18.0 && theta_deg < 19.0) {
    t_before = t_before_18deg;
    t_after = t_after_18deg;
  } else if (theta_deg > 34.5 && theta_deg < 35.5) {
    t_before = t_before_35deg;
    t_after = t_after_35deg;
  } else if (theta_deg > 44.5 && theta_deg < 45.5) {
    t_before = t_before_45deg;
    t_after = t_after_45deg;
  } else {
    t_before = 0;
    t_after = 0;
    std::printf(" rcslacpol: bad scattering angle in INTE154\n");
  }
  fully_radiated(t_before, t_after, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
  internal_.results.radiated_unpol[point_index] = sig_unpol_;
  internal_.results.radiated_unpol_no_tails[point_index] = sig_unpol_no_tails_;
  internal_.results.radiated_pol[point_index] = sig_pol_;
}

// ---------------------------------------------------------------------------------------
// Vertex-grid targets E143, E155, EG1a/b (INTE143, INTE155, INTEG1, INTEG1B)
// ---------------------------------------------------------------------------------------

void VertexGridTarget::fully_radiated_cached(int& n_cached) {
  // Re-use a previous RADCROSS result if (TB, TA) agree within 1e-5 (REAL*4 constant).
  for (int k = 1; k <= n_cached; ++k) {
    if (std::fabs(cache_t_before_[k] - t_before_) < 0.00001 && std::fabs(cache_t_after_[k] - t_after_) < 0.00001) {
      const double multiplier = radiator_multiplier();
      note_radiators(t_before_ * multiplier, t_after_ * multiplier);  // diagnostics only
      sig_unpol_ = cache_sig_unpol_[k];
      sig_unpol_no_tails_ = cache_sig_unpol_no_tails_[k];
      sig_pol_ = cache_sig_pol_[k];
      store_result_ = false;
      return;
    }
  }
  store_result_ = true;
  fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
}

void TargetE143::integrate(int point_index, double& Q2_out) {
  double sum_unpol = 0.0, sum_unpol_no_tails = 0.0, sum_pol = 0.0;
  internal_at_point(point_index, Q2_out);
  const double theta_deg = internal_.point.theta_deg, theta_rad = internal_.point.theta_rad;
  t_after_ = 0.044;
  if (theta_deg > 4.0 && theta_deg < 5.0) {
    spectrometer_ = 1;
    theta_h_ = theta_rad;
    t_after_ = 0.047;  // TA4
  } else if (theta_deg > 6.5 && theta_deg < 7.5) {
    spectrometer_ = 2;
    theta_h_ = -theta_rad;
    t_after_ = 0.040;  // TA7
  }
  int material = 2;
  if (internal_.point.target == "ND3") material = 1;

  if (vertex_mode_ == 1) {
    RadiatorE143::radiation_lengths(t_after_, t_before_, 0.0, 1.5, 0.0, theta_h_, 0.0, material, spectrometer_, 'A');
    fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
    internal_.results.radiated_unpol[point_index] = sig_unpol_;
    internal_.results.radiated_unpol_no_tails[point_index] = sig_unpol_no_tails_;
    internal_.results.radiated_pol[point_index] = sig_pol_;
  } else if (vertex_mode_ == 2) {
    const double dz = 3.0 / static_cast<double>(n_z_steps_);
    for (int iz = 1; iz <= n_z_steps_; ++iz) {
      const double z_vertex = dz / 2.0 + static_cast<double>(iz - 1) * dz;
      RadiatorE143::radiation_lengths(t_after_, t_before_, 0.0, z_vertex, 0.0, theta_h_, 0.0, material, spectrometer_, 'A');
      fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
      sum_unpol = sum_unpol + sig_unpol_;
      sum_unpol_no_tails = sum_unpol_no_tails + sig_unpol_no_tails_;
      sum_pol = sum_pol + sig_pol_;
    }
    internal_.results.radiated_unpol[point_index] = sum_unpol / static_cast<double>(n_z_steps_);
    internal_.results.radiated_unpol_no_tails[point_index] = sum_unpol_no_tails / static_cast<double>(n_z_steps_);
    internal_.results.radiated_pol[point_index] = sum_pol / static_cast<double>(n_z_steps_);
  } else if (vertex_mode_ >= 3) {
    const double r_max = 1.2;
    if (vertex_mode_ == 3) n_z_steps_ = 1;
    const double dz = 3.0 / static_cast<double>(n_z_steps_);
    int n_points_total = 0;
    for (int iz = 1; iz <= n_z_steps_; ++iz) {
      const double z_vertex = dz / 2.0 + static_cast<double>(iz - 1) * dz;
      int n_cached = 0;
      const double dr = r_max / static_cast<double>(n_r_steps - 1);
      n_points_total = 1 + points_per_ring * ((n_r_steps - 1) * n_r_steps) / 2;
      for (int ir = 1; ir <= n_r_steps; ++ir) {
        const double r_vertex = static_cast<double>(ir - 1) * dr;
        int n_points_ring = 1;
        if (ir > 1) n_points_ring = points_per_ring * (ir - 1);
        for (int ipt = 1; ipt <= n_points_ring; ++ipt) {
          const double phi_vertex = 2.0 * pi * static_cast<double>(ipt - 1) / static_cast<double>(n_points_ring);
          RadiatorE143::radiation_lengths(t_after_, t_before_, r_vertex, z_vertex, phi_vertex, theta_h_, 0.0, material, spectrometer_, 'A');
          fully_radiated_cached(n_cached);
          sum_unpol = sum_unpol + sig_unpol_;
          sum_unpol_no_tails = sum_unpol_no_tails + sig_unpol_no_tails_;
          sum_pol = sum_pol + sig_pol_;
          if (store_result_) {
            if (n_cached < 50) n_cached = n_cached + 1;
            cache_t_before_[n_cached] = t_before_;
            cache_t_after_[n_cached] = t_after_;
            cache_sig_unpol_[n_cached] = sig_unpol_;
            cache_sig_unpol_no_tails_[n_cached] = sig_unpol_no_tails_;
            cache_sig_pol_[n_cached] = sig_pol_;
          }
        }
      }
      std::printf(" KSAVE= %3d\n", n_cached);
    }
    internal_.results.radiated_unpol[point_index] = sum_unpol / static_cast<double>(n_points_total * n_z_steps_);
    internal_.results.radiated_unpol_no_tails[point_index] = sum_unpol_no_tails / static_cast<double>(n_points_total * n_z_steps_);
    internal_.results.radiated_pol[point_index] = sum_pol / static_cast<double>(n_points_total * n_z_steps_);
  }
}

void TargetE155::integrate(int point_index, double& Q2_out) {
  const double x_beam_offset = 0.0, y_beam_offset = 0.0;
  double sum_unpol = 0.0, sum_unpol_no_tails = 0.0, sum_pol = 0.0;
  internal_at_point(point_index, Q2_out);
  const double theta_deg = internal_.point.theta_deg, theta_rad = internal_.point.theta_rad;
  t_after_ = 0.044;
  if (theta_deg > 2.0 && theta_deg < 3.5) {  // 2.75 deg spectrometer
    spectrometer_ = 1;
    theta_h_ = -theta_rad;
    t_after_ = 0.047;  // TA2
  } else if (theta_deg > 4.5 && theta_deg < 6.5) {  // 5.5 deg
    spectrometer_ = 2;
    theta_h_ = theta_rad;
    t_after_ = 0.040;  // TA5
  } else if (theta_deg > 7.5 && theta_deg < 13.5) {  // 10.5 deg
    spectrometer_ = 3;
    theta_h_ = -theta_rad;
    t_after_ = 0.040;  // TA5
  }
  int material = 2;
  if (internal_.point.target == "ND3" || internal_.point.target == "LID") material = 1;
  const int tail_piece_window = 2, proton_coil_set = 2, deuteron_coil_set = 2;
  // PHIA: the Fortran passes the REAL*4 constant `0.` to a REAL*8 dummy (defect B20);
  // the 2012 build and the rebuild both read 0 there.
  const double phi_out = 0.0;

  if (vertex_mode_ == 1) {
    radiator_.radiation_lengths(t_after_, t_before_, 0.0, 1.5, 0.0, theta_h_, phi_out, x_beam_offset, y_beam_offset, material, spectrometer_, tail_piece_window, proton_coil_set, deuteron_coil_set);
    fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
    internal_.results.radiated_unpol[point_index] = sig_unpol_;
    internal_.results.radiated_unpol_no_tails[point_index] = sig_unpol_no_tails_;
    internal_.results.radiated_pol[point_index] = sig_pol_;
  } else if (vertex_mode_ == 2) {
    const double dz = 3.0 / static_cast<double>(n_z_steps_);
    for (int iz = 1; iz <= n_z_steps_; ++iz) {
      const double z_vertex = dz / 2.0 + static_cast<double>(iz - 1) * dz;
      radiator_.radiation_lengths(t_after_, t_before_, 0.0, z_vertex, 0.0, theta_h_, phi_out, x_beam_offset, y_beam_offset, material, spectrometer_, tail_piece_window, proton_coil_set, deuteron_coil_set);
      fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
      sum_unpol = sum_unpol + sig_unpol_;
      sum_unpol_no_tails = sum_unpol_no_tails + sig_unpol_no_tails_;
      sum_pol = sum_pol + sig_pol_;
    }
    internal_.results.radiated_unpol[point_index] = sum_unpol / static_cast<double>(n_z_steps_);
    internal_.results.radiated_unpol_no_tails[point_index] = sum_unpol_no_tails / static_cast<double>(n_z_steps_);
    internal_.results.radiated_pol[point_index] = sum_pol / static_cast<double>(n_z_steps_);
  } else if (vertex_mode_ >= 3) {
    const double r_max = 1.2;
    if (vertex_mode_ == 3) n_z_steps_ = 1;
    const double dz = 3.0 / static_cast<double>(n_z_steps_);
    int n_points_total = 0;
    for (int iz = 1; iz <= n_z_steps_; ++iz) {
      const double z_vertex = dz / 2.0 + static_cast<double>(iz - 1) * dz;
      int n_cached = 0;
      const double dr = r_max / static_cast<double>(n_r_steps - 1);
      for (int ir = 1; ir <= n_r_steps; ++ir) {
        const double r_vertex = static_cast<double>(ir - 1) * dr;
        int n_points_ring = 1;
        if (ir > 1) n_points_ring = points_per_ring * (ir - 1);
        for (int ipt = 1; ipt <= n_points_ring; ++ipt) {
          const double phi_vertex = 2.0 * pi * static_cast<double>(ipt - 1) / static_cast<double>(n_points_ring);
          const double x_vertex = r_vertex * std::cos(phi_vertex);
          const double y_vertex = r_vertex * std::sin(phi_vertex);
          if (spectrometer_ == 3) {  // 10.5 deg: elliptical cut on the beam raster
            const double raster_ellipse = (x_vertex / 0.8) * (x_vertex / 0.8) + (y_vertex / 1.2) * (y_vertex / 1.2);
            if (x_vertex < 0.0 && raster_ellipse >= 1.0) continue;  // GO TO 55
          }
          radiator_.radiation_lengths(t_after_, t_before_, r_vertex, z_vertex, phi_vertex, theta_h_, phi_out, x_beam_offset, y_beam_offset, material, spectrometer_, tail_piece_window, proton_coil_set, deuteron_coil_set);
          n_points_total = n_points_total + 1;
          fully_radiated_cached(n_cached);
          sum_unpol = sum_unpol + sig_unpol_;
          sum_unpol_no_tails = sum_unpol_no_tails + sig_unpol_no_tails_;
          sum_pol = sum_pol + sig_pol_;
          if (store_result_) {
            if (n_cached < 50) n_cached = n_cached + 1;
            cache_t_before_[n_cached] = t_before_;
            cache_t_after_[n_cached] = t_after_;
            cache_sig_unpol_[n_cached] = sig_unpol_;
            cache_sig_unpol_no_tails_[n_cached] = sig_unpol_no_tails_;
            cache_sig_pol_[n_cached] = sig_pol_;
          }
        }
      }
      std::printf(" LSAVE= %3d\n", n_cached);
    }
    internal_.results.radiated_unpol[point_index] = sum_unpol / static_cast<double>(n_points_total);
    internal_.results.radiated_unpol_no_tails[point_index] = sum_unpol_no_tails / static_cast<double>(n_points_total);
    internal_.results.radiated_pol[point_index] = sum_pol / static_cast<double>(n_points_total);
  }
}

void TargetEG1::integrate(int point_index, double& Q2_out) {
  double sum_unpol = 0.0, sum_unpol_no_tails = 0.0, sum_pol = 0.0;
  internal_at_point(point_index, Q2_out);
  const double cell_length = 1.0, z_cell_center = -55.0;
  // NOTE (defect B38): THET is never assigned in INTEG1/INTEG1B: the radiator model is
  // always evaluated for a track along the beam axis (THA = 0).  Reproduced (thet_ = 0).
  if (ctx_.fixes.b38_eg1_exit_angle) theta_h_ = internal_.point.theta_rad;  // fix: real exit angle
  int material = 2;
  if (internal_.point.target == "ND3") material = 1;

  if (vertex_mode_ == 1) {
    radiator_.radiation_lengths(t_after_, t_before_, 0.0, 0.0, z_cell_center, theta_h_, 0.0, material);
    fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
    internal_.results.radiated_unpol[point_index] = sig_unpol_;
    internal_.results.radiated_unpol_no_tails[point_index] = sig_unpol_no_tails_;
    internal_.results.radiated_pol[point_index] = sig_pol_;
  } else if (vertex_mode_ == 2) {
    const double dz = cell_length / static_cast<double>(n_z_steps_);
    for (int iz = 1; iz <= n_z_steps_; ++iz) {
      const double z_vertex = z_cell_center - cell_length / 2.0 + dz / 2.0 + static_cast<double>(iz - 1) * dz;
      radiator_.radiation_lengths(t_after_, t_before_, 0.0, 0.0, z_vertex, theta_h_, 0.0, material);
      fully_radiated(t_before_, t_after_, sig_unpol_, sig_unpol_no_tails_, sig_pol_);
      sum_unpol = sum_unpol + sig_unpol_;
      sum_unpol_no_tails = sum_unpol_no_tails + sig_unpol_no_tails_;
      sum_pol = sum_pol + sig_pol_;
    }
    internal_.results.radiated_unpol[point_index] = sum_unpol / static_cast<double>(n_z_steps_);
    internal_.results.radiated_unpol_no_tails[point_index] = sum_unpol_no_tails / static_cast<double>(n_z_steps_);
    internal_.results.radiated_pol[point_index] = sum_pol / static_cast<double>(n_z_steps_);
  } else if (vertex_mode_ >= 3) {
    const double r_max = 0.7;
    if (vertex_mode_ == 3) n_z_steps_ = 1;
    const double dz = cell_length / static_cast<double>(n_z_steps_);
    int n_points_total = 0;
    for (int iz = 1; iz <= n_z_steps_; ++iz) {
      const double z_vertex = z_cell_center - cell_length / 2.0 + dz / 2.0 + static_cast<double>(iz - 1) * dz;
      int n_cached = 0;
      const double dr = r_max / static_cast<double>(n_r_steps - 1);
      for (int ir = 1; ir <= n_r_steps; ++ir) {
        const double r_vertex = static_cast<double>(ir - 1) * dr;
        int n_points_ring = 1;
        if (ir > 1) n_points_ring = points_per_ring * (ir - 1);
        for (int ipt = 1; ipt <= n_points_ring; ++ipt) {
          const double phi_vertex = 2.0 * pi * static_cast<double>(ipt - 1) / static_cast<double>(n_points_ring);
          const double x_vertex = r_vertex * std::cos(phi_vertex);
          const double y_vertex = r_vertex * std::sin(phi_vertex);
          radiator_.radiation_lengths(t_after_, t_before_, x_vertex, y_vertex, z_vertex, theta_h_, 0.0, material);
          n_points_total = n_points_total + 1;
          fully_radiated_cached(n_cached);
          sum_unpol = sum_unpol + sig_unpol_;
          sum_unpol_no_tails = sum_unpol_no_tails + sig_unpol_no_tails_;
          sum_pol = sum_pol + sig_pol_;
          if (store_result_) {
            if (n_cached < 50) n_cached = n_cached + 1;
            cache_t_before_[n_cached] = t_before_;
            cache_t_after_[n_cached] = t_after_;
            cache_sig_unpol_[n_cached] = sig_unpol_;
            cache_sig_unpol_no_tails_[n_cached] = sig_unpol_no_tails_;
            cache_sig_pol_[n_cached] = sig_pol_;
          }
        }
      }
      std::printf(" LSAVE= %3d\n", n_cached);
    }
    internal_.results.radiated_unpol[point_index] = sum_unpol / static_cast<double>(n_points_total);
    internal_.results.radiated_unpol_no_tails[point_index] = sum_unpol_no_tails / static_cast<double>(n_points_total);
    internal_.results.radiated_pol[point_index] = sum_pol / static_cast<double>(n_points_total);
  }
}

// ---------------------------------------------------------------------------------------

std::unique_ptr<TargetIntegration> make_target_integration(Context& ctx, rc::InternalRC& internal,
                                                           rc::ExternalRC& external,
                                                           const std::string& experiment, int vertex_mode,
                                                           bool Z_test, double& Z_eff) {
  if (Z_test) Z_eff = 1.0;
  if (experiment == "E80 " || experiment == "E130") {
    if (!Z_test) Z_eff = 7.0;
    return std::make_unique<FixedRadiators>(ctx, internal, external, 0.04294, 0.04414);
  } else if (experiment == "E142") {
    if (!Z_test) Z_eff = 14.0;
    return std::make_unique<TargetE142>(ctx, internal, external);
  } else if (experiment == "E143" || experiment == "E155") {
    if (!Z_test) Z_eff = 7.0;
    if (experiment == "E143") return std::make_unique<TargetE143>(ctx, internal, external, vertex_mode);
    return std::make_unique<TargetE155>(ctx, internal, external, vertex_mode);
  } else if (experiment == "E154") {
    if (!Z_test) Z_eff = 14.0;
    return std::make_unique<TargetE154>(ctx, internal, external);
  } else if (experiment == "EG1A") {
    if (!Z_test) Z_eff = 7.0;
    return std::make_unique<TargetEG1>(ctx, internal, external, vertex_mode, false);
  } else if (experiment == "EG1B") {
    if (!Z_test) Z_eff = 7.0;
    return std::make_unique<TargetEG1>(ctx, internal, external, vertex_mode, true);
  }
  return nullptr;
}

}  // namespace rcslacpol::target
