/*
 * target_integration.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f, inte143.f, inte155.f, integ1.f, integ1b.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file target_integration.hpp
 * @brief Fully radiated cross section of one kinematic point, averaged over the target:
 *        the INTxxx routines and RADCROSS of the Fortran.
 *
 * For one kinematic point, integrate()
 *   1. computes the Born and internally radiated cross sections at the point
 *      (InternalRC::sigma_radiated() with in_external_rc = false; results in row
 *      point_index of the results table), then
 *   2. obtains the radiation lengths before/after the vertex (t_before, t_after) from the
 *      target model, for one vertex or for a grid of vertices in the cell, and calls
 *      fully_radiated() for each,
 *   3. stores the (averaged) fully radiated cross sections in radiated_unpol,
 *      radiated_unpol_no_tails and radiated_pol of row point_index.
 * fully_radiated() (Fortran RADCROSS) chooses the external convolution: with material
 * before the vertex the double convolution, otherwise the "after only" one; the old
 * (external_code = 1) or new (2) external code.
 *
 * Vertex sampling (vertex_mode, Fortran IMODE; E143, E155, EG1 only):
 *   1  one vertex at the cell centre;
 *   2  n_z_steps (10) vertices along the axis;
 *   3  one z, rings of radius 0..r_max with 8 (ring index) points each (n_r_steps = 7);
 *   4  the rings at each of the n_z_steps z positions.
 * The fully radiated cross sections are averaged with equal weights.
 *
 * Fortran correspondence: INTSIMPLE = FixedRadiators, INTE142 = TargetE142, INTE154 =
 * TargetE154, INTE143 = TargetE143, INTE155 = TargetE155, INTEG1/INTEG1B = TargetEG1.
 * Each class keeps the SAVEd locals of its Fortran routine: notably the cross section
 * without tails, which RADCROSS does not set when x_cut >= 1 (defect B15), the
 * spectrometer selection (kept from the previous point outside the angle windows,
 * B38) and n_z_steps (set to 1 for good by vertex_mode 3).
 */
#pragma once
#include <memory>
#include <string>

#include "rcslacpol/core/context.hpp"
#include "rcslacpol/rc/external_rc.hpp"
#include "rcslacpol/rc/internal_rc.hpp"
#include "rcslacpol/target/radiator_models.hpp"

namespace rcslacpol::target {

/// Base class: one target configuration (see the file header).
class TargetIntegration {
 public:
  TargetIntegration(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external)
      : ctx_(ctx), internal_(internal), external_(external) {}
  virtual ~TargetIntegration() = default;

  /// Radiates point `point_index` (row of the results table, 1..499) for the current
  /// kinematics in internal_.point and returns its Q^2 (Fortran INTxxx(..., NPTS, Q2OUT)).
  virtual void integrate(int point_index, double& Q2_out) = 0;

  /// [RADCROSS] internally + externally radiated cross sections [nb/(sr GeV)] for the
  /// radiators t_before, t_after (scaled by radiator_multiplier()): unpolarized with tails,
  /// unpolarized without tails (only if x_cut < 1) and polarized.
  void fully_radiated(double t_before, double t_after, double& sig_unpol, double& sig_unpol_no_tails,
                      double& sig_pol);

  /// Per-point diagnostics collected for the output record (not in the Fortran; they do
  /// not influence any computed number).
  struct PointDiagnostics {
    double sigma_int_unpol = 0.0;  ///< internally radiated unpolarized cross section [nb/sr/GeV]
    double sigma_int_pol = 0.0;    ///< internally radiated polarized cross section [nb/sr/GeV]
    double t_before_sum = 0.0;     ///< sum of the (scaled) t_b of all vertex evaluations [X0]
    double t_after_sum = 0.0;      ///< sum of the (scaled) t_a of all vertex evaluations [X0]
    int n_vertices = 0;            ///< number of vertex evaluations (cached ones included)
  };
  const PointDiagnostics& diagnostics() const { return diag_; }

 protected:
  /// Common first step: internal RC at the point (row point_index); afterwards the
  /// external-RC calls write to the scratch row 500.
  void internal_at_point(int point_index, double& Q2_out);
  /// Factor applied to t_before, t_after: 0.95 / 1.05 with radiators_minus/plus_5pct,
  /// otherwise flags.radiator_scale (1 = nominal).
  double radiator_multiplier() const;
  void note_radiators(double t_before, double t_after) {
    diag_.t_before_sum += t_before;
    diag_.t_after_sum += t_after;
    ++diag_.n_vertices;
  }
  PointDiagnostics diag_;

  Context& ctx_;
  rc::InternalRC& internal_;
  rc::ExternalRC& external_;
};

/// [INTSIMPLE] fixed radiators for every point (E80/E130: t_before = 0.04294, t_after = 0.04414;
/// or the user's geometry.t_before_X0/t_after_X0 with radiator model "fixed").
class FixedRadiators : public TargetIntegration {
 public:
  FixedRadiators(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external, double t_before, double t_after)
      : TargetIntegration(ctx, internal, external), t_before_(t_before), t_after_(t_after) {}
  void integrate(int point_index, double& Q2_out) override;

 private:
  double t_before_, t_after_;
  double sig_unpol_ = 0, sig_unpol_no_tails_ = 0, sig_pol_ = 0;  // SAVEd
};

/// [INTE142] E142 3He glass cell: t_before = 0; four segments of the target length with
/// their own t_after, averaged with the segment length as weight (4.5 and 7 deg arms).
class TargetE142 : public TargetIntegration {
 public:
  using TargetIntegration::TargetIntegration;
  void integrate(int point_index, double& Q2_out) override;

 private:
  double t_after_ = 0, segment_length_ = 0;  // SAVEd: kept from the previous point outside the angle windows
  double sig_unpol_ = 0, sig_unpol_no_tails_ = 0, sig_pol_ = 0;
};

/// [INTE154] E154 3He target: fixed (t_before, t_after) per spectrometer angle.  The angle
/// windows (15-16, 18-19, 34.5-35.5, 44.5-45.5 deg) are not the E154 angles (defect B44).
class TargetE154 : public TargetIntegration {
 public:
  using TargetIntegration::TargetIntegration;
  void integrate(int point_index, double& Q2_out) override;

 private:
  double sig_unpol_ = 0, sig_unpol_no_tails_ = 0, sig_pol_ = 0;
};

/// Common state of the targets averaged over a vertex grid (INTE143, INTE155, INTEG1/1B).
class VertexGridTarget : public TargetIntegration {
 public:
  VertexGridTarget(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external, int vertex_mode)
      : TargetIntegration(ctx, internal, external), vertex_mode_(vertex_mode) {}

 protected:
  int vertex_mode_;      ///< [IMODE] vertex sampling, see the file header
  int n_z_steps_ = 10;   ///< [NZSTEP] DATA 10; set to 1 for good by vertex_mode 3
  static constexpr int n_r_steps = 7, points_per_ring = 8;  ///< [NRSTEP, IDEN] ring grid
  int spectrometer_ = 0;   ///< [J] spectrometer chosen from the angle (SAVEd)
  double theta_h_ = 0.0;   ///< [THET] horizontal exit angle passed to the radiator model (SAVEd)
  double t_after_ = 0.0, t_before_ = 0.026;  ///< [TA, TB] last radiator values (DATA TB = 0.026)
  double sig_unpol_ = 0, sig_unpol_no_tails_ = 0, sig_pol_ = 0;  ///< last fully_radiated() results
  bool store_result_ = false;  ///< [SAVE] the last result was computed, not taken from the cache
  // cache of fully_radiated() over (t_before, t_after) used by the ring grids (up to 50)
  double cache_sig_unpol_[51] = {}, cache_sig_pol_[51] = {}, cache_sig_unpol_no_tails_[51] = {};
  double cache_t_before_[51] = {}, cache_t_after_[51] = {};
  /// fully_radiated() or a cached result if (t_before, t_after) agree within 1e-5
  /// with one of the first n_cached entries.
  void fully_radiated_cached(int& n_cached);
};

/// [INTE143] E143 target with RadiatorE143 (aluminium holder); r_max = 1.2 cm.
class TargetE143 : public VertexGridTarget {
 public:
  TargetE143(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external, int vertex_mode)
      : VertexGridTarget(ctx, internal, external, vertex_mode) {}
  void integrate(int point_index, double& Q2_out) override;
};

/// [INTE155] E155/E155x target with RadiatorE155; r_max = 1.2 cm, elliptical raster cut
/// for the 10.5 deg spectrometer.
class TargetE155 : public VertexGridTarget {
 public:
  TargetE155(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external, int vertex_mode)
      : VertexGridTarget(ctx, internal, external, vertex_mode) {}
  void integrate(int point_index, double& Q2_out) override;

 private:
  RadiatorE155 radiator_;
};

/// [INTEG1 / INTEG1B] CLAS EG1a/EG1b target with RadiatorEG1; r_max = 0.7 cm.  The exit
/// angle passed to the radiator model is never set in the Fortran (0, defect B38).
class TargetEG1 : public VertexGridTarget {
 public:
  TargetEG1(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external, int vertex_mode, bool eg1b)
      : VertexGridTarget(ctx, internal, external, vertex_mode), radiator_(eg1b) {}
  void integrate(int point_index, double& Q2_out) override;

 private:
  RadiatorEG1 radiator_;
};

/// Builds the target selected by the 4-letter experiment name (rcslacpol.f main program)
/// and returns the effective Z of the radiators for the external RC: 7 (nitrogen-like
/// ammonia targets), 14 (glass of the 3He cells, E142/E154), 1 with Z_test.  Returns
/// nullptr for an unknown experiment (the Fortran then computes nothing for the point,
/// defect B43).
std::unique_ptr<TargetIntegration> make_target_integration(Context& ctx, rc::InternalRC& internal,
                                                           rc::ExternalRC& external,
                                                           const std::string& experiment, int vertex_mode,
                                                           bool Z_test, double& Z_eff);

}  // namespace rcslacpol::target
