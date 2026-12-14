/*
 * point_result.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file point_result.hpp
 * @brief The result of the radiative-correction calculation for one kinematic point,
 *        and the column schema shared by all output writers.
 *
 * Cross sections are d^2 sigma / (dOmega dE') in nb/(sr GeV) as computed by the code;
 * "unpol" is the spin-averaged cross section sigma_u, "pol" the polarized component
 * sigma_p (sigma = sigma_u -/+ sigma_p for the two helicity states), so A = sigma_p/sigma_u.
 * Born = one-photon exchange; int = internally radiated (vertex, vacuum polarization,
 * bremsstrahlung in the scattering, tails); rad = fully radiated (internal + external
 * straggling/bremsstrahlung in the target materials).  Corrections are fractions.
 *
 * Asymmetry corrections (E143, Phys. Rev. D 58, 112003 (1998), Eq. 54 and text):
 *   A_rc_additive = A_born - A_rad              (add to the measured asymmetry)
 *   f_rc          = sigma_rad_unpol(no tails) / sigma_rad_unpol   (radiative dilution)
 *   A_rc_with_frc = A_born - A_rad / f_rc        (when the data are divided by f_rc)
 */
#pragma once
#include <string>
#include <vector>

namespace rcslacpol::output {

/// Bits of PointResult::status.
enum StatusBit : unsigned {
  kNoTargetIntegration = 1u,  ///< geometry none: nothing computed (defect B43)
  kFrcNotComputed = 2u,       ///< x_cut >= 1: f_rc and A_rc_with_frc not computed
  kNonFinite = 4u,            ///< a main result is NaN or infinite
  kPolarizedBornZero = 8u     ///< sigma_born_pol = 0: delta_pol undefined
};

/// One row of the legacy outputs (test.out FORMAT 11, test.top FORMAT 12), with the
/// values exactly as the Fortran computes them (percentages, stale values included).
struct LegacyRow {
  double x = 0, Q2 = 0, theta_deg = 0, E = 0;
  double A0 = 0, ARAD_I = 0, RAT1_I = 0, ADIFF_I = 0, DELTA_I = 0, DELTP_I = 0;
  double ARAD_E = 0, RAT1_E = 0, ADIFF_E = 0, FRC_E = 0, ARC_E = 0, DELTA_E = 0, DELTP_E = 0;
  double SIGA = 0, SIGELTAILA = 0, SIGQTAILA = 0, SIGINTAILA = 0, SIGRADA = 0, SIGRADANOTAIL = 0;
  double SIGP = 0, SIGELTAILP = 0, SIGQTAILP = 0, SIGINTAILP = 0, SIGRADP = 0;
};

struct PointResult {
  int point = 0;        ///< 1-based index in input order
  unsigned status = 0;  ///< StatusBit flags
  // kinematics
  double E_GeV = 0, Eprime_GeV = 0, theta_deg = 0, phi_deg = 0;
  double x = 0, Q2_GeV2 = 0, W_GeV = 0, nu_GeV = 0, y = 0, epsilon = 0, x_cut = 0;
  // radiators (mean over the vertex sampling, radiator_scale included)
  double t_before_X0 = 0, t_after_X0 = 0;
  // Born
  double sigma_born_unpol = 0, sigma_born_pol = 0, A_born = 0;
  // internal RC
  double delta_vertex_vacuum = 0;
  double tail_elastic_unpol = 0, tail_elastic_pol = 0;
  double tail_quasielastic_unpol = 0, tail_quasielastic_pol = 0;
  double tail_inelastic_unpol = 0, tail_inelastic_pol = 0;
  double sigma_int_unpol = 0, sigma_int_pol = 0, A_int = 0;
  // internal + external
  double sigma_rad_unpol = 0, sigma_rad_unpol_no_tails = 0, sigma_rad_pol = 0, A_rad = 0;
  // corrections
  double delta_unpol_int = 0, delta_pol_int = 0, delta_unpol = 0, delta_pol = 0;
  double f_rc = 0, A_rc_additive = 0, A_rc_with_frc = 0;

  LegacyRow legacy;  ///< for the byte-compatible legacy writer
};

/// One output column (all double-valued except point/status, which writers add first).
struct Column {
  const char* name;
  const char* unit;
  const char* description;
  double PointResult::*member;
};
const std::vector<Column>& result_columns();

/// Human-readable meaning of the status bits (for file headers).
const char* status_legend();

}  // namespace rcslacpol::output
