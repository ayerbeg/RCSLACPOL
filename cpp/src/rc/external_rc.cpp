/*
 * external_rc.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: externnew.f, extern.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file external_rc.cpp
 * @brief External radiative correction: port of externnew.f (external_code = 2, nominal)
 *        and extern.f (external_code = 1).  See external_rc.hpp for the formula.
 *
 * Structure of both versions.  With E_s the beam energy, E_p the detected energy, Delta
 * the soft cut (0.01 GeV) and P(Delta) the probability to lose less than Delta, the double
 * convolution is split into four regions:
 *   I1  E and E' both within Delta of E_s, E_p:  sigma_int(E_s, E_p) P_before P_after
 *   I2  E within Delta, E' integrated:           P_before  int dE' sigma_int(E_s, E') I(E', E_p, t_a)
 *   I3  E integrated, E' within Delta:           P_after   int dE  I(E_s, E, t_b) sigma_int(E, E_p)
 *   I4  both integrated (expensive) or, with external_peaking, an estimate from I2 and I3.
 * The integration ranges end at the elastic kinematics (E' = E'_el(E), slightly inside by
 * elastic_margin = 1e-5 GeV), so that the elastic and quasi-elastic tails of sigma_int are
 * included.  With tails_on = false they end where the vertex x reaches x_cut.
 *
 * The new version substitutes u = y^(bt) (y = fraction of energy lost) for E and E', which
 * removes the integrable y^(bt-1) singularity at the soft end; the old version integrates
 * directly in E, E' (I2, I3) and in (W^2, Q^2) (I4), with the Runge-Kutta integrator.
 *
 * Behaviour of the original kept on purpose (all documented in the defect list of the Translation guide):
 *  - the new version computes I2 with the old integrand integrand_Ep() (direct E'), not
 *    with new_integrand_Ep() (L. Stuart's 3/97 comment in EXTERN2NEW);
 *  - in extern.f, GAMMA(1+bt) is the Fortran 2008 intrinsic (std::tgamma), not the GAMMA
 *    function of eloss_prob.f: the name is not declared EXTERNAL;
 *  - in EXTERNI5NEW the E'-side weight uses YEP, a variable that is never assigned (B32);
 *  - the elastic kinematics use the proton mass for every target.
 */
#include "rcslacpol/rc/external_rc.hpp"

#include <cmath>

#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/numerics/adaptive_simpson.hpp"

namespace rcslacpol::rc {

namespace {
constexpr double pi_local = 3.141592654;  // local DATA PI of extern*.f
constexpr double proton_mass = 0.938272;  // local DATA MP of extern*.f [GeV]
inline double square(double x) { return x * x; }

/// Analytic integral over 0 < y < 1 of the normalised energy-loss density without the
/// 1/Gamma factor (Fortran NORMCOR of EXTERNI*NEW): divides the integrands so that the
/// probability density integrates to 1.
inline double spectrum_norm(double bt, double F_Z) {
  return (1.0 - bt / (1.0 + bt) + 3.0 * bt / (4.0 * (2.0 + bt)) + F_Z * (1.0 - bt / (1.0 + bt)));
}

/// Integral of the energy-loss density from y = 0 to y = y_limit (unnormalised; divide by
/// soft_integral(1, ...)): probability to lose a fraction less than y_limit.
/// (Statement function INTP(YLIM, FZ, BT) of EXTERN2NEW.)
inline double soft_integral(double y_limit, double F_Z, double bt) {
  return (std::pow(y_limit, bt)) *
         ((1.0 - y_limit * bt / (1.0 + bt)) * (1.0 + F_Z) + 3.0 * y_limit * y_limit * bt / (4.0 * (2.0 + bt)));
}
}  // namespace

// =======================================================================================
// externnew.f (external_code = 2, the nominal version)
// =======================================================================================

// Radiator only after the scattering (t_before = 0):
//   sigma = sigma_int(E_s, E_p) P_after + int dE' sigma_int(E_s, E') I(E', E_p, t_a)
double ExternalRC::sigma_external_new_after_only(double t_after) {
  const auto& flags = ctx_.flags;
  const double E_beam = kin.E_beam, E_prime = kin.E_prime, theta_deg = kin.theta_deg, Z_eff = kin.Z_eff,
               x_cut = kin.x_cut;
  state.t_before = 0.0;
  state.t_after = t_after;
  state.soft_cut = flags.external_soft_cut;  // nominal 0.01 GeV
  if (flags.external_cut_test) state.soft_cut = 0.05;
  const double soft_cut = state.soft_cut;

  const double sin2_half_theta = square(std::sin(theta_deg * pi_local / 360.0));

  // called once only to set the Z-dependent constants F(Z), b
  (void)energy_loss_probability(E_beam, E_prime, t_after, Z_eff, false, brems_constants);

  // P_after: probability that E' loses less than Delta, E' in [E_p, E_p + Delta]
  const double bt = brems_constants.b * t_after;
  double y_limit = soft_cut / E_prime;
  double prob_soft_after = (std::pow(y_limit, bt)) * ((1.0 - bt * y_limit / (1.0 + bt)) * (1.0 + brems_constants.F_Z) +
                                                      3.0 * bt * y_limit * y_limit / (4.0 * (2.0 + bt)));
  const double norm = ((1.0 - bt / (1.0 + bt)) * (1.0 + brems_constants.F_Z) + 3.0 * bt / (4.0 * (2.0 + bt)));
  prob_soft_after = prob_soft_after / norm;
  // (the Fortran also computes PROBTOT_EP, never used)

  const double sigma_internal = internal_.sigma_radiated(E_beam, E_prime, theta_deg);
  const double I1 = sigma_internal * prob_soft_after;

  // I2: E' from E_p + Delta up to the elastic peak E'_el(E_s)
  double Ep_max = E_beam / (1.0 + (2.0 * E_beam / proton_mass) * sin2_half_theta);
  const double W2_cut = proton_mass * proton_mass +
                        (1.0 / x_cut - 1.0) * (4.0 * E_beam * E_beam * sin2_half_theta /
                                               (1.0 + 2.0 * E_beam * sin2_half_theta / (proton_mass * x_cut)));
  if (!flags.tails_on)
    Ep_max = (proton_mass * proton_mass + 2.0 * proton_mass * E_beam - W2_cut) /
             (2.0 * proton_mass + 4.0 * E_beam * sin2_half_theta);
  const double Ep_min = E_prime + soft_cut;
  double I2 = 0.0;
  int n_max_level = 0;
  // integrated downwards (Ep_max -> Ep_min), hence the sign change
  if (Ep_max > Ep_min)
    I2 = numerics::adaptive_simpson([this](double x) { return integrand_Ep(x); }, Ep_max, Ep_min, 1.0e-3,
                                    n_max_level);
  I2 = -I2;
  return I1 + I2;
}

// Radiators before and after the scattering: sum of the four regions I1..I4 (file header).
double ExternalRC::sigma_external_new(double t_before, double t_after) {
  const auto& flags = ctx_.flags;
  const double E_beam = kin.E_beam, E_prime = kin.E_prime, theta_deg = kin.theta_deg, Z_eff = kin.Z_eff,
               x_cut = kin.x_cut;
  constexpr double tolerance = 1.0e-3;  // relative accuracy of the I3 and I4 integrals
  state.t_before = t_before;
  state.t_after = t_after;
  state.soft_cut = flags.external_soft_cut;  // nominal 0.01 GeV
  if (flags.external_cut_test) state.soft_cut = 0.05;
  const double soft_cut = state.soft_cut;
  const double elastic_margin = 1.0e-5;  // stay this far [GeV] from the elastic peak

  const double sin2_half_theta = square(std::sin(theta_deg * pi_local / 360.0));

  // called once only to set the Z-dependent constants F(Z), b
  (void)energy_loss_probability(E_beam, E_beam / 2.0, t_before, Z_eff, false, brems_constants);

  // P_before: probability that the beam loses less than Delta before the scattering
  double bt = brems_constants.b * t_before;
  double y_limit = soft_cut / E_beam;
  double norm = soft_integral(1.0, brems_constants.F_Z, bt);
  const double prob_soft_before = soft_integral(y_limit, brems_constants.F_Z, bt) / norm;

  // probability of any loss that still allows the scattering (E down to the elastic E_min)
  double E_max = E_beam;
  double E_min = E_prime / (1.0 - (2.0 * E_prime / proton_mass) * sin2_half_theta);
  y_limit = (E_max - E_min) / E_beam;
  const double prob_total_before = soft_integral(y_limit, brems_constants.F_Z, bt) / norm;

  // P_after: probability that the scattered electron loses less than Delta
  bt = brems_constants.b * t_after;
  y_limit = soft_cut / E_prime;
  norm = soft_integral(1.0, brems_constants.F_Z, bt);
  const double prob_soft_after = soft_integral(y_limit, brems_constants.F_Z, bt) / norm;

  double Ep_max = E_beam / (1.0 + (2.0 * E_beam / proton_mass) * sin2_half_theta);
  double Ep_min = E_prime;
  y_limit = (Ep_max - Ep_min) / E_prime;
  const double prob_total_after = soft_integral(y_limit, brems_constants.F_Z, bt) / norm;

  // I1: both energies inside their soft bins: sigma_int at the nominal kinematics
  const double sigma_internal = internal_.sigma_radiated(E_beam, E_prime, theta_deg);
  const double I1 = sigma_internal * prob_soft_before * prob_soft_after;

  // I2: E in the soft bin, E' integrated (old integrand, direct variable E')
  Ep_max = E_beam / (1.0 + (2.0 * E_beam / proton_mass) * sin2_half_theta) - elastic_margin;
  double W2_cut = proton_mass * proton_mass +
                  (1.0 / x_cut - 1.0) * (4.0 * E_beam * E_beam * sin2_half_theta /
                                         (1.0 + 2.0 * E_beam * sin2_half_theta / (proton_mass * x_cut)));
  if (!flags.tails_on)
    Ep_max = (proton_mass * proton_mass + 2.0 * proton_mass * E_beam - W2_cut) /
             (2.0 * proton_mass + 4.0 * E_beam * sin2_half_theta);
  Ep_min = E_prime + soft_cut;
  double I2 = 0.0;
  bt = brems_constants.b * t_after;
  // round trip through u = y^(bt) (left over from the new-variable version; changes the
  // limits only by rounding)
  double u_min = std::pow((Ep_min - E_prime) / Ep_min, bt);
  double u_max = std::pow((Ep_max - E_prime) / Ep_max, bt);
  Ep_min = E_prime / (1.0 - std::pow(u_min, 1.0 / bt));
  Ep_max = E_prime / (1.0 - std::pow(u_max, 1.0 / bt));
  int n_max_level = 0;
  if (Ep_max > Ep_min)
    I2 = numerics::adaptive_simpson([this](double x) { return integrand_Ep(x); }, Ep_max, Ep_min, 1.0e-3,
                                    n_max_level);
  I2 = -(I2 * prob_soft_before);  // integrated downwards, hence the sign

  // I3: E integrated (variable u = y^(bt)), E' in the soft bin.  Skipped if P_after < 0.001.
  E_max = E_beam - soft_cut;
  E_min = E_prime / (1.0 - (2.0 * E_prime / proton_mass) * sin2_half_theta) + elastic_margin;
  W2_cut = proton_mass * proton_mass + (1.0 / x_cut - 1.0) * (4.0 * E_prime * E_prime * sin2_half_theta) /
                                           (1.0 - 2.0 * E_prime * sin2_half_theta / (proton_mass * x_cut));
  if (!flags.tails_on)
    E_min = (W2_cut - proton_mass * proton_mass + 2.0 * proton_mass * E_prime) /
            (2.0 * proton_mass - 4.0 * E_prime * sin2_half_theta);
  double I3 = 0.0;
  if (E_max > E_min && prob_soft_after > 0.001) {
    bt = brems_constants.b * t_before;
    u_min = std::pow((E_beam - E_max) / E_beam, bt);
    u_max = std::pow((E_beam - E_min) / E_beam, bt);
    I3 = numerics::adaptive_simpson([this](double x) { return new_integrand_E(x); }, u_min, u_max, tolerance,
                                    n_max_level);
  }
  I3 = I3 * prob_soft_after;

  // I4: both energies integrated (the CPU-expensive part), or in the external peaking
  // approximation the average of the I2- and I3-based estimates.
  double I4 = 0.0;
  if (flags.external_peaking) {
    I4 = ((prob_total_before - prob_soft_before) * I2 / prob_soft_before +
          (prob_total_after - prob_soft_after) * I3 / prob_soft_after) /
         2.0;
  } else {
    Ep_max = E_beam / (1.0 + (2.0 * E_beam / proton_mass) * sin2_half_theta) - elastic_margin;
    W2_cut = proton_mass * proton_mass +
             (1.0 / x_cut - 1.0) * (4.0 * E_beam * E_beam * sin2_half_theta /
                                    (1.0 + 2.0 * E_beam * sin2_half_theta / (proton_mass * x_cut)));
    if (!flags.tails_on)
      Ep_max = (proton_mass * proton_mass + 2.0 * proton_mass * E_beam - W2_cut) /
               (2.0 * proton_mass + 4.0 * E_beam * sin2_half_theta);
    Ep_min = E_prime + soft_cut;
    bt = brems_constants.b * t_after;
    u_min = std::pow((Ep_min - E_prime) / Ep_min, bt);
    u_max = std::pow((Ep_max - E_prime) / Ep_max, bt);
    if (Ep_max > Ep_min)
      I4 = numerics::adaptive_simpson([this](double x) { return new_integrand_Ep_outer(x); }, u_min, u_max,
                                      tolerance, n_max_level);
  }
  return I1 + I2 + I3 + I4;
}

// Integrand over u = y^(bt) of the E' convolution: phi(y) sigma_int(E_s, E') / norm,
// E' = E_p/(1-y).  (EXTERNI2NEW: not called by the 2012 code, kept for the unit test.)
double ExternalRC::new_integrand_Ep(double u) {
  const double bt = brems_constants.b * state.t_after;
  const double inv_bt = 1.0 / bt;
  const double y = std::pow(u, inv_bt);
  const double Ep_vertex = kin.E_prime / (1.0 - y);
  const double sigma_internal = internal_.sigma_radiated(kin.E_beam, Ep_vertex, kin.theta_deg);
  const double brems = bremsstrahlung_spectrum(y, kin.Z_eff, brems_constants.F_Z, brems_constants.b);
  const double norm = spectrum_norm(bt, brems_constants.F_Z);
  return brems * sigma_internal / norm;
}

// Integrand of I3 over u = y^(bt): phi(y) sigma_int(E, E_p) / norm with E = E_s (1-y);
// multiplied by the beam polarization left after radiating if beam_depolarization is on.
double ExternalRC::new_integrand_E(double u) {
  const auto& flags = ctx_.flags;
  const double bt = brems_constants.b * state.t_before;
  const double inv_bt = 1.0 / bt;
  const double y = std::pow(u, inv_bt);
  kin.E_vertex = kin.E_beam * (1.0 - y);
  const double sigma_internal = internal_.sigma_radiated(kin.E_vertex, kin.E_prime, kin.theta_deg);
  double b_discarded = 0.0;  // BREMS writes b into a local here, not into /B_ELOSS/
  const double brems = bremsstrahlung_spectrum(y, kin.Z_eff, brems_constants.F_Z, b_discarded);
  const double norm = spectrum_norm(bt, brems_constants.F_Z);
  const double depol = bremsstrahlung_depolarization(kin.E_beam, kin.E_vertex, kin.Z_eff);
  const double beam_pol_factor = 1.0 - depol;
  double result = brems * sigma_internal / norm;
  if (flags.do_polarized && flags.beam_depolarization) result = result * beam_pol_factor;
  return result;
}

// Outer integrand of I4 over u = y_after^(bt_a): fixes E' = E_p/(1-y) (stored in
// outer_Ep_vertex for the inner integrand) and integrates over E with
// new_integrand_E_inner().
double ExternalRC::new_integrand_Ep_outer(double u) {
  const auto& flags = ctx_.flags;
  constexpr double tolerance_inner = 5.0e-4;  // relative accuracy of the inner E integral
  const double E_beam = kin.E_beam, E_prime = kin.E_prime, x_cut = kin.x_cut;
  const double elastic_margin = 1.0e-5;
  double bt = brems_constants.b * state.t_after;
  const double inv_bt = 1.0 / bt;
  const double y = std::pow(u, inv_bt);
  y_after_current_ = y;
  outer_Ep_vertex = E_prime / (1.0 - y);
  const double Ep_vertex = outer_Ep_vertex;
  const double norm = spectrum_norm(bt, brems_constants.F_Z);

  // E from the elastic threshold for this E' up to E_s - Delta
  const double sin2_half_theta = square(std::sin(kin.theta_deg * pi_local / 360.0));
  const double E_max = E_beam - state.soft_cut;
  double E_min = Ep_vertex / (1.0 - (2.0 * Ep_vertex / proton_mass) * sin2_half_theta) + elastic_margin;
  const double W2_cut = proton_mass * proton_mass + (1.0 / x_cut - 1.0) *
                                                        (4.0 * Ep_vertex * Ep_vertex * sin2_half_theta) /
                                                        (1.0 - 2.0 * Ep_vertex * sin2_half_theta / (proton_mass * x_cut));
  if (!flags.tails_on)
    E_min = (W2_cut - proton_mass * proton_mass + 2.0 * proton_mass * Ep_vertex) /
            (2.0 * proton_mass - 4.0 * Ep_vertex * sin2_half_theta);

  double I_inner = 0.0;
  if (E_max > E_min) {
    bt = brems_constants.b * state.t_before;
    const double u_min = std::pow((E_beam - E_max) / E_beam, bt);
    const double u_max = std::pow((E_beam - E_min) / E_beam, bt);
    int n_max_level = 0;
    I_inner = numerics::adaptive_simpson([this](double x) { return new_integrand_E_inner(x); }, u_min, u_max,
                                         tolerance_inner, n_max_level);
  }
  return I_inner / norm;
}

// Inner integrand of I4 over u = y_before^(bt_b): phi(y_b) phi(y_a) sigma_int(E, E') / norm.
// The E'-side weight phi(y_a) uses a variable that is never set in the Fortran (y_a = 0,
// phi = 1 + F(Z)): defect B32/B33; fixes.b32_b33_extern_ep_weight uses the correct
// weight phi(y_a)/(1-y_a).
double ExternalRC::new_integrand_E_inner(double u) {
  const auto& flags = ctx_.flags;
  const double bt = brems_constants.b * state.t_before;
  const double inv_bt = 1.0 / bt;
  const double y = std::pow(u, inv_bt);
  kin.E_vertex = kin.E_beam * (1.0 - y);
  const double sigma_internal = internal_.sigma_radiated(kin.E_vertex, outer_Ep_vertex, kin.theta_deg);
  const double norm = spectrum_norm(bt, brems_constants.F_Z);
  const double brems_before = bremsstrahlung_spectrum(y, kin.Z_eff, brems_constants.F_Z, brems_constants.b);
  double brems_after;
  if (!ctx_.fixes.b32_b33_extern_ep_weight) {
    brems_after = bremsstrahlung_spectrum(y_ep_never_set_, kin.Z_eff, brems_constants.F_Z,
                                          brems_constants.b);  // = 1 + F(Z)
  } else {
    // E'-side density I(E', E_p, t_a) dE' = phi(y)/(1-y) du / norm, y = 1 - E_p/E'
    brems_after = bremsstrahlung_spectrum(y_after_current_, kin.Z_eff, brems_constants.F_Z, brems_constants.b) /
                  (1.0 - y_after_current_);
  }
  const double depol = bremsstrahlung_depolarization(kin.E_beam, kin.E_vertex, kin.Z_eff);
  const double beam_pol_factor = 1.0 - depol;
  double result = brems_before * brems_after * sigma_internal / norm;
  if (flags.do_polarized && flags.beam_depolarization) result = result * beam_pol_factor;
  return result;
}

// =======================================================================================
// extern.f (external_code = 1, the older version)
// =======================================================================================

// Radiator only after the scattering (t_before = 0); E' integral with Runge-Kutta.
double ExternalRC::sigma_external_old_after_only(double t_after) {
  const auto& flags = ctx_.flags;
  const double E_beam = kin.E_beam, E_prime = kin.E_prime, theta_deg = kin.theta_deg, Z_eff = kin.Z_eff,
               x_cut = kin.x_cut;
  constexpr double tolerance = 5.0e-5, first_step = 0.01, min_step = 1.0e-30;  // Runge-Kutta settings
  state.t_before = 0.0;
  state.t_after = t_after;
  state.soft_cut = flags.external_soft_cut;  // nominal 0.01 GeV
  if (flags.external_cut_test) state.soft_cut = 0.05;
  const double soft_cut = state.soft_cut;
  const double sin2_half_theta = square(std::sin(theta_deg * pi_local / 360.0));
  (void)energy_loss_probability(E_beam, E_prime, t_after, Z_eff, false, brems_constants);  // sets F(Z), b

  // P_after with the full Tsai normalisation 1/Gamma(1+bt) (cancels in the ratio)
  const double bt = brems_constants.b * t_after;
  const double gamma_factor = 1.0 / std::tgamma(1.0 + bt);  // Fortran intrinsic GAMMA
  const double y_limit = soft_cut / E_prime;
  double prob_soft_after = gamma_factor * (std::pow(y_limit, bt)) *
                           ((1.0 - bt * y_limit / (1.0 + bt)) * (1.0 + brems_constants.F_Z) +
                            3.0 * bt * y_limit * y_limit / (4.0 * (2.0 + bt)));
  const double norm =
      gamma_factor * ((1.0 - bt / (1.0 + bt)) * (1.0 + brems_constants.F_Z) + 3.0 * bt / (4.0 * (2.0 + bt)));
  prob_soft_after = prob_soft_after / norm;

  const double sigma_internal = internal_.sigma_radiated(E_beam, E_prime, theta_deg);
  const double I1 = sigma_internal * prob_soft_after;

  double Ep_max = E_beam / (1.0 + (2.0 * E_beam / proton_mass) * sin2_half_theta);
  const double W2_cut = proton_mass * proton_mass +
                        (1.0 / x_cut - 1.0) * (4.0 * E_beam * E_beam * sin2_half_theta /
                                               (1.0 + 2.0 * E_beam * sin2_half_theta / (proton_mass * x_cut)));
  if (!flags.tails_on)
    Ep_max = (proton_mass * proton_mass + 2.0 * proton_mass * E_beam - W2_cut) /
             (2.0 * proton_mass + 4.0 * E_beam * sin2_half_theta);
  const double Ep_min = E_prime + soft_cut;
  double I2 = 0.0;
  if (Ep_max > Ep_min)
    I2 = runge_kutta_.integrate([this](double x) { return integrand_Ep(x); }, I2, Ep_min, Ep_max, tolerance,
                                first_step, min_step);
  return I1 + I2;
}

// Radiators before and after: I1..I4, with I4 integrated over (W^2, Q^2).
double ExternalRC::sigma_external_old(double t_before, double t_after) {
  const auto& flags = ctx_.flags;
  const double E_beam = kin.E_beam, E_prime = kin.E_prime, theta_deg = kin.theta_deg, Z_eff = kin.Z_eff,
               x_cut = kin.x_cut;
  // Runge-Kutta settings; the W^2 < W2_split = 1 GeV^2 part of I4 (elastic/quasi-elastic
  // region) uses the finer tolerance_inner
  constexpr double tolerance_inner = 3.0e-6, tolerance = 5.0e-5, first_step = 0.01, min_step = 1.0e-30,
                   W2_split = 1.0;
  state.t_before = t_before;
  state.t_after = t_after;
  state.soft_cut = flags.external_soft_cut;  // nominal 0.01 GeV
  if (flags.external_cut_test) state.soft_cut = 0.05;
  const double soft_cut = state.soft_cut;
  const double elastic_margin = 1.0e-5;  // stay this far [GeV] from the elastic peak
  const double sin2_half_theta = square(std::sin(theta_deg * pi_local / 360.0));
  (void)energy_loss_probability(E_beam, E_beam / 2.0, t_before, Z_eff, false, brems_constants);  // F(Z), b

  // P_before
  double bt = brems_constants.b * t_before;
  double gamma_factor = 1.0 / std::tgamma(1.0 + bt);
  double y_limit = soft_cut / E_beam;
  double prob_soft_before = gamma_factor * (std::pow(y_limit, bt)) *
                            ((1.0 - bt * y_limit / (1.0 + bt)) * (1.0 + brems_constants.F_Z) +
                             3.0 * bt * y_limit * y_limit / (4.0 * (2.0 + bt)));
  double norm =
      gamma_factor * ((1.0 - bt / (1.0 + bt)) * (1.0 + brems_constants.F_Z) + 3.0 * bt / (4.0 * (2.0 + bt)));
  prob_soft_before = prob_soft_before / norm;
  // (PROBTOT_E, PROBTOT_EP: computed but unused in the Fortran)

  // P_after
  bt = brems_constants.b * t_after;
  gamma_factor = 1.0 / std::tgamma(1.0 + bt);
  y_limit = soft_cut / E_prime;
  double prob_soft_after = gamma_factor * (std::pow(y_limit, bt)) *
                           ((1.0 - bt * y_limit / (1.0 + bt)) * (1.0 + brems_constants.F_Z) +
                            3.0 * bt * y_limit * y_limit / (4.0 * (2.0 + bt)));
  norm = gamma_factor * ((1.0 - bt / (1.0 + bt)) * (1.0 + brems_constants.F_Z) + 3.0 * bt / (4.0 * (2.0 + bt)));
  prob_soft_after = prob_soft_after / norm;

  const double sigma_internal = internal_.sigma_radiated(E_beam, E_prime, theta_deg);
  const double I1 = sigma_internal * prob_soft_before * prob_soft_after;

  // I2: E' integrated
  double Ep_max = E_beam / (1.0 + (2.0 * E_beam / proton_mass) * sin2_half_theta) - elastic_margin;
  double W2_cut = proton_mass * proton_mass +
                  (1.0 / x_cut - 1.0) * (4.0 * E_beam * E_beam * sin2_half_theta /
                                         (1.0 + 2.0 * E_beam * sin2_half_theta / (proton_mass * x_cut)));
  if (!flags.tails_on)
    Ep_max = (proton_mass * proton_mass + 2.0 * proton_mass * E_beam - W2_cut) /
             (2.0 * proton_mass + 4.0 * E_beam * sin2_half_theta);
  const double Ep_min = E_prime + soft_cut;
  double I2 = 0.0;
  int n_max_level = 0;
  if (Ep_max > Ep_min)
    I2 = numerics::adaptive_simpson([this](double x) { return integrand_Ep(x); }, Ep_min, Ep_max, tolerance,
                                    n_max_level);
  I2 = I2 * prob_soft_before;

  // I3: E integrated
  const double E_max = E_beam - soft_cut;
  double E_min = E_prime / (1.0 - (2.0 * E_prime / proton_mass) * sin2_half_theta) + elastic_margin;
  W2_cut = proton_mass * proton_mass + (1.0 / x_cut - 1.0) * (4.0 * E_prime * E_prime * sin2_half_theta) /
                                           (1.0 - 2.0 * E_prime * sin2_half_theta / (proton_mass * x_cut));
  if (!flags.tails_on)
    E_min = (W2_cut - proton_mass * proton_mass + 2.0 * proton_mass * E_prime) /
            (2.0 * proton_mass - 4.0 * E_prime * sin2_half_theta);
  double I3 = 0.0;
  if (E_max > E_min && prob_soft_after > 0.001)  // integrated downwards "for improved accuracy"
    I3 = runge_kutta_.integrate([this](double x) { return old_integrand_E(x); }, I3, E_max, E_min, tolerance,
                                first_step, min_step);
  I3 = -(I3 * prob_soft_after);

  // I4: both integrated, over (W^2, Q^2) of the vertex instead of (E, E')
  double W2_min = proton_mass * proton_mass + elastic_margin;
  const double W2_max = proton_mass * proton_mass + 2.0 * proton_mass * ((E_beam - soft_cut) - (E_prime + soft_cut)) -
                        4.0 * (E_beam - soft_cut) * (E_prime + soft_cut) * sin2_half_theta;
  W2_cut = proton_mass * proton_mass + (1.0 / x_cut - 1.0) * (4.0 * E_prime * E_prime * sin2_half_theta) /
                                           (1.0 - 2.0 * E_prime * sin2_half_theta / (proton_mass * x_cut));
  if (!flags.tails_on) W2_min = W2_cut;
  double I4 = 0.0, I4_high = 0.0;
  if (flags.external_peaking) {
    I4 = I2 * I3 / I1;  // peaking estimate
  } else {
    auto f4 = [this](double x) { return old_integrand_W2(x); };
    if (W2_split < W2_max) {
      I4 = runge_kutta_.integrate(f4, I4, W2_min, W2_split, tolerance_inner, first_step, min_step);
      I4_high = runge_kutta_.integrate(f4, I4_high, W2_split, W2_max, tolerance, first_step, min_step);
    } else {
      I4 = runge_kutta_.integrate(f4, I4, W2_min, W2_max, tolerance_inner, first_step, min_step);
    }
  }
  I4 = I4 + I4_high;
  return I1 + I2 + I3 + I4;
}

// E' integrand in the direct variable: I(E', E_p, t_a) sigma_int(E_s, E')  (EXTERNI2;
// used by both versions).
double ExternalRC::integrand_Ep(double Ep) {
  const double Ep_vertex = Ep;
  const double sigma_internal = internal_.sigma_radiated(kin.E_beam, Ep_vertex, kin.theta_deg);
  const double brems =
      energy_loss_probability(Ep_vertex, kin.E_prime, state.t_after, kin.Z_eff, false, brems_constants);
  return brems * sigma_internal;
}

// E integrand in the direct variable: I(E_s, E, t_b) sigma_int(E, E_p) (x beam
// polarization factor)  (EXTERNI3).
double ExternalRC::old_integrand_E(double E) {
  const auto& flags = ctx_.flags;
  kin.E_vertex = E;
  const double sigma_internal = internal_.sigma_radiated(kin.E_vertex, kin.E_prime, kin.theta_deg);
  const double brems =
      energy_loss_probability(kin.E_beam, kin.E_vertex, state.t_before, kin.Z_eff, false, brems_constants);
  const double depol = bremsstrahlung_depolarization(kin.E_beam, kin.E_vertex, kin.Z_eff);
  const double beam_pol_factor = 1.0 - depol;
  double result = brems * sigma_internal;
  if (flags.do_polarized && flags.beam_depolarization) result = result * beam_pol_factor;
  return result;
}

// Outer integrand of I4 over the vertex W^2: inner integral over Q^2 (EXTERNI4).
double ExternalRC::old_integrand_W2(double W2_value) {
  const auto& flags = ctx_.flags;
  constexpr double tolerance_inner = 5.0e-5, tiny = 1.0e-14;
  state.W2 = W2_value;
  const double W2 = state.W2;
  const double sin2_half_theta = square(std::sin(kin.theta_deg * pi_local / 360.0));
  const double E_vertex_max = kin.E_beam - state.soft_cut;
  const double Ep_vertex_min = kin.E_prime + state.soft_cut;
  // Q^2 range allowed at this W^2 for E <= E_s - Delta and E' >= E_p + Delta
  double I_inner = 0.0;
  const double Q2_min = (proton_mass * proton_mass - 2.0 * proton_mass * Ep_vertex_min - W2) /
                        (1.0 - proton_mass / (2.0 * Ep_vertex_min * sin2_half_theta));
  double Q2_max = (proton_mass * proton_mass + 2.0 * proton_mass * E_vertex_max - W2) /
                  (1.0 + proton_mass / (2.0 * E_vertex_max * sin2_half_theta));
  if (!flags.tails_on) {
    const double Q2_cut = (W2 - proton_mass * proton_mass) / (1.0 / kin.x_cut - 1.0);
    if (Q2_cut < Q2_max) Q2_max = Q2_cut;
  }
  int n_max_level = 0;
  if (std::fabs(Q2_max - Q2_min) > tiny)
    I_inner = numerics::adaptive_simpson([this](double x) { return old_integrand_Q2(x); }, Q2_min, Q2_max,
                                         tolerance_inner, n_max_level);
  return I_inner;
}

// Inner integrand of I4 over the vertex Q^2 at fixed W^2: solves for the vertex (E, E')
// and returns I(E_s,E,t_b) I(E',E_p,t_a) sigma_int(E,E') / Jacobian  (EXTERNI5).
double ExternalRC::old_integrand_Q2(double Q2_value) {
  const auto& flags = ctx_.flags;
  const double Q2 = Q2_value;
  const double W2 = state.W2;
  const double sin2_half_theta = square(std::sin(kin.theta_deg * pi_local / 360.0));
  // E - E' = nu = (W^2 + Q^2 - M^2)/(2M) and E E' = Q^2/(4 sin^2(theta/2))
  const double b_coef = (W2 + Q2 - proton_mass * proton_mass) / (2.0 * proton_mass);
  const double c_coef = Q2 / (4.0 * sin2_half_theta);
  const double root = std::sqrt(b_coef * b_coef + 4.0 * c_coef);
  const double jacobian = 8.0 * proton_mass * sin2_half_theta * root;  // d(W^2,Q^2)/d(E,E')
  kin.E_vertex = 0.5 * (b_coef + root);
  const double Ep_vertex = 0.5 * (-b_coef + root);
  const double sigma_internal = internal_.sigma_radiated(kin.E_vertex, Ep_vertex, kin.theta_deg);
  const double brems_before =
      energy_loss_probability(kin.E_beam, kin.E_vertex, state.t_before, kin.Z_eff, false, brems_constants);
  const double brems_after =
      energy_loss_probability(Ep_vertex, kin.E_prime, state.t_after, kin.Z_eff, false, brems_constants);
  const double depol = bremsstrahlung_depolarization(kin.E_beam, kin.E_vertex, kin.Z_eff);
  const double beam_pol_factor = 1.0 - depol;
  double result = brems_before * brems_after * sigma_internal / jacobian;
  if (flags.do_polarized && flags.beam_depolarization) result = result * beam_pol_factor;
  return result;
}

}  // namespace rcslacpol::rc
