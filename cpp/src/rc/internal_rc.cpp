/*
 * internal_rc.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: sigmarNEW.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file internal_rc.cpp
 * @brief Internal radiative correction after Kukhto & Shumeiko, NPB 219, 412 (1983):
 *        port of sigmarNEW.f.  Physics overview and notation: internal_rc.hpp.
 *
 * The arithmetic is transcribed operation by operation in the Fortran evaluation order
 * (left to right, parentheses kept), so that the results can be compared bit for bit with
 * the Fortran.  The K&S symbols (S, X, Y, t, I, A, ...) are kept short on purpose.
 *
 * Dead code not ported: the OLDR1R2 branch of RR (approximate formulas A.11-A.14 behind a
 * DATA-initialised .FALSE. that is never changed) and commented-out ODEINT calls.
 */
#include "rcslacpol/rc/internal_rc.hpp"

#include <cmath>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/numerics/adaptive_simpson.hpp"

namespace rcslacpol::rc {

using namespace rcslacpol::constants;

namespace {
inline double square(double x) { return x * x; }  // Fortran x**2
/// One-letter target code passed to the structure-function model; keeps the previous
/// value for an unknown target, as the SAVEd Fortran variable TGT.
inline char target_letter(const std::string& target, char prev) {
  if (target == "NH3") prev = 'P';
  if (target == "HE3") prev = '3';
  if (target == "ND3") prev = 'D';
  if (target == "LID") prev = 'D';
  if (target == "NEU") prev = 'N';
  return prev;
}
}  // namespace

// ---------------------------------------------------------------------------------------
// sigma_radiated (SIGMAR): the internally radiated cross section at one point.
// Steps: (1) elastic tail of the nucleus (not NH3); (2) kinematics for the nucleon,
// Born cross section, vertex correction; (3) proton-elastic (NH3) or quasi-elastic tail;
// (4) inelastic tail (exact or peaking); (5) conversion to nb/(sr GeV) and the combined
// quantities stored in results[slot].
double InternalRC::sigma_radiated(double E_beam_in, double E_prime_in, double theta_deg_in) {
  auto& flags = ctx_.flags;
  auto& kin = point;
  auto& res = results;  // row n = slot is filled
  kin.E_beam = E_beam_in;
  kin.E_prime = E_prime_in;
  kin.theta_deg = theta_deg_in;
  // The external RC needs one of pol/unpol at a time; with both requested only the
  // internal RC is done (Fortran comment).
  if (in_external_rc && flags.do_polarized && flags.do_unpolarized) in_external_rc = false;
  const int n = slot;

  res.born_unpol[n] = 0.0;
  res.born_pol[n] = 0.0;
  res.elastic_tail_unpol[n] = 0.0;
  res.elastic_tail_pol[n] = 0.0;
  res.quasielastic_tail_unpol[n] = 0.0;
  res.quasielastic_tail_pol[n] = 0.0;
  res.inelastic_tail_unpol[n] = 0.0;
  res.inelastic_tail_pol[n] = 0.0;

  double sig = 0.0, delta_inf = 0.0;
  // (1) elastic tail of the nucleus (not for NH3: there the proton elastic tail is tail 2)
  if (kin.target != "NH3") {
    set_kinematics(1);
    if (flags.tails_on) elastic_tail(1, sig, res.elastic_tail_unpol[n], res.elastic_tail_pol[n]);
  }
  // (2) nucleon kinematics, Born cross section and vertex correction
  set_kinematics(2);
  res.x[n] = kin.x_bjorken;
  res.y[n] = kin.y_bjorken;
  // Below the pion threshold there is no Born DIS cross section and no inelastic tail
  // (S. Kuhn's change; not applied to ND3, see defect B30/B31).
  bool above_threshold = true;
  if ((kin.W2 < ctx_.run_constants.pion_threshold_MX2) && (kin.target != "ND3")) above_threshold = false;

  if (above_threshold) born_cross_section(kin.W2, 1.0, 1.0, sig, res.born_unpol[n], res.born_pol[n]);

  kin.sigma_born_unpol = res.born_unpol[n];
  kin.sigma_born_pol = res.born_pol[n];
  kin.sigma_born = kin.sigma_born_unpol + kin.sigma_born_pol;

  vertex_correction(res.delta_vr[n], delta_inf);

  // (3) proton elastic tail (NH3) or quasi-elastic tail (3He, LiD, neutron; none for ND3)
  if (kin.target == "NH3" && flags.tails_on) elastic_tail(2, sig, res.elastic_tail_unpol[n], res.elastic_tail_pol[n]);
  if ((kin.target != "NH3" && kin.target != "ND3") && flags.tails_on)
    elastic_tail(2, sig, res.quasielastic_tail_unpol[n], res.quasielastic_tail_pol[n]);

  // (4) inelastic tail.  Special case kept from the original: transverse target with
  // g2_model_code = 5 has no polarized inelastic tail (and no polarized Born for W^2 > 4.3).
  const bool saved_do_polarized = flags.do_polarized;
  if (kin.polarization_type == "TRAN" && flags.g2_model_code == 5 && flags.do_polarized) {
    flags.do_polarized = false;
    if (kin.W2 > 4.3) res.born_pol[n] = 0.0;
  }
  if (flags.internal_peaking) {
    if (above_threshold) inelastic_tail_peaking(sig, res.inelastic_tail_unpol[n], res.inelastic_tail_pol[n]);
  } else {
    if (above_threshold) inelastic_tail(sig, res.inelastic_tail_unpol[n], res.inelastic_tail_pol[n]);
  }
  flags.do_polarized = saved_do_polarized;

  // (5) to nb/(sr GeV).  The K&S expressions used here equal d^2sigma/(dOmega dE') / E'
  // in GeV^-4 (checked on the Born term: N/Y^2 [2 M W1 (Y - 2m^2) + ...] x E' is the
  // usual 4 alpha^2 E'^2/Q^4 [W2 cos^2 + 2 W1 sin^2]); x hbar c^2 [GeV^2 ub] x 1000 [nb/ub].
  const double E_prime = kin.E_prime;
  res.born_unpol[n] = res.born_unpol[n] * hbarc2 * E_prime * 1000.0;
  res.born_pol[n] = res.born_pol[n] * hbarc2 * E_prime * 1000.0;
  res.elastic_tail_unpol[n] = res.elastic_tail_unpol[n] * hbarc2 * E_prime * 1000.0;
  res.elastic_tail_pol[n] = res.elastic_tail_pol[n] * hbarc2 * E_prime * 1000.0;
  res.quasielastic_tail_unpol[n] = res.quasielastic_tail_unpol[n] * hbarc2 * E_prime * 1000.0;
  res.quasielastic_tail_pol[n] = res.quasielastic_tail_pol[n] * hbarc2 * E_prime * 1000.0;
  res.inelastic_tail_unpol[n] = res.inelastic_tail_unpol[n] * hbarc2 * E_prime * 1000.0;
  res.inelastic_tail_pol[n] = res.inelastic_tail_pol[n] * hbarc2 * E_prime * 1000.0;

  // radiated = Born (1 + delta_VR) + tails, or with exponentiation of the soft-photon part
  // (K&S Eq. 39): e^delta_inf [Born (1 + delta_VR - delta_inf) + inelastic tail] + elastic tails
  if (flags.multi_soft_photons) {
    res.radiated_pol[n] = std::exp(delta_inf) * (res.born_pol[n] * (1.0 + res.delta_vr[n] - delta_inf) + res.inelastic_tail_pol[n]) +
                    res.elastic_tail_pol[n] + res.quasielastic_tail_pol[n];
    res.radiated_unpol[n] = std::exp(delta_inf) * (res.born_unpol[n] * (1.0 + res.delta_vr[n] - delta_inf) + res.inelastic_tail_unpol[n]) +
                    res.elastic_tail_unpol[n] + res.quasielastic_tail_unpol[n];
  } else {
    res.radiated_pol[n] = res.born_pol[n] * (1.0 + res.delta_vr[n]) + res.inelastic_tail_pol[n] + res.elastic_tail_pol[n] + res.quasielastic_tail_pol[n];
    res.radiated_unpol[n] = res.born_unpol[n] * (1.0 + res.delta_vr[n]) + res.inelastic_tail_unpol[n] + res.elastic_tail_unpol[n] + res.quasielastic_tail_unpol[n];
  }

  // derived quantities: deltas in %, Born and radiated asymmetries, tail fractions
  if (res.born_pol[n] != 0.0) res.delta_internal_pol[n] = (res.radiated_pol[n] / res.born_pol[n] - 1.0) * 100.0;
  if (res.born_unpol[n] != 0.0) res.delta_internal_unpol[n] = (res.radiated_unpol[n] / res.born_unpol[n] - 1.0) * 100.0;
  if (res.born_unpol[n] != 0.0) res.asym_born[n] = res.born_pol[n] / res.born_unpol[n];

  res.asym_radiated_internal[n] = res.radiated_pol[n] / res.radiated_unpol[n];

  if (res.asym_radiated_internal[n] != 0.0) res.ratio_born_over_radiated_internal[n] = res.asym_born[n] / res.asym_radiated_internal[n];
  if (res.born_unpol[n] != 0.0) res.tail_fraction_unpol[n] = (res.elastic_tail_unpol[n] + res.quasielastic_tail_unpol[n]) / res.born_unpol[n] * 100.0;
  if (res.born_pol[n] != 0.0) res.tail_fraction_pol[n] = (res.elastic_tail_pol[n] + res.quasielastic_tail_pol[n]) / res.born_pol[n] * 100.0;
  // A_Born - A_rad (x 100) to first order in the radiative terms
  if (!in_external_rc && res.born_unpol[n] != 0.0) {
    res.asym_difference_internal[n] = 100.0 *
                    (res.born_pol[n] * (res.inelastic_tail_unpol[n] + res.elastic_tail_unpol[n] + res.quasielastic_tail_unpol[n]) -
                     res.born_unpol[n] * (res.inelastic_tail_pol[n] + res.elastic_tail_pol[n] + res.quasielastic_tail_pol[n])) /
                    (res.born_unpol[n] * res.born_unpol[n] * (1.0 + res.delta_vr[n]) +
                     res.born_unpol[n] * (res.inelastic_tail_unpol[n] + res.elastic_tail_unpol[n] + res.quasielastic_tail_unpol[n]));
  }

  if (flags.do_polarized) last_result_ = res.radiated_pol[n];
  if (flags.do_unpolarized) last_result_ = res.radiated_unpol[n];
  return last_result_;
}

// ---------------------------------------------------------------------------------------
// vertex_correction (DELTAVR): K&S Eq. 33.  delta_inf = t_r ln(nu_max^2/(S' X')) is the
// infrared part that is exponentiated with multi_soft_photons; the rest is the vertex
// correction, lepton (e, mu, tau) and hadronic vacuum polarization and the finite soft-
// photon terms.
void InternalRC::vertex_correction(double& delta_vr, double& delta_inf) {
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  if (!vertex_constants_set_) {
    vertex_constants_set_ = true;
    cc1_ = 13.0 / 6.0;
    cc2_ = 2.0 / 3.0;
    cc3_ = 48.0 / 9.0;
    cc4_ = 8.0 * run.tau_mass2 / 3.0;
    cc5_ = run.pi_squared / 6.0;
  }
  // light-lepton vacuum-polarisation loop of the *other* light lepton (the incident
  // lepton's own loop is in CC1*LITLM): mu loop for electrons, e loop for muons.
  const double other_lepton_mass2 = (kin.lepton == "MUON") ? electron_mass2 : run.muon_mass2;
  // hadronic vacuum polarisation: Burkhardt, TASSO note 192
  double hvp_a, hvp_b, hvp_c;
  if (kin.Y < 1.0) {
    hvp_a = -1.345e-9;
    hvp_b = -2.302e-3;
    hvp_c = 4.091;  // REAL*4 literal in the Fortran (double here)
  } else if (kin.Y < 64.0) {
    hvp_a = -1.512e-3;
    hvp_b = -2.822e-3;
    hvp_c = 1.218;  // REAL*4 literal in the Fortran (double here)
  } else {
    hvp_a = -1.1344e-3;
    hvp_b = -3.0680e-3;
    hvp_c = 9.9992e-1;
  }
  const double delta_vac_hadronic = ((-2.0) / run.alpha_over_pi) * (hvp_a + hvp_b * std::log(1.0 + hvp_c * kin.Y));

  delta_inf = kin.t_r * std::log((kin.nu_max * kin.nu_max) / (kin.S_prime * kin.X_prime));
  delta_vr = delta_inf + run.alpha_over_pi * (cc1_ * kin.log_Q2_over_m2 + cc2_ * std::log(kin.Y / other_lepton_mass2) - cc3_ +
                           cc2_ * (kin.Y + 2.0 * run.tau_mass2) * kin.L_m_tau +
                           cc4_ / kin.Y * (1.0 - 2.0 * run.tau_mass2 * kin.L_m_tau) + delta_vac_hadronic -
                           0.5 * square(std::log(kin.S_prime / kin.X_prime)) +
                           spence((kin.S * kin.X - run.target_mass2 * kin.Y) / (kin.S_prime * kin.X_prime), run.pi_squared) - cc5_);
}

// ---------------------------------------------------------------------------------------
// dot4 (DOT): a.b with metric (+,+,+,-), components 1..4 (4 = energy).
double InternalRC::dot4(const double* v1, const double* v2) {
  static const double metric[5] = {0.0, 1.0, 1.0, 1.0, -1.0};
  double d = 0.0;
  for (int i = 1; i <= 4; ++i) d = d + metric[i] * v1[i] * v2[i];
  return d;
}

// ---------------------------------------------------------------------------------------
// set_kinematics (GETREADY): masses for the tail (1: nucleus mass for d, 3He; 2:
// nucleon), pion threshold, 4-vectors in the lab and all invariants of PointKinematics.
// Writes ctx_.run_constants (target and lepton masses) as the Fortran /RADCONST/.
void InternalRC::set_kinematics(int tail) {
  auto& flags = ctx_.flags;
  auto& run = ctx_.run_constants;
  auto& kin = point;
  flags.unpolarized_model_code = 12;
  if (kin.lepton == "MUON")
    run.lepton_mass = muon_mass;
  else  // assume incident electron
    run.lepton_mass = electron_mass;
  // For d and 3He the effective pion threshold is lowered by Fermi smearing.
  if (kin.target != "NH3")
    run.pion_threshold_MX2 = 1.1;
  else
    run.pion_threshold_MX2 = (pi0_mass + nucleon_mass) * (pi0_mass + nucleon_mass);

  if (tail == 1) {
    if (kin.target == "ND3") run.target_mass = deuteron_mass;
    if (kin.target == "LID") run.target_mass = deuteron_mass;
    if (kin.target == "HE3") run.target_mass = he3_mass;
    // NEU/NH3: M unchanged (defect B34)
  } else if (tail == 2) {
    run.target_mass = nucleon_mass;
  } else {
    return;
  }
  run.alpha_over_pi = alpha / pi;
  run.charge_u_squared = charge_u * charge_u;
  run.charge_d_squared = charge_d * charge_d;
  run.lepton_mass2 = run.lepton_mass * run.lepton_mass;
  run.target_mass2 = run.target_mass * run.target_mass;
  run.muon_mass2 = muon_mass * muon_mass;
  run.tau_mass2 = tau_mass * tau_mass;
  run.pi_squared = pi * pi;

  kin.theta_rad = kin.theta_deg * deg_to_rad;

  if (kin.polarization_type == "LONG" || kin.polarization_type == "long") {
    kin.scattering_phi = 90.0 * deg_to_rad;
    kin.target_spin_phi = 90.0 * deg_to_rad;
    kin.target_spin_theta = 0.0;
  } else if (kin.polarization_type == "TRAN" || kin.polarization_type == "tran") {
    kin.scattering_phi = 90.0 * deg_to_rad;
    kin.target_spin_phi = 90.0 * deg_to_rad;
    kin.target_spin_theta = 90.0 * deg_to_rad;
  }
  const double M = run.target_mass, m = run.lepton_mass, m2 = run.lepton_mass2, M2 = run.target_mass2;
  kin.k1[1] = 0.0;
  kin.k1[2] = 0.0;
  kin.k1[3] = kin.E_beam;
  kin.k1[4] = kin.E_beam;

  kin.k2[1] = kin.E_prime * std::sin(kin.theta_rad) * std::cos(kin.scattering_phi);
  kin.k2[2] = kin.E_prime * std::sin(kin.theta_rad) * std::sin(kin.scattering_phi);
  kin.k2[3] = kin.E_prime * std::cos(kin.theta_rad);
  kin.k2[4] = kin.E_prime;

  kin.p1[1] = 0.0;
  kin.p1[2] = 0.0;
  kin.p1[3] = 0.0;
  kin.p1[4] = M;

  kin.xi[1] = 0.0;
  kin.xi[2] = 0.0;
  kin.xi[3] = kin.lepton_polarization * kin.E_beam / m;
  kin.xi[4] = kin.lepton_polarization * kin.E_beam / m;

  kin.eta[1] = kin.target_polarization * std::sin(kin.target_spin_theta) * std::cos(kin.target_spin_phi);
  kin.eta[2] = kin.target_polarization * std::sin(kin.target_spin_theta) * std::sin(kin.target_spin_phi);
  kin.eta[3] = kin.target_polarization * std::cos(kin.target_spin_theta);
  kin.eta[4] = 0.0;

  for (int i = 1; i <= 4; ++i) kin.q[i] = kin.k1[i] - kin.k2[i];

  kin.q_dot_xi = dot4(kin.q, kin.xi);
  kin.q_dot_eta = dot4(kin.q, kin.eta);
  kin.xi_dot_eta = dot4(kin.xi, kin.eta);
  kin.p1_dot_xi = dot4(kin.p1, kin.xi);
  kin.p1_dot_q = dot4(kin.p1, kin.q);
  kin.k1_dot_eta = dot4(kin.k1, kin.eta);
  kin.k2_dot_eta = dot4(kin.k2, kin.eta);
  kin.k2_dot_xi = dot4(kin.k2, kin.xi);
  kin.S = -(2.0 * dot4(kin.p1, kin.k1));
  kin.X = -(2.0 * dot4(kin.p1, kin.k2));
  kin.Y = dot4(kin.q, kin.q);

  const double S = kin.S, X = kin.X, Y = kin.Y;
  kin.Q2 = 4.0 * kin.E_beam * kin.E_prime * square(std::sin(kin.theta_rad / 2.0));
  kin.W2 = M2 + S - X - Y;
  kin.x_bjorken = kin.Q2 / (S - X);
  kin.y_bjorken = (kin.E_beam - kin.E_prime) / kin.E_beam;
  kin.Sx = S - X;
  kin.Sp = S + X;
  kin.lambda_S = S * S - 4.0 * m2 * M2;
  kin.sqrt_lambda_S = std::sqrt(kin.lambda_S);
  kin.lambda_X = X * X + 4.0 * m2 * M2;
  kin.sqrt_lambda_X = std::sqrt(kin.lambda_X);
  kin.lambda_m = Y * Y + 4.0 * m2 * Y;
  kin.sqrt_lambda_m = std::sqrt(kin.lambda_m);
  kin.flux_factor = 2.0 * alpha * alpha / kin.sqrt_lambda_S;
  kin.L_m = std::log((kin.sqrt_lambda_m + Y) / (kin.sqrt_lambda_m - Y)) / kin.sqrt_lambda_m;

  const double lambda_m_tau = Y * Y + 4.0 * run.tau_mass2 * Y;
  const double sqrt_lambda_m_tau = std::sqrt(lambda_m_tau);
  kin.L_m_tau = std::log((sqrt_lambda_m_tau + Y) / (sqrt_lambda_m_tau - Y)) / sqrt_lambda_m_tau;
  kin.log_Q2_over_m2 = std::log(Y / m2);
  kin.t_r = run.alpha_over_pi * (kin.log_Q2_over_m2 - 1.0);

  kin.Y_m = Y + 2.0 * m2;
  kin.J0 = 2.0 * (kin.Y_m * kin.L_m - 1.0);

  kin.S_prime = X + Y;
  kin.X_prime = S - Y;
  kin.nu_max = kin.W2 - run.pion_threshold_MX2;
  kin.lambda_S_prime = kin.S_prime * kin.S_prime - 4.0 * m2 * kin.W2;
  kin.lambda_X_prime = kin.X_prime * kin.X_prime - 4.0 * m2 * kin.W2;
  kin.sqrt_lambda_S_prime = std::sqrt(kin.lambda_S_prime);
  kin.sqrt_lambda_X_prime = std::sqrt(kin.lambda_X_prime);
  kin.L_S_prime = std::log((kin.S_prime + kin.sqrt_lambda_S_prime) / (kin.S_prime - kin.sqrt_lambda_S_prime)) / kin.sqrt_lambda_S_prime;
  kin.L_X_prime = std::log((kin.X_prime + kin.sqrt_lambda_X_prime) / (kin.X_prime - kin.sqrt_lambda_X_prime)) / kin.sqrt_lambda_X_prime;

  kin.lambda_Q = kin.Sx * kin.Sx + 4.0 * M2 * Y;
  kin.Delta = 2.0 * (Y * (S * X - M2 * Y) - m2 * kin.lambda_Q);
  kin.C1 = X * kin.Sx - 2.0 * M2 * Y;
  kin.C2 = 2.0 * m2 * kin.Sx - X * Y;
  kin.C1_hat = (-S) * kin.Sx - 2.0 * M2 * Y;
  kin.C2_hat = 2.0 * m2 * kin.Sx + S * Y;
}

// ---------------------------------------------------------------------------------------
// radiative_kernel (RR): the functions R of K&S Eq. 12 that multiply the structure
// functions of the radiated (hadronic) vertex, at the current (t, M_X^2).  The hadronic
// vertex kinematics (E_vertex, Ep_vertex) are rebuilt from t and nu at the same angle.
void InternalRC::radiative_kernel(double& R_pol, double& R_unpol, double& R_total, int tail) {
  auto& flags = ctx_.flags;
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  const double M = run.target_mass, m = run.lepton_mass, m2 = run.lepton_mass2, M2 = run.target_mass2;
  const double t = iv.t, S = kin.S, X = kin.X, Y = kin.Y, Sx = kin.Sx, tt = iv.tt, td = iv.td, u = iv.u;

  R_unpol = 0.0;
  R_pol = 0.0;
  // Structure functions at the radiated kinematics.
  const double two_M_nu = iv.MX2 - M2 + t;
  const double nu = two_M_nu / (2.0 * M);
  const double sin2_half_theta = square(std::sin(kin.theta_rad / 2.0));
  const double term = t / (4.0 * sin2_half_theta);
  const double E_vertex = (nu + std::sqrt(nu * nu + 4.0 * term)) / 2.0;
  const double Ep_vertex = E_vertex - nu;
  kernel_saved_.letter = target_letter(kin.target, kernel_saved_.letter);
  if (tail == 1 || tail == 2)
    sf_model_.elastic_structure_functions(flags.form_factor_model_code, flags.pauli_suppression_code, t, E_vertex, kin.target, tail, M, kernel_saved_.W1, kernel_saved_.W2_sf, kernel_saved_.G1, kernel_saved_.G2);
  if (tail == 3) sf_model_.inelastic_structure_functions(E_vertex, Ep_vertex, kin.theta_deg, kernel_saved_.letter, kernel_saved_.W1, kernel_saved_.W2_sf, kernel_saved_.G1, kernel_saved_.G2);
  const double W1_sf = kernel_saved_.W1, W2_sf = kernel_saved_.W2_sf, G1_sf = kernel_saved_.G1, G2_sf = kernel_saved_.G2;

  if (flags.do_polarized) {
    // OLDR1R2 = .FALSE. (DATA, never changed): only the exact A.6-A.9 branch is live.
    double sum1 = 0.0, sum2 = 0.0;
    for (int ii = 1; ii <= 2; ++ii) {
      const double k_dot_eta = (ii == 1) ? kin.k1_dot_eta : kin.k2_dot_eta;
      sum1 = sum1 + k_dot_eta * (2.0 * m2 * (iv.AA[2][ii] + iv.AA_hat[2][ii]) + iv.Y_d * iv.AA_d[ii]);
      sum2 = sum2 + k_dot_eta * (kin.k2_dot_xi * Sx * iv.AA_d[ii] +
                               2.0 * kin.p1_dot_xi * (m2 * (iv.AA[2][ii] + iv.AA_hat[2][ii]) - kin.Y_m * iv.AA_d[ii]));
    }
    const auto& A = iv.A;
    const auto& A_hat = iv.A_hat;
    const auto& AA = iv.AA;
    const auto& AA_hat = iv.AA_hat;
    const auto& A_d = iv.A_d;
    const auto& AA_d = iv.AA_d;
    const double t_plus = iv.t_plus, t_minus = iv.t_minus, t_m = iv.t_m, I_d = iv.I_d, F_IR = iv.F_IR;
    // K&S Eqs. A.6-A.9
    const double R1_0 = (-2.0) * m * M *
                        (2.0 * F_IR * (kin.k2_dot_xi * kin.q_dot_eta + t * kin.xi_dot_eta) +
                         kin.k2_dot_xi * (kin.q_dot_eta * td * I_d + sum1));
    const double R2_0 = (-2.0) * m * M * t *
                        (F_IR * (2.0 * kin.p1_dot_xi * kin.q_dot_eta + tt * kin.xi_dot_eta) -
                         kin.k2_dot_xi * kin.q_dot_eta * I_d * u + sum2);
    const double R1 =
        R1_0 +
        2.0 * m * M *
            (kin.k2_dot_xi * (kin.k1_dot_eta * (t_minus * AA_d[2] + t_plus * A_d[4] + t_m * (A_hat[2][4] - AA_hat[2][2]) -
                                        2.0 * m2 * (A[2][4] - AA[2][2])) +
                          kin.k2_dot_eta * (t_plus * (AA_d[2] + A_d[2]) + t * (A_hat[2][2] - AA_hat[2][2]) -
                                        2.0 * m2 * (AA[2][2] + AA_hat[2][2] + A[2][2] + A_hat[2][2]))) +
             kin.p1_dot_xi * (kin.k1_dot_eta * (t_minus * AA_d[3] + t_plus * A_d[5] + t_m * (A_hat[2][5] - AA_hat[2][3]) -
                                        2.0 * m2 * (A[2][5] - AA[2][3])) +
                          kin.k2_dot_eta * (t_plus * (AA_d[3] + A_d[6]) + t * (A_hat[2][6] - AA_hat[2][3]) -
                                        2.0 * m2 * (AA[2][3] + AA_hat[2][3] + A[2][6] + A_hat[2][6]))) +
             kin.xi_dot_eta * (t_plus * iv.A0_d + t_m * iv.A0_hat[2] - 2.0 * m2 * iv.A0[2]));
    const double R2 =
        R2_0 -
        2.0 * m * M * t *
            (kin.k2_dot_xi * (kin.k1_dot_eta * ((S - tt) * AA_d[2] - S * A_d[4] + X * (A_hat[2][4] - AA_hat[2][2])) +
                          kin.k2_dot_eta * ((X + tt) * AA_hat[2][2] + X * A_hat[2][2] - S * (AA_d[2] + A_d[2]))) +
             kin.p1_dot_xi * (kin.k1_dot_eta * ((S - tt) * AA_d[3] - S * A_d[5] + X * (A_hat[2][5] - AA_hat[2][3])) +
                          kin.k2_dot_eta * ((X + tt) * AA_hat[2][3] + X * A_hat[2][6] - S * (AA_d[3] + A_d[6]))) +
             kin.xi_dot_eta * (X * iv.A0_hat[2] - S * iv.A0_d));
    R_pol = M * G1_sf * R1 + G2_sf * R2 / M;
  }

  if (flags.do_unpolarized) {
    const double* I = iv.I;      // I[n+1] = I(n)
    const double* I_hat = iv.I_hat;  // IHAT[n+1] = IHAT(n)
    const double S1 = I[1] + (iv.t_m * kin.Y_m + 0.5 * td * td) * iv.I_d - m2 * iv.t_m * (I[3] + I_hat[3]);
    const double S2 = iv.I_d * (t * (kin.lambda_S + X * X - Sx * tt) - M2 * (t * t + Y * Y) +
                              2.0 * m2 * (2.0 * S * X + Sx * tt - tt * tt)) -
                      X * tt * I[2] - S * tt * I_hat[2] +
                      2.0 * m2 * ((M2 * t - S * (S - tt)) * I[3] + (M2 * t - X * (X + tt)) * I_hat[3]) -
                      2.0 * M2 * I[1];
    R_unpol = 2.0 * M * W1_sf * S1 + W2_sf * S2 / (2.0 * M);
  }
  R_total = R_pol + R_unpol;
}

// ---------------------------------------------------------------------------------------
// born_cross_section (SIG0): DIS Born cross section (unpolarized and spin-dependent
// parts) with k1 -> z1 k1, k2 -> z2 k2 (K&S Eq. 27 peaking kinematics; z1 = z2 = 1 gives
// the point itself), in the units of the integrals (converted in sigma_radiated()).
void InternalRC::born_cross_section(double MX2, double z1, double z2, double& sig, double& sig_unpol, double& sig_pol) {
  const auto& flags = ctx_.flags;
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  double k1_scaled[5], k2_scaled[5], q_scaled[5], xi_scaled[5];
  for (int i = 1; i <= 4; ++i) {
    k1_scaled[i] = kin.k1[i] * z1;
    k2_scaled[i] = kin.k2[i] * z2;
    q_scaled[i] = k1_scaled[i] - k2_scaled[i];
    xi_scaled[i] = k1_scaled[i] * kin.lepton_polarization / run.lepton_mass;
  }
  const double q_dot_xi_s = dot4(q_scaled, xi_scaled);
  const double q_dot_eta_s = dot4(q_scaled, kin.eta);
  const double p1_dot_q_s = dot4(kin.p1, q_scaled);
  const double xi_dot_eta_s = dot4(xi_scaled, kin.eta);
  const double p1_dot_xi_s = dot4(kin.p1, xi_scaled);

  const double S_scaled = kin.S * z1;
  const double X_scaled = kin.X * z2;
  const double Y_scaled = run.target_mass2 + S_scaled - X_scaled - MX2;
  const double flux_scaled = 2.0 * alpha * alpha / std::sqrt(S_scaled * S_scaled - 4.0 * run.lepton_mass2 * run.target_mass2);

  born_saved_.letter = target_letter(kin.target, born_saved_.letter);
  double W1_sf = 0, W2_sf = 0, G1_sf = 0, G2_sf = 0;
  sf_model_.inelastic_structure_functions(kin.E_beam * z1, kin.E_prime * z2, kin.theta_deg, born_saved_.letter, W1_sf, W2_sf, G1_sf, G2_sf);

  const double M = run.target_mass, M2 = run.target_mass2;
  if (flags.do_unpolarized)
    sig_unpol = flux_scaled / (Y_scaled * Y_scaled) *
           (2.0 * M * W1_sf * (Y_scaled - 2.0 * run.lepton_mass2) + W2_sf * (S_scaled * X_scaled - M2 * Y_scaled) / M);
  if (flags.do_polarized)
    sig_pol = flux_scaled / (Y_scaled * Y_scaled) *
           (4.0 * run.lepton_mass *
            (M2 * G1_sf * (q_dot_xi_s * q_dot_eta_s - Y_scaled * xi_dot_eta_s) - Y_scaled * G2_sf * (p1_dot_xi_s * q_dot_eta_s - p1_dot_q_s * xi_dot_eta_s)));
  sig = sig_unpol + sig_pol;
}

// ---------------------------------------------------------------------------------------
// inelastic_tail (SIGRF): integral over M_X^2 from the pion threshold to W^2 of the
// inner t integral (K&S Eq. 14).  The infrared part (F_IR x Born) is subtracted inside the
// integrand, so the integral is finite.
void InternalRC::inelastic_tail(double& sig, double& sig_unpol, double& sig_pol) {
  const auto& flags = ctx_.flags;
  constexpr double tiny = 1.0e-8;
  const double MX2_min = ctx_.run_constants.pion_threshold_MX2;
  const double MX2_max = point.W2 - tiny;
  sig_unpol = 0.0;
  sig_pol = 0.0;
  int n_max_level = 0;
  if (MX2_min < MX2_max) {
    if (flags.do_unpolarized)
      sig_unpol = numerics::adaptive_simpson([this](double x) { return inelastic_MX2_integrand_unpol(x); }, MX2_min, MX2_max, ctx_.run_constants.integration_tolerance, n_max_level);
    if (flags.do_polarized)
      sig_pol = numerics::adaptive_simpson([this](double x) { return inelastic_MX2_integrand_pol(x); }, MX2_min, MX2_max, ctx_.run_constants.integration_tolerance, n_max_level);
  }
  sig = sig_unpol + sig_pol;
}

// Outer integrand over M_X^2 (SRFA/SRFP): inner integral over t between the limits t_min,
// t_max allowed at this M_X^2.  The last (M_X^2, value) is remembered.
double InternalRC::inelastic_MX2_integrand_unpol(double MX2_value) {
  const auto& kin = point;
  iv.MX2 = MX2_value;
  if (iv.MX2 != 0.0 && iv.MX2 == memo_inelastic_MX2_unpol_.last) return memo_inelastic_MX2_unpol_.result;
  memo_inelastic_MX2_unpol_.last = iv.MX2;
  const double t_min = ((kin.W2 - iv.MX2) * (kin.Sx - std::sqrt(kin.lambda_Q)) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2);
  const double t_max = ((kin.W2 - iv.MX2) * (kin.Sx + std::sqrt(kin.lambda_Q)) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2);
  double result = 0.0;
  int n_max_level = 0;
  if (t_min < t_max) result = numerics::adaptive_simpson([this](double t) { return inelastic_t_integrand_unpol(t); }, t_min, t_max, ctx_.run_constants.integration_tolerance, n_max_level);
  memo_inelastic_MX2_unpol_.result = result;
  return result;
}

double InternalRC::inelastic_MX2_integrand_pol(double MX2_value) {
  const auto& kin = point;
  iv.MX2 = MX2_value;
  if (iv.MX2 != 0.0 && iv.MX2 == memo_inelastic_MX2_pol_.last) return memo_inelastic_MX2_pol_.result;
  memo_inelastic_MX2_pol_.last = iv.MX2;
  const double t_min = ((kin.W2 - iv.MX2) * (kin.Sx - std::sqrt(kin.lambda_Q)) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2);
  const double t_max = ((kin.W2 - iv.MX2) * (kin.Sx + std::sqrt(kin.lambda_Q)) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2);
  double result = 0.0;
  int n_max_level = 0;
  if (t_min < t_max) result = numerics::adaptive_simpson([this](double t) { return inelastic_t_integrand_pol(t); }, t_min, t_max, ctx_.run_constants.integration_tolerance, n_max_level);
  memo_inelastic_MX2_pol_.result = result;
  return result;
}

// Inner integrand over t (RFA/RFP): alpha/pi N R(t, M_X^2)/t^2 minus the infrared part
// alpha/pi F_IR sigma_Born.  With tails off, the region M_X^2 < W2_cut (x > x_cut) keeps
// only the subtraction.
double InternalRC::inelastic_t_integrand_unpol(double t_value) {
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  iv.t = t_value;
  if (iv.t != 0.0 && iv.t == memo_inelastic_t_unpol_.last) return memo_inelastic_t_unpol_.result;
  memo_inelastic_t_unpol_.last = iv.t;
  set_integration_variables();
  double R_pol, R_unpol, R_total;
  radiative_kernel(R_pol, R_unpol, R_total, 3);
  double result = R_unpol * kin.flux_factor * run.alpha_over_pi / (iv.t * iv.t) - run.alpha_over_pi * iv.F_IR * kin.sigma_born_unpol;
  const double W2_cut = nucleon_mass * nucleon_mass + (1.0 / kin.x_cut - 1.0) * iv.t;
  if (!ctx_.flags.tails_on && iv.MX2 < W2_cut) result = (-run.alpha_over_pi) * iv.F_IR * kin.sigma_born_unpol;
  memo_inelastic_t_unpol_.result = result;
  return result;
}

double InternalRC::inelastic_t_integrand_pol(double t_value) {
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  iv.t = t_value;
  if (iv.t != 0.0 && iv.t == memo_inelastic_t_pol_.last) return memo_inelastic_t_pol_.result;
  memo_inelastic_t_pol_.last = iv.t;
  set_integration_variables();
  double R_pol, R_unpol, R_total;
  radiative_kernel(R_pol, R_unpol, R_total, 3);
  double result = R_pol * kin.flux_factor * run.alpha_over_pi / (iv.t * iv.t) - run.alpha_over_pi * iv.F_IR * kin.sigma_born_pol;
  const double W2_cut = nucleon_mass * nucleon_mass + (1.0 / kin.x_cut - 1.0) * iv.t;
  if (!ctx_.flags.tails_on && iv.MX2 < W2_cut) result = (-run.alpha_over_pi) * iv.F_IR * kin.sigma_born_pol;
  memo_inelastic_t_pol_.result = result;
  return result;
}

// ---------------------------------------------------------------------------------------
// inelastic_tail_peaking (SIGRF_FAST): K&S Eq. 27, photons emitted along the incident
// (s-peak) or scattered (p-peak) lepton: one integral over M_X^2 of Born cross sections at
// shifted kinematics.
void InternalRC::inelastic_tail_peaking(double& sig, double& sig_unpol, double& sig_pol) {
  const auto& flags = ctx_.flags;
  constexpr double tiny = 1.0e-8;
  const double MX2_min = ctx_.run_constants.pion_threshold_MX2;
  const double MX2_max = point.W2 - tiny;
  sig_unpol = 0.0;
  sig_pol = 0.0;
  int n_max_level = 0;
  if (MX2_min < MX2_max) {
    if (flags.do_unpolarized)
      sig_unpol = numerics::adaptive_simpson([this](double x) { return peaking_integrand_unpol(x); }, MX2_min, MX2_max, ctx_.run_constants.integration_tolerance, n_max_level);
    if (flags.do_polarized)
      sig_pol = numerics::adaptive_simpson([this](double x) { return peaking_integrand_pol(x); }, MX2_min, MX2_max, ctx_.run_constants.integration_tolerance, n_max_level);
  }
  sig = sig_unpol + sig_pol;
}

// Integrand of the peaking approximation (RFPEAKA/RFPEAKP): s-peak (k1 scaled by z1)
// and p-peak (k2 scaled by z2) Born cross sections weighted by the splitting functions,
// minus the infrared part 2 t_r sigma_Born, divided by nu = W^2 - M_X^2.
double InternalRC::peaking_integrand_unpol(double MX2_value) {
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  const double MX2 = MX2_value;  // local in RFPEAKA (not /RADVAR/)
  if (MX2 != 0.0 && MX2 == memo_peaking_unpol_.last) return memo_peaking_unpol_.result;
  memo_peaking_unpol_.last = MX2;
  const double nu = kin.W2 - MX2;
  const double nu1 = nu / (kin.S - kin.Y);
  const double nu2 = nu / (kin.X + kin.Y);
  const double z1 = 1.0 - nu1;
  const double z2 = 1.0 + nu2;
  const double weight_s = run.alpha_over_pi * (0.5 * (1.0 + z1 * z1) * kin.log_Q2_over_m2 - z1);
  const double weight_p = run.alpha_over_pi * (0.5 * (1.0 + 1.0 / (z2 * z2)) * kin.log_Q2_over_m2 - 1.0 / z2);
  auto& saved = peaking_saved_unpol_;
  born_cross_section(MX2, z1, 1.0, saved.sig_s, saved.sig_unpol_s, saved.sig_pol_s);
  born_cross_section(MX2, 1.0, z2, saved.sig_p, saved.sig_unpol_p, saved.sig_pol_p);
  double result = (weight_s * saved.sig_unpol_s + z2 * weight_p * saved.sig_unpol_p - 2.0 * kin.t_r * kin.sigma_born_unpol) / nu;
  if (!ctx_.flags.tails_on) {
    const double Q2_s_peak = kin.Q2 * kin.E_beam / (kin.E_prime + kin.Q2 / (2.0 * nucleon_mass * kin.x_cut));
    const double Q2_p_peak = kin.Q2 * kin.E_prime / (kin.E_beam - kin.Q2 / (2.0 * nucleon_mass * kin.x_cut));
    const double W2_cut_s = nucleon_mass * nucleon_mass + (1.0 / kin.x_cut - 1.0) * Q2_s_peak;
    const double W2_cut_p = nucleon_mass * nucleon_mass + (1.0 / kin.x_cut - 1.0) * Q2_p_peak;
    result = (-2.0) * kin.t_r * kin.sigma_born_unpol / nu;
    if (MX2 > W2_cut_s) result = result + z2 * weight_p * saved.sig_unpol_p / nu;
    if (MX2 > W2_cut_p) result = result + weight_s * saved.sig_unpol_s / nu;
  }
  memo_peaking_unpol_.result = result;
  return result;
}

double InternalRC::peaking_integrand_pol(double MX2_value) {
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  const double MX2 = MX2_value;
  if (MX2 != 0.0 && MX2 == memo_peaking_pol_.last) return memo_peaking_pol_.result;
  memo_peaking_pol_.last = MX2;
  const double nu = kin.W2 - MX2;
  const double nu1 = nu / (kin.S - kin.Y);
  const double nu2 = nu / (kin.X + kin.Y);
  const double z1 = 1.0 - nu1;
  const double z2 = 1.0 + nu2;
  const double weight_p = run.alpha_over_pi * (0.5 * (1.0 + 1.0 / (z2 * z2)) * kin.log_Q2_over_m2 - 1.0 / z2);
  const double weight_s_pol = run.alpha_over_pi * (0.5 * (1.0 + z1) * kin.log_Q2_over_m2 - 1.0 - nu1 * z1);
  auto& saved = peaking_saved_pol_;
  born_cross_section(MX2, z1, 1.0, saved.sig_s, saved.sig_unpol_s, saved.sig_pol_s);
  born_cross_section(MX2, 1.0, z2, saved.sig_p, saved.sig_unpol_p, saved.sig_pol_p);
  double result = (weight_s_pol * saved.sig_pol_s + z2 * weight_p * saved.sig_pol_p - 2.0 * kin.t_r * kin.sigma_born_pol) / nu;
  if (!ctx_.flags.tails_on) {
    const double Q2_s_peak = kin.Q2 * kin.E_beam / (kin.E_prime + kin.Q2 / (2.0 * nucleon_mass * kin.x_cut));
    const double Q2_p_peak = kin.Q2 * kin.E_prime / (kin.E_beam - kin.Q2 / (2.0 * nucleon_mass * kin.x_cut));
    const double W2_cut_s = nucleon_mass * nucleon_mass + (1.0 / kin.x_cut - 1.0) * Q2_s_peak;
    const double W2_cut_p = nucleon_mass * nucleon_mass + (1.0 / kin.x_cut - 1.0) * Q2_p_peak;
    result = (-2.0) * kin.t_r * kin.sigma_born_pol / nu;
    // defect B35: the two terms below lack the 1/NU of RFPEAKA (latent: the driver
    // never runs FL_POL with TAIL_ON = .FALSE.).
    if (MX2 > W2_cut_s) result = result + z2 * weight_p * saved.sig_pol_p;
    if (MX2 > W2_cut_p) result = result + weight_s_pol * saved.sig_pol_s;
  }
  memo_peaking_pol_.result = result;
  return result;
}

// ---------------------------------------------------------------------------------------
// elastic_tail (SIGRN): radiative tail of elastic scattering (M_X = M): tail = 1
// nucleus elastic (target mass M_A), tail = 2 nucleon elastic (proton for NH3, quasi-
// elastic for nuclei); integral over t (K&S Eq. 19).  With multi_soft_photons the tail is
// multiplied by the soft-photon factor of K&S Eq. 41.
void InternalRC::elastic_tail(int tail, double& sig, double& sig_unpol, double& sig_pol) {
  const auto& flags = ctx_.flags;
  const auto& kin = point;
  tail_type_ = tail;
  iv.MX2 = ctx_.run_constants.target_mass2;
  const double t_min = ((kin.W2 - iv.MX2) * (kin.Sx - std::sqrt(kin.lambda_Q)) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2);
  const double t_max = ((kin.W2 - iv.MX2) * (kin.Sx + std::sqrt(kin.lambda_Q)) + 2.0 * iv.MX2 * kin.Y) / (2.0 * kin.W2);
  sig_unpol = 0.0;
  sig_pol = 0.0;
  int n_max_level = 0;
  if (t_min < t_max) {
    if (flags.do_unpolarized) sig_unpol = numerics::adaptive_simpson([this](double t) { return elastic_t_integrand_unpol(t); }, t_min, t_max, ctx_.run_constants.integration_tolerance, n_max_level);
    if (flags.do_polarized) sig_pol = numerics::adaptive_simpson([this](double t) { return elastic_t_integrand_pol(t); }, t_min, t_max, ctx_.run_constants.integration_tolerance, n_max_level);
  }
  if (flags.multi_soft_photons) {  // K&S Eq. 41
    const double soft_factor = std::pow(square(kin.W2 - iv.MX2) / (kin.S * kin.X_prime), kin.t_r);
    sig_unpol = sig_unpol * soft_factor;
    sig_pol = sig_pol * soft_factor;
  }
  sig = sig_unpol + sig_pol;
}

// Integrand over t of the elastic tails (RNA/RNP): alpha/pi N R(t)/t^2.
double InternalRC::elastic_t_integrand_unpol(double t_value) {
  iv.t = t_value;
  if (iv.t != 0.0 && iv.t == memo_elastic_t_unpol_.last) return memo_elastic_t_unpol_.result;
  memo_elastic_t_unpol_.last = iv.t;
  set_integration_variables();
  double R_pol, R_unpol, R_total;
  radiative_kernel(R_pol, R_unpol, R_total, tail_type_);
  const double result = R_unpol * point.flux_factor * ctx_.run_constants.alpha_over_pi / (iv.t * iv.t);
  memo_elastic_t_unpol_.result = result;
  return result;
}

double InternalRC::elastic_t_integrand_pol(double t_value) {
  iv.t = t_value;
  if (iv.t != 0.0 && iv.t == memo_elastic_t_pol_.last) return memo_elastic_t_pol_.result;
  memo_elastic_t_pol_.last = iv.t;
  set_integration_variables();
  double R_pol, R_unpol, R_total;
  radiative_kernel(R_pol, R_unpol, R_total, tail_type_);
  const double result = R_pol * point.flux_factor * ctx_.run_constants.alpha_over_pi / (iv.t * iv.t);
  memo_elastic_t_pol_.result = result;
  return result;
}

// ---------------------------------------------------------------------------------------
// spence (SPENCE): Li_2(x) = -int_0^x ln(1-u)/u du by its power series for |x| < 1 and
// the inversion formula for |x| > 1 (Tsai SLAC-PUB-848 pp. 14-15); series stopped at a
// relative term size 1e-9.
double InternalRC::spence(double x, double pi2) {
  // PI2 comes from /RADCONST/ in the Fortran (set to PI*PI by GETREADY, which always runs
  // before DELTAVR, the only caller).
  double result = 0.0;
  if (x == 1.0) {
    result = pi2 / 6.0;
  } else if (x == -1.0) {
    result = (-pi2) / 12.0;
  } else {
    double Y = 0.0;
    if (std::fabs(x) < 1.0) Y = x;
    if (std::fabs(x) > 1.0) Y = 1.0 / x;
    double term = Y, sum = Y;
    int I = 2;
    while (std::fabs(term) > std::fabs(Y * 1.0e-9)) {
      term = term * Y * double((I - 1) * (I - 1)) / double(I * I);
      sum = sum + term;
      I = I + 1;
    }
    if (std::fabs(x) < 1.0)
      result = sum;
    else if (x > 1.0)
      result = (-0.5) * square(std::log(std::fabs(x))) + pi2 / 3.0 - sum;
    else if (x < -1.0)
      result = (-0.5) * square(std::log(std::fabs(x))) - pi2 / 6.0 - sum;
  }
  return result;
}

// ---------------------------------------------------------------------------------------
// set_integration_variables (VARDEF): the auxiliary functions B_z, C_z, I(n), AA, A, ...
// of the K&S appendix at the current (t, M_X^2) (iv.t and iv.MX2 set by the caller).
void InternalRC::set_integration_variables() {
  const auto& flags = ctx_.flags;
  const auto& run = ctx_.run_constants;
  const auto& kin = point;
  const double m2 = run.lepton_mass2, M2 = run.target_mass2;
  const double S = kin.S, X = kin.X, Y = kin.Y, Sx = kin.Sx, Sp = kin.Sp, Delta = kin.Delta;
  const double t = iv.t;
  // T and MX2 (integration variables) have been set by the caller.
  iv.tt = t + iv.MX2 - M2;
  iv.td = t - Y;
  iv.u = Sx - iv.tt;
  const double tt = iv.tt, td = iv.td, u = iv.u;
  iv.B_z = S * Y * u + X * (Sx * t - Y * tt) - 2.0 * M2 * Y * td;
  iv.C_z = square(X * t - Y * (S - tt)) + 4.0 * m2 * (u * (Sx * t - Y * tt) - M2 * td * td);
  iv.B_z_hat = (-X) * Y * u - S * (Sx * t - Y * tt) - 2.0 * M2 * Y * td;
  iv.C_z_hat = square((-S) * t + Y * (X + tt)) + 4.0 * m2 * (u * (Sx * t - Y * tt) - M2 * td * td);

  // I(-1) and IHAT(-1) as changed per N. Shumeiko 5/27/94 (LMS).
  double* I = iv.I;      // I[n+1] = I(n)
  double* I_hat = iv.I_hat;  // IHAT[n+1]
  I[1] = 1.0 / std::sqrt(kin.lambda_Q);
  I[2] = 1.0 / std::sqrt(iv.C_z);
  I[3] = I[2] * iv.B_z / iv.C_z;
  I[0] = I[1] * iv.B_z / kin.lambda_Q;
  I_hat[0] = (-I[1]) * iv.B_z_hat / kin.lambda_Q;
  I_hat[1] = I[1];
  I_hat[2] = 1.0 / std::sqrt(iv.C_z_hat);
  I_hat[3] = (-I_hat[2]) * iv.B_z_hat / iv.C_z_hat;

  const double term1 = u * kin.C2 + td * kin.lambda_X;
  const double term2 = u * kin.C2_hat + td * (kin.lambda_S + kin.C1_hat);
  const double term3 = u * kin.lambda_m + td * kin.C2;

  for (int n = 0; n <= 2; ++n) {
    const double Im = I[n], In = I[n + 1], IHm = I_hat[n], IHn = I_hat[n + 1];  // (n-1), (n)
    iv.AA[n][1] = (kin.C1 * Im - term1 * In) / Delta;
    iv.AA[n][2] = (kin.C1_hat * Im + term2 * In) / Delta;
    iv.AA[n][3] = (Y * Sp * Im - term3 * In) / Delta;
    iv.AA_hat[n][1] = (kin.C1 * (IHm - td * IHn) - term1 * IHn) / Delta;
    iv.AA_hat[n][2] = (kin.C1_hat * (IHm - td * IHn) + term2 * IHn) / Delta;
    iv.AA_hat[n][3] = (Y * Sp * (IHm - td * IHn) - term3 * IHn) / Delta;
  }

  if (flags.do_polarized) {
    double TA0[3], TA0_hat[3];
    const auto& AA = iv.AA;
    const auto& AA_hat = iv.AA_hat;
    for (int n = 1; n <= 2; ++n) {
      TA0[n] = AA[n - 1][1] + AA[n - 1][2] + td * AA[n][1] + u * AA[n][3];
      TA0_hat[n] = AA_hat[n - 1][1] + AA_hat[n - 1][2] - td * AA_hat[n][2] + u * AA_hat[n][3];
      iv.A0[n] = TA0[n] / 2.0;
      iv.A0_hat[n] = TA0_hat[n] / 2.0;

      iv.A[n][1] = (kin.C1 * AA[n - 1][1] - term1 * AA[n][1] - kin.lambda_X * TA0[n]) / Delta;
      iv.A[n][2] = (kin.C1_hat * AA[n - 1][2] + term2 * AA[n][2] - kin.lambda_S * TA0[n]) / Delta;
      iv.A[n][4] = (kin.C1_hat * AA[n - 1][1] + term2 * AA[n][1] + (kin.lambda_S + kin.C1_hat) * TA0[n]) / Delta;
      iv.A[n][5] = (Y * Sp * AA[n - 1][1] - term3 * AA[n][1] - kin.C2 * TA0[n]) / Delta;
      iv.A[n][6] = (Y * Sp * AA[n - 1][2] - term3 * AA[n][2] + kin.C2_hat * TA0[n]) / Delta;

      iv.A_hat[n][1] = (kin.C1 * (AA_hat[n - 1][1] - td * AA_hat[n][1]) - term1 * AA_hat[n][1] - kin.lambda_X * TA0_hat[n]) / Delta;
      iv.A_hat[n][2] =
          (kin.C1_hat * (AA_hat[n - 1][2] - td * AA_hat[n][2]) + term2 * AA_hat[n][2] - kin.lambda_S * TA0_hat[n]) / Delta;
      iv.A_hat[n][4] = (kin.C1_hat * (AA_hat[n - 1][1] - td * AA_hat[n][1]) + term2 * AA_hat[n][1] +
                      (kin.lambda_S + kin.C1_hat) * TA0_hat[n]) /
                     Delta;
      iv.A_hat[n][5] = (Y * Sp * (AA_hat[n - 1][1] - td * AA_hat[n][1]) - term3 * AA_hat[n][1] - kin.C2 * TA0_hat[n]) / Delta;
      iv.A_hat[n][6] =
          (Y * Sp * (AA_hat[n - 1][2] - td * AA_hat[n][2]) - term3 * AA_hat[n][2] + kin.C2_hat * TA0_hat[n]) / Delta;
    }
  } else {
    for (int n = 1; n <= 2; ++n)
      for (int ii = 1; ii <= 6; ++ii) {
        iv.A[n][ii] = 0.0;
        iv.A_hat[n][ii] = 0.0;
      }
  }

  iv.t_plus = t + 2.0 * kin.Y_m;
  iv.t_minus = t - 2.0 * kin.Y_m;
  iv.I_d = (I[2] - I_hat[2]) / td;
  iv.F_IR = kin.Y_m * iv.I_d - m2 * (I[3] + I_hat[3]);
  iv.t_m = t - 2.0 * m2;
  iv.Y_d = iv.t_m - kin.Y_m;
  iv.A0_d = (iv.A0[1] - iv.A0_hat[1]) / td;
  for (int ii = 1; ii <= 6; ++ii) {
    iv.A_d[ii] = (iv.A[1][ii] - iv.A_hat[1][ii]) / td;
    if (ii <= 3) iv.AA_d[ii] = (iv.AA[1][ii] - iv.AA_hat[1][ii]) / td;
  }
}

}  // namespace rcslacpol::rc
