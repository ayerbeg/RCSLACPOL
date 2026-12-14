/*
 * internal_rc.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: sigmarNEW.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file internal_rc.hpp
 * @brief Internal radiative correction to inclusive polarized and unpolarized lepton-
 *        nucleon (nucleus) scattering, after Kukhto & Shumeiko, Nucl. Phys. B219, 412
 *        (1983) ("K&S").  Port of sigmarNEW.f (L. Stuart 1993-97, 2012 version).
 *
 * The internally radiated cross section at one point (E_s, E_p, theta) is
 *
 *   sigma_rad = sigma_Born (1 + delta_VR) + sigma_inelastic_tail
 *               + sigma_elastic_tail + sigma_quasielastic_tail
 *
 * (or the multi-soft-photon form, K&S Eq. 39, with multi_soft_photons), with
 *  - delta_VR: vertex correction, lepton and hadron vacuum polarization and the infrared-
 *    finite soft-photon part (K&S Eq. 33), vertex_correction();
 *  - inelastic tail: hard photon emission with the hadronic final state of mass M_X^2
 *    between the pion threshold and W^2; double integral over M_X^2 and t (K&S Eq. 14),
 *    inelastic_tail(), or single integral in the peaking approximation (K&S Eq. 27),
 *    inelastic_tail_peaking();
 *  - elastic tails: M_X = M (nucleus elastic, "tail 1") or M_X = nucleon mass
 *    (quasi-elastic, "tail 2"), single integral over t (K&S Eq. 19), elastic_tail().
 * Polarized ("pol", the spin-dependent part, Delta sigma) and unpolarized ("unpol")
 * parts are computed separately.  Equation numbers are those quoted in the comments of
 * the original code.
 *
 * Notation (K&S): S = 2 k1.p1, X = 2 k2.p1, Y = Q^2, Sx = S - X, Sp = S + X, m = lepton
 * mass, M = target mass; t = momentum transfer to the hadronic system squared; the
 * auxiliary functions I, A, AA, ... of set_integration_variables() are those of the K&S
 * appendix.  These short names are kept on purpose so that the code can be compared with
 * the paper.  4-vectors are arrays [1..4] (index 0 unused), component 4 = energy, metric
 * (+,+,+,-) as in the Fortran DOT, so dot4(q,q) = Q^2.
 *
 * Fortran correspondence: SIGMAR = sigma_radiated, DELTAVR = vertex_correction, GETREADY
 * = set_kinematics, RR = radiative_kernel, SIG0 = born_cross_section, SIGRF/SIGRF_FAST =
 * inelastic_tail/inelastic_tail_peaking, SRFA/SRFP, RFA/RFP, RFPEAKA/RFPEAKP = integrands,
 * SIGRN = elastic_tail, RNA/RNP = its integrands, VARDEF = set_integration_variables.
 * COMMON blocks: /RADVARFIX2,3/ = PointKinematics, /RADVAR/ = IntegrationVariables,
 * /PRINPLOT/ = PointResults, /INFO/ = in_external_rc + slot, /TAIL/ = tail_type_.
 *
 * Faithful details: the integrands remember their last argument and value (Fortran SAVEd
 * locals) and return the stored value when called again with the same argument; this is
 * reproduced because it changes the numbers slightly.
 */
#pragma once
#include <array>
#include <string>

#include "rcslacpol/core/context.hpp"
#include "rcslacpol/models/structure_function_model.hpp"

namespace rcslacpol::rc {

/// Constants of sigmarNEW.f (internal radiative correction) [Fortran value in brackets].
namespace internal {
inline constexpr double MX2_edge = 1.0e-8;  ///< [1.D-8] the M_X^2 integrals stop this far below W^2 [GeV^2]
/// Hadronic vacuum polarization (H. Burkhardt, TASSO note 192):
/// delta_vac^had = -2 (A + B ln(1 + C Q^2)) / (alpha/pi), one parameter set per Q^2 range.
struct HadronicVacuumPolarization {
  double a, b, c;
};
inline constexpr double hadronic_vp_Q2_limit[2] = {1.0, 64.0};  ///< range boundaries [GeV^2]
inline constexpr HadronicVacuumPolarization hadronic_vp[3] = {
    {-1.345e-9, -2.302e-3, 4.091},       ///< Q^2 < 1 GeV^2 (C is a REAL*4 literal in the Fortran; double here)
    {-1.512e-3, -2.822e-3, 1.218},       ///< 1 <= Q^2 < 64 GeV^2 (C as above)
    {-1.1344e-3, -3.0680e-3, 9.9992e-1}  ///< Q^2 >= 64 GeV^2
};
}  // namespace internal

/// Kinematics and invariants fixed for one point (Fortran /RADVARFIX2/, /RADVARFIX3/).
/// Filled by the driver (beam, target, polarizations, x_cut) and by set_kinematics().
struct PointKinematics {
  // --- set by the driver ---
  std::string polarization_type = "    ";  ///< [POLTYPE] target polarization 'LONG', 'TRAN' or 'ARBI'
  std::string lepton = "    ";             ///< [LEPTON] 'ELEC' or 'MUON'
  std::string target = "   ";              ///< [TARG] 'NH3', 'ND3', 'LID', 'HE3' or 'NEU'
  double lepton_polarization = 0;  ///< [PL] degree of longitudinal lepton polarization (sign = helicity)
  double target_polarization = 0;  ///< [PN] degree of target polarization
  double x_cut = 0;                ///< [XCUT] with tails off: inelastic tail only above this x
  double target_spin_theta = 0;    ///< [TS_ALPHA] polar angle of the target spin [rad]
  double target_spin_phi = 0;      ///< [TS_BETA] azimuthal angle of the target spin [rad]
  double scattering_phi = 0;       ///< [SCAT_PHIR] azimuthal angle of the scattered lepton [rad]
  // --- the point ---
  double E_beam = 0;     ///< [E] incident lepton energy E_s [GeV]
  double E_prime = 0;    ///< [EP] scattered lepton energy E_p [GeV]
  double theta_deg = 0;  ///< [THETAD] scattering angle [deg]
  double theta_rad = 0;  ///< [THETAR] scattering angle [rad]
  // --- 4-vectors (lab frame, z = beam) ---
  double k1[5] = {};   ///< [K1] incident lepton
  double k2[5] = {};   ///< [K2] scattered lepton
  double p1[5] = {};   ///< [P1] target at rest
  double xi[5] = {};   ///< [XI] lepton polarization 4-vector (longitudinal, ~ k1/m)
  double eta[5] = {};  ///< [ETA] target polarization 4-vector
  double q[5] = {};    ///< [Q] k1 - k2
  // --- scalar products (Fortran xDOTy) ---
  double q_dot_xi = 0, q_dot_eta = 0, xi_dot_eta = 0, p1_dot_eta = 0, p1_dot_xi = 0, p1_dot_q = 0;
  double k1_dot_eta = 0, k2_dot_eta = 0, k2_dot_xi = 0;
  // --- DIS variables ---
  double Q2 = 0;         ///< [Q2] 4 E E' sin^2(theta/2) [GeV^2]
  double x_bjorken = 0;  ///< [XS] Q^2/(S - X) = Q^2/(2 M nu)
  double y_bjorken = 0;  ///< [YS] nu/E
  double W2 = 0;         ///< [W2] invariant mass squared of the final hadronic state [GeV^2]
  // --- K&S invariants ---
  double S = 0;                 ///< [S] 2 k1.p1 = 2 M E
  double X = 0;                 ///< [X] 2 k2.p1 = 2 M E'
  double Y = 0;                 ///< [Y] Q^2 (= dot4(q,q))
  double Sx = 0;                ///< [SX] S - X = 2 M nu
  double Sp = 0;                ///< [SSP] S + X
  double lambda_S = 0;          ///< [LAMBDAS] S^2 - 4 m^2 M^2
  double sqrt_lambda_S = 0;     ///< [RTLAMBDAS]
  double lambda_X = 0;          ///< [LAMBDAX] X^2 + 4 m^2 M^2 (sign typo of the original, defect B08)
  double sqrt_lambda_X = 0;     ///< [RTLAMBDAX]
  double flux_factor = 0;       ///< [NN] 2 alpha^2 / sqrt(lambda_S)
  double lambda_m = 0;          ///< [LAMBDAM] Y^2 + 4 m^2 Y
  double sqrt_lambda_m = 0;     ///< [RTLAMBDAM]
  double Y_m = 0;               ///< [YM] Y + 2 m^2
  double L_m = 0;               ///< [LM] ln((sqrt(lambda_m) + Y)/(sqrt(lambda_m) - Y)) / sqrt(lambda_m)
  double L_m_tau = 0;           ///< [LMTAU] the same with the tau mass (vacuum polarization)
  double log_Q2_over_m2 = 0;    ///< [LITLM] ln(Q^2/m^2)
  double t_r = 0;               ///< [TR] (alpha/pi)(ln(Q^2/m^2) - 1): "equivalent radiator"
  double J0 = 0;                ///< [J0] 2 (Y_m L_m - 1)
  double S_prime = 0;           ///< [SP] X + Y
  double X_prime = 0;           ///< [XP] S - Y
  double nu_max = 0;            ///< [NUMAX] W^2 - (pion threshold M_X^2): largest inelasticity
  double lambda_S_prime = 0;    ///< [LAMBDASP] S'^2 - 4 m^2 W^2
  double lambda_X_prime = 0;    ///< [LAMBDAXP] X'^2 - 4 m^2 W^2
  double sqrt_lambda_S_prime = 0, sqrt_lambda_X_prime = 0;  ///< [RTLAMBDASP, RTLAMBDAXP]
  double L_S_prime = 0, L_X_prime = 0;                      ///< [LSP, LXP] logarithms as L_m
  double lambda_Q = 0;          ///< [AZ] Sx^2 + 4 M^2 Y
  double Delta = 0;             ///< [DELTA] 2 [Y (S X - M^2 Y) - m^2 lambda_Q]
  double C1 = 0, C2 = 0, C1_hat = 0, C2_hat = 0;  ///< [C1, C2, C1HAT, C2HAT] K&S appendix
  // --- Born cross section at the point (units of the integrals, before conversion) ---
  double sigma_born = 0;        ///< [SIG0KIN] unpol + pol
  double sigma_born_unpol = 0;  ///< [SIG0KINA]
  double sigma_born_pol = 0;    ///< [SIG0KINP]
};

/// Quantities depending on the integration variables t and M_X^2 (Fortran /RADVAR/),
/// set by set_integration_variables().  Index conventions follow the Fortran:
/// I(-1:2) -> I[n+1]; A(2,6) -> A[n][k] (1-based); AA(0:2,3) -> AA[n][k] (n from 0).
struct IntegrationVariables {
  double t = 0;    ///< [T] momentum transfer to the hadronic system (integration variable)
  double MX2 = 0;  ///< [MX2] invariant mass squared of the hadronic final state (integration variable)
  double tt = 0;   ///< [TT] t + M_X^2 - M^2
  double td = 0;   ///< [TD] t - Y
  double u = 0;    ///< [U] Sx - tt
  double B_z = 0, C_z = 0, B_z_hat = 0, C_z_hat = 0;     ///< [BZ, CZ, BZHAT, CZHAT]
  double I[4] = {}, I_hat[4] = {};                      ///< [I(-1:2), IHAT(-1:2)]
  double A[3][7] = {}, A_hat[3][7] = {};                ///< [A(2,6), AHAT(2,6)] (polarized only)
  double AA[3][4] = {}, AA_hat[3][4] = {};              ///< [AA(0:2,3), AAHAT(0:2,3)]
  double t_plus = 0, t_minus = 0;                       ///< [TPOS, TNEG] t +- 2 Y_m
  double I_d = 0, A_d[7] = {}, AA_d[7] = {};            ///< [ID, AD, AAD] (X - X_hat)/td differences
  double F_IR = 0;                                      ///< [FIR] infrared-divergent combination
  double t_m = 0, Y_d = 0;                              ///< [TM, YD] t - 2 m^2, t_m - Y_m
  double A0[3] = {}, A0_hat[3] = {}, A0_d = 0;          ///< [A0, A0HAT, A0D]
  double& I_at(int n) { return I[n + 1]; }              ///< I(n), n = -1..2
  double& I_hat_at(int n) { return I_hat[n + 1]; }      ///< IHAT(n), n = -1..2
};

/// Results per kinematic point (Fortran /PRINPLOT/, filled by sigma_radiated() and the
/// target integration).  Arrays are indexed by the point number 1..499; index 500 is
/// scratch for the external-RC calls.  Cross sections in nb/(sr GeV), deltas in %.
/// "unpol" = spin-averaged sigma, "pol" = spin-dependent part.
struct PointResults {
  static constexpr int max_points = 500;                ///< [PP_NMAX]
  using Column = std::array<double, max_points + 1>;
  Column born_unpol{}, born_pol{};                      ///< [SIGA, SIGP] Born cross sections
  Column elastic_tail_unpol{}, elastic_tail_pol{};      ///< [SIGELTAIL*] elastic tail (nucleus, or proton for NH3)
  Column quasielastic_tail_unpol{}, quasielastic_tail_pol{};  ///< [SIGQTAIL*] quasi-elastic tail
  Column inelastic_tail_unpol{}, inelastic_tail_pol{};  ///< [SIGINTAIL*] inelastic tail
  Column radiated_unpol{}, radiated_pol{};              ///< [SIGRADA, SIGRADP] internally (later fully) radiated
  Column radiated_unpol_no_tails{};                     ///< [SIGRADANOTAIL] radiated, elastic tails off
  Column delta_vr{};                                    ///< [DVR] vertex + vacuum-polarization correction (fraction)
  Column delta_internal_unpol{}, delta_internal_pol{};  ///< [DELTA_I, DELTP_I] (sigma_rad/sigma_Born - 1) x 100, internal
  Column delta_external_unpol{}, delta_external_pol{};  ///< [DELTA_E, DELTP_E] the same, internal + external
  Column x{}, y{};                                      ///< [X, Y] Bjorken x and y
  Column asym_born{};                                   ///< [A0] sigma_pol/sigma_unpol, Born
  Column asym_radiated_internal{}, asym_radiated_external{};  ///< [ARAD_I, ARAD_E] radiated asymmetry
  Column ratio_born_over_radiated_internal{}, ratio_born_over_radiated_external{};  ///< [RAT1_I, RAT1_E]
  Column tail_fraction_unpol{}, tail_fraction_pol{};    ///< [RAT2, RAT3] elastic+q.e. tails / Born x 100
  Column asym_difference_internal{}, asym_difference_external{};  ///< [ADIFF_I, ADIFF_E] (A_Born - A_rad) x 100
  Column f_rc_internal{}, A_rc_internal{};              ///< [FRC_I, ARC_I] f_rc and A_Born - A_rad/f_rc (internal); cf. E143 Eq. 54
  Column f_rc_external{}, A_rc_external{};              ///< [FRC_E, ARC_E] f_rc and A_Born - A_rad/f_rc (full); cf. E143 Eq. 54
};

/// Internal radiative correction at one kinematic point (see the file header).
class InternalRC {
 public:
  /// @param ctx  shared run state (flags, constants: read and partly written)
  /// @param sf   structure-function model giving W1, W2, G1, G2 (models/)
  InternalRC(Context& ctx, models::StructureFunctionModel& sf) : ctx_(ctx), sf_model_(sf) {}

  PointKinematics point;         ///< kinematics of the current point
  IntegrationVariables iv;       ///< current integration variables (used by the integrands)
  PointResults results;          ///< per-point results table
  bool in_external_rc = false;   ///< [/INFO/ EXTERNAL] true while called from the external RC
  int slot = 0;                  ///< [/INFO/ NEXT] row of `results` written by sigma_radiated()

  /**
   * Internally radiated cross section at (E_beam_in, E_prime_in, theta_deg_in)
   * [nb/(sr GeV)] (Fortran SIGMAR).  Returns the polarized part if flags.do_polarized,
   * the unpolarized part if flags.do_unpolarized (unpolarized wins if both).  Fills row
   * `slot` of `results` (Born, tails, deltas, asymmetries).
   */
  double sigma_radiated(double E_beam_in, double E_prime_in, double theta_deg_in);

  /// delta_VR (vertex, lepton and hadronic vacuum polarization, soft photons; K&S Eq. 33)
  /// and delta_inf (its infrared part, used by the exponentiation).  Hadronic vacuum
  /// polarization: Burkhardt, TASSO note 192 parametrisation.
  void vertex_correction(double& delta_vr, double& delta_inf);
  /// Sets masses (target for `tail` 1 = nucleus, 2 = nucleon), 4-vectors and invariants.
  void set_kinematics(int tail);
  /// Radiative kernel R of K&S Eq. 12 (polarized part with the exact A.6-A.9) at the
  /// current (t, M_X^2), with the structure functions of the hadronic final state:
  /// tail 1, 2 = elastic form factors, 3 = inelastic structure functions.
  void radiative_kernel(double& R_pol, double& R_unpol, double& R_total, int tail);
  /// Born cross section with the lepton momenta scaled, k1 -> z1 k1 and k2 -> z2 k2
  /// (z1 = z2 = 1: the Born cross section of the point; peaking approximation, K&S Eq. 27).
  void born_cross_section(double MX2, double z1, double z2, double& sig, double& sig_unpol, double& sig_pol);
  /// Inelastic radiative tail: integral over M_X^2 and t (K&S Eq. 14).
  void inelastic_tail(double& sig, double& sig_unpol, double& sig_pol);
  /// Inelastic radiative tail in the peaking approximation (K&S Eq. 27): integral over M_X^2.
  void inelastic_tail_peaking(double& sig, double& sig_unpol, double& sig_pol);
  /// Elastic (tail = 1, nucleus) or quasi-elastic/proton-elastic (tail = 2) radiative tail:
  /// integral over t at M_X = M (K&S Eq. 19).
  void elastic_tail(int tail, double& sig, double& sig_unpol, double& sig_pol);
  /// Auxiliary functions of the K&S appendix at the current (t, M_X^2) (Fortran VARDEF).
  void set_integration_variables();
  /// Dilogarithm (Spence function) Li_2(x) by its series (Tsai SLAC-PUB-848 pp. 14-15);
  /// pi2 = pi^2 as set by set_kinematics().
  static double spence(double x, double pi2);
  /// Scalar product with metric (+,+,+,-) of two 1-based 4-vectors (Fortran DOT).
  static double dot4(const double* v1, const double* v2);

  // Integrands (public for the unit tests).  Each remembers its last argument and value.
  double inelastic_MX2_integrand_unpol(double MX2_value);  ///< [SRFA] outer M_X^2 integrand
  double inelastic_MX2_integrand_pol(double MX2_value);    ///< [SRFP]
  double inelastic_t_integrand_unpol(double t_value);      ///< [RFA] inner t integrand
  double inelastic_t_integrand_pol(double t_value);        ///< [RFP]
  double peaking_integrand_unpol(double MX2_value);        ///< [RFPEAKA]
  double peaking_integrand_pol(double MX2_value);          ///< [RFPEAKP]
  double elastic_t_integrand_unpol(double t_value);        ///< [RNA]
  double elastic_t_integrand_pol(double t_value);          ///< [RNP]

  Context& context() { return ctx_; }

 private:
  Context& ctx_;
  models::StructureFunctionModel& sf_model_;

  /// Last argument and value of an integrand (Fortran SAVEd MX2LAST/TLAST, LASTRESULT).
  struct LastValue {
    double last = 0.0, result = 0.0;
  };
  LastValue memo_inelastic_MX2_unpol_, memo_inelastic_MX2_pol_, memo_inelastic_t_unpol_, memo_inelastic_t_pol_,
      memo_peaking_unpol_, memo_peaking_pol_, memo_elastic_t_unpol_, memo_elastic_t_pol_;
  // Shared bodies of the unpolarized/polarized integrand pairs above (SRFA/SRFP, RFA/RFP,
  // RNA/RNP are copies of each other in the Fortran); each pair keeps its own memo.
  double inelastic_MX2_integrand(double MX2_value, LastValue& memo, bool polarized);
  double inelastic_t_integrand(double t_value, LastValue& memo, bool polarized);
  double elastic_t_integrand(double t_value, LastValue& memo, bool polarized);
  /// Limits of t allowed at M_X^2 = @p MX2 for the current point.
  void t_limits(double MX2, double& t_min, double& t_max) const;
  /// sig_unpol, sig_pol = integrals of @p f_unpol, @p f_pol over [lo, hi] (each only if its
  /// flag do_unpolarized / do_polarized is on, nothing if lo >= hi).
  template <class FUnpol, class FPol>
  void integrate_unpol_pol(FUnpol&& f_unpol, FPol&& f_pol, double lo, double hi, double& sig_unpol, double& sig_pol);
  int tail_type_ = 0;  ///< [/TAIL/ ITL] tail being integrated by elastic_tail()
  // SAVEd locals of the Fortran whose old values can be used again (kept for fidelity)
  struct {
    double W1 = 0, W2_sf = 0, G1 = 0, G2 = 0;  ///< structure functions of the last call
    char letter = '\0';                       ///< target letter of the last call
  } kernel_saved_;
  struct {
    char letter = '\0';
  } born_saved_;
  struct {  // Born cross sections at the s- and p-peak kinematics
    double sig_s = 0, sig_unpol_s = 0, sig_pol_s = 0, sig_p = 0, sig_unpol_p = 0, sig_pol_p = 0;
  } peaking_saved_unpol_, peaking_saved_pol_;
  double last_result_ = 0.0;            ///< returned if neither do_polarized nor do_unpolarized
  bool vertex_constants_set_ = false;   ///< first-call initialisation of cc1_..cc5_
  double cc1_ = 0, cc2_ = 0, cc3_ = 0, cc4_ = 0, cc5_ = 0;  ///< constants of K&S Eq. 33
};

}  // namespace rcslacpol::rc
