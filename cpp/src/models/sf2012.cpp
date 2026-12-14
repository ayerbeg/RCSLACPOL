/*
 * sf2012.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: newSFs.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file sf2012.cpp
 * @brief The 2012 model set, part 1: unpolarized and polarized structure functions of
 *        the nucleon and 3He, elastic peaks and Pauli suppression (see sf2012.hpp).
 *
 * Port of newSFs.f (2012 version, as linked by the RCSLACPOL Makefile).  Fortran
 * names are given in [brackets]; line numbers refer to the original newSFs.f.
 * The deuteron smearing and the DIS A1 fit are in sf2012_deuteron.cpp.
 */
#include "rcslacpol/models/sf2012.hpp"

#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/io/list_directed.hpp"
#include "rcslacpol/models/form_factors.hpp"
#include "rcslacpol/models/r1998.hpp"
#include "sf2012_yoni_tables.hpp"

namespace rcslacpol::models {

using constants::nucleon_mass;
using constants::nucleon_mass2;

namespace {
/// Column-major index of a Fortran array A(40,203,n), 1-based.
inline std::size_t table_index(int iq2, int iw, int j) {
  return static_cast<std::size_t>((iq2 - 1) + 40 * ((iw - 1) + 203 * (j - 1)));
}
inline bool is_one_of(int v, int a, int b, int c) { return v == a || v == b || v == c; }

// ---- building blocks written out several times in newSFs.f (same order of operations) ----
/// Bilinear interpolation in column @p col of a (Q^2 bin, W bin) table [F1F2new, G1G2new].
inline double interpolate(const std::vector<double>& t, int col, int iQ2, int iW, double w_lo, double w_hi,
                          double q_lo, double q_hi) {
  return w_lo * q_lo * t[table_index(iQ2, iW, col)] + w_hi * q_lo * t[table_index(iQ2, iW + 1, col)] +
         w_lo * q_hi * t[table_index(iQ2 + 1, iW, col)] + w_hi * q_hi * t[table_index(iQ2 + 1, iW + 1, col)];
}
/// The same in the last Q^2 bin of the table, where the upper neighbour is the DIS value @p above.
inline double interpolate_top(const std::vector<double>& t, int col, int iQ2, int iW, double w_lo, double w_hi,
                              double q_lo, double q_hi, double above) {
  return w_lo * q_lo * t[table_index(iQ2, iW, col)] + w_hi * q_lo * t[table_index(iQ2, iW + 1, col)] + q_hi * above;
}
/// Asymmetry of 3He from those of the nucleons: (P_n F1n A_n + 2 P_p F1p A_p)/(F1n + 2 F1p),
/// P_n = 0.87, P_p = -0.027 [G1G2new].
inline double he3_asymmetry(double A_n, double A_p, double F1n, double F1p) {
  return (sf2012::he3_neutron_polarization * A_n * F1n - 2.0 * sf2012::he3_proton_polarization * A_p * F1p) /
         (2.0 * F1p + F1n);
}
/// Asymmetry of the deuteron: 0.925 (F1p A_p + F1n A_n)/(F1p + F1n) [G1G2new].
inline double deuteron_asymmetry(double A_p, double A_n, double F1p, double F1n) {
  return sf2012::deuteron_polarization_factor * (F1p * A_p + F1n * A_n) / (F1p + F1n);
}
/// F1 = (1 + 4 M^2 x^2/Q^2) F2 / (2x (1 + R)) [F1F2new].
inline double F1_from_F2(double x, double Q2, double F2, double R) {
  return (4.0 * nucleon_mass * nucleon_mass * x * x / Q2 + 1.0) * F2 / 2.0 / x / (1 + R);
}
/// SFchoice 13, 16, 19: R moved by its error, away from zero [F1F2new].
inline void shift_R_by_error(int sf_choice, double& R, double dR) {
  if (is_one_of(sf_choice, 13, 16, 19)) R = (R < dR) ? R + dR : R - dR;
}
/// Elastic spin structure functions of one nucleon (or nucleus) from G_E, G_M [ELASnew].
inline double elastic_G1(double GE, double GM, double tau, double M) { return GM * (GE + tau * GM) / (M * (1.0 + tau)); }
inline double elastic_G2(double GE, double GM, double tau, double M) { return GM * (GE - GM) / (2.0 * M * (1.0 + tau)); }
}  // namespace

StructureFunctions2012::StructureFunctions2012(Context& ctx, std::string data_dir)
    : ctx_(ctx), data_dir_(std::move(data_dir)) {
  christy_bosted_ = std::make_unique<ChristyBosted09>(ChristyBosted09::Variant::Standard);
  christy_bosted_dr_ = std::make_unique<ChristyBosted09>(ChristyBosted09::Variant::DR);
  allm07_ = std::make_unique<Allm07>(data_dir_);
}

std::string StructureFunctions2012::path(const char* f) const {
  return data_dir_.empty() ? std::string(f) : data_dir_ + "/" + f;
}

// ---------------------------------------------------------------------------------
// dis_A1 [A1new] (lines 10-56): DIS A1 from the Teama/Guler/Kuhn fit or +- its error
// ---------------------------------------------------------------------------------
void StructureFunctions2012::dis_A1(double x, double Q2, char target, double& sigma_n_over_p, double& A1) {
  const int A1_model = ctx_.flags.dis_A1_model_code;
  A1 = 0.0;
  if (A1_model >= 4 && A1_model <= 6 && x > 0.0) {
    const double W2 = sf2012::nucleon_mass * sf2012::nucleon_mass + Q2 * (1.0 / x - 1.0);
    double A1_error = 0.0;
    dis_A1_fit(W2, Q2, target, sigma_n_over_p, A1, A1_error);
    if (A1_model == 5) A1 = A1 + A1_error;
    if (A1_model == 6) A1 = A1 - A1_error;
  } else {
    // defect B07: printed at every call, as in the Fortran.
    std::printf("  \n ***** ERROR:  invalid value for parameter IA1 !\n  \n");
  }
}

// ---------------------------------------------------------------------------------
// elastic_structure_functions [ELASnew] (lines 61-161): W1, W2, G1, G2 of the elastic
// peak.  tail_type 2: incoherent sum over the Z protons and N neutrons (quasi-elastic,
// or the free proton), Pauli-suppressed; the spin part uses the polarized nucleons only
// (3He: P_p = -0.028, P_n = 0.86 here).  tail_type 1: coherent nucleus (d, 3He).
// ---------------------------------------------------------------------------------
void StructureFunctions2012::elastic_structure_functions(int& form_factor_model, int pauli_model, double Q2, double E_beam, const std::string& target,
                                  int tail_type, double M, double& W1, double& W2, double& G1, double& G2) {
  double Z = 0.0, N = 0.0;
  if (target == "NH3") {
    Z = 1.0;
  } else if (target == "ND3" || target == "LID") {
    Z = 1.0;
    N = 1.0;
  } else if (target == "HE3") {
    Z = 2.0;
    N = 1.0;
  } else if (target == "NEU") {
    Z = 0.0;
    N = 1.0;
  }
  const double tau = Q2 / (4.0 * M * M);
  double suppression_W1 = 1.0, suppression_W2 = 1.0;
  if (target == "ND3") pauli_suppression(pauli_model, 2, Q2, E_beam, suppression_W1, suppression_W2);
  if (target == "LID") pauli_suppression(pauli_model, 2, Q2, E_beam, suppression_W1, suppression_W2);
  if (target == "HE3") pauli_suppression(pauli_model, 3, Q2, E_beam, suppression_W1, suppression_W2);

  if (tail_type == 2) {  // elastic proton or quasi-elastic
    form_factor_model = 22;     // defect B04: input ignored and overwritten
    NucleonFormFactors ff = nucleon_form_factors(form_factor_model, Q2);
    W1 = 2.0 * suppression_W1 * M * tau * (ff.GMp * ff.GMp * Z + ff.GMn * ff.GMn * N);
    W2 = 2.0 * suppression_W2 * M * (ff.GEp * ff.GEp * Z + ff.GEn * ff.GEn * N + tau * (ff.GMp * ff.GMp * Z + ff.GMn * ff.GMn * N)) /
         (1.0 + tau);
    form_factor_model = 21;
    ff = nucleon_form_factors(form_factor_model, Q2);
    if (target == "HE3") {  // effective nucleon polarizations in 3He (B51)
      Z = sf2012::he3_elastic_proton_polarization;
      N = sf2012::he3_elastic_neutron_polarization;
    }
    // Form factors scaled by sqrt(|P| x suppression): the sign of a negative polarization
    // is lost here (defect B52).
    const double scale_p = std::sqrt((Z < 0 ? -Z : Z) * suppression_W2);
    const double scale_n = std::sqrt((N < 0 ? -N : N) * suppression_W2);
    const double GMp = ff.GMp * scale_p, GEp = ff.GEp * scale_p;
    const double GMn = ff.GMn * scale_n, GEn = ff.GEn * scale_n;
    G1 = elastic_G1(GEp, GMp, tau, M) + elastic_G1(GEn, GMn, tau, M);
    G2 = elastic_G2(GEp, GMp, tau, M) + elastic_G2(GEn, GMn, tau, M);
  }

  if (tail_type == 1) {  // elastic nuclear (not proton)
    double GE = 0.0, GM = 0.0;
    if (target == "HE3")
      he3_form_factors(Q2, GE, GM);
    else if (target == "ND3" || target == "LID")
      deuteron_form_factors(Q2, GE, GM);
    W1 = 2.0 * M * tau * GM * GM;
    W2 = 2.0 * M * (GE * GE + tau * GM * GM) / (1.0 + tau);
    G1 = elastic_G1(GE, GM, tau, M);
    G2 = elastic_G2(GE, GM, tau, M);
  }
}

// ---------------------------------------------------------------------------------
// unpolarized_F1F2 [F1F2new] (lines 321-568): resonance region from Christy-Bosted (with
// the optional ad-hoc R table), DIS from ALLM07 + sigma_n/sigma_p + R1998, blended.
// ---------------------------------------------------------------------------------
void StructureFunctions2012::load_resonance_R_table() {
  resonance_R_table_.assign(40 * 203 * 2, 0.0);
  io::ListDirectedReader reader(path("resaR_fit_final.dat"));
  double row[4];
  for (int i = 1; i <= 3840; ++i) {
    if (!reader.read(row, 4)) throw std::runtime_error("End of file reading " + reader.path());
    const int iQ2 = static_cast<int>(row[0]), iW = static_cast<int>(row[1]);
    if (1 <= iQ2 && iQ2 <= 40 && 108 <= iW && iW <= 203) {
      resonance_R_table_[table_index(iQ2, iW, 1)] = row[2];
      resonance_R_table_[table_index(iQ2, iW, 2)] = row[3];
    }
  }
}

void StructureFunctions2012::unpolarized_F1F2(double x, double Q2, char target, double& F1, double& F2, double& sigma_n_over_p,
                                     bool suppress) {
  const int sf_choice = ctx_.flags.unpolarized_sf_choice;
  F1 = 0.0;
  F2 = 0.0;
  sigma_n_over_p = 0.0;
  if (x <= 0.0) return;
  const double nu = Q2 / (2.0 * nucleon_mass * x);
  double W2 = nucleon_mass2 + 2.0 * nucleon_mass * nu - Q2;
  if (W2 <= 0.0 || Q2 <= 0.0 || Q2 > 1.0e4) return;

  if (!resonance_R_loaded_) {
    resonance_R_loaded_ = true;
    load_resonance_R_table();
  }
  if (sf_choice < 11 || sf_choice > 19) return;  // defect B05

  double Z_nucleus, A_nucleus;
  if (target == 'P') {
    Z_nucleus = 1.0;
    A_nucleus = 1.0;
  } else if (target == 'D') {
    Z_nucleus = 1.0;
    A_nucleus = 2.0;
  } else if (target == 'N') {
    Z_nucleus = 0.0;
    A_nucleus = 1.0;
  } else if (target == '3') {
    Z_nucleus = 2.0;
    A_nucleus = 3.0;
  } else {
    return;
  }

  bool do_resonance = false, do_dis = false;
  if (Q2 < 10.0 && W2 < 9.0 && !suppress) do_resonance = true;
  if (!do_resonance || W2 > 6.0 || Q2 > 4.0) do_dis = true;

  double& R = last_R_;  // static local in the Fortran (in/out of F1F2IN09)
  double dR = 0.0;
  double F1_res = 0.0, F2_res = 0.0;

  if (do_resonance) {
    if (W2 <= cb09::w2_min && A_nucleus < 1.5) return;
    if (sf_choice < 17)
      christy_bosted_->inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1, F2, R);
    else
      christy_bosted_dr_->inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1, F2, R);
    const double dR_default = 0.1 * std::fabs(R) + 0.02;
    const double W = std::sqrt(W2);
    const int iW = static_cast<int>(W * 1.0e2 - 0.5);
    dR = dR_default;
    if (iW >= 107 && sf_choice < 14 && iW <= 202) {  // ad-hoc R table (sf_choice 11-13)
      R = 0.0;
      dR = 0.0;
      const double frac_W_hi = W * 1.0e2 - 0.5 - iW;
      const double frac_W_lo = 1.0 - frac_W_hi;
      double frac_Q2_hi = (std::log(Q2 / sf2012::R_table_Q2_origin) / std::log(10.0)) * sf2012::table_bins_per_decade;
      double frac_Q2_lo = 0.0;
      int iQ2 = 0;
      bool done = false;
      if (frac_Q2_hi >= 1.0) {
        iQ2 = static_cast<int>(frac_Q2_hi);
        frac_Q2_hi = frac_Q2_hi - iQ2;
        frac_Q2_lo = 1.0 - frac_Q2_hi;
        if (iQ2 > 39) {
          const R1998Result r = r1998(x, Q2);
          R = r.R;
          dR = r.dR;
          done = true;
        }
      } else {
        R = (frac_W_lo * resonance_R_table_[table_index(1, iW, 2)] + frac_W_hi * resonance_R_table_[table_index(1, iW + 1, 2)]) * Q2 / sf2012::R_table_Q2_first;
        dR = (frac_W_lo * resonance_R_table_[table_index(1, iW, 1)] + frac_W_hi * resonance_R_table_[table_index(1, iW + 1, 1)]) * Q2 / sf2012::R_table_Q2_first;
        dR = std::fabs(R - dR) + 0.1 * std::fabs(R) + 0.02;
        done = true;
      }
      if (!done) {
        R = interpolate(resonance_R_table_, 2, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
        dR = interpolate(resonance_R_table_, 1, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
        dR = 0.5 * std::fabs(R - dR) + 0.1 * std::fabs(R) + 0.02;
      }
    }
    // label 444
    if (R < 0.0) R = 0.0;
    if ((R < 0.02) && (R < Q2)) {  // minimum R to avoid A2(Soffer) = 0
      if (Q2 < 0.02)
        R = Q2;
      else
        R = 0.02;
    }
    shift_R_by_error(sf_choice, R, dR);
    F1 = F1_from_F2(x, Q2, F2, R);
    if (A_nucleus > 1.5) {
      double F1qe = 0.0, F2qe = 0.0;
      if (sf_choice < 17)
        christy_bosted_->quasielastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1qe, F2qe);
      else
        christy_bosted_dr_->quasielastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1qe, F2qe);
      if (F1qe > 0.0) F1 = F1 + F1qe;
      if (F2qe > 0.0) F2 = F2 + F2qe;
    }
    if (is_one_of(sf_choice, 12, 15, 18)) {
      F1 = F1 * 1.03;
      F2 = F2 * 1.03;
    }
    F1_res = F1;
    F2_res = F2;
  }

  if (do_dis) {
    const AllmResult allm = allm07_->evaluate(x, Q2, W2, 1);
    W2 = allm.W2;  // SIGMATOT_PARAM overwrites its W2 argument (flag=1)
    F2 = allm.F2;
    if (W2 <= 1.4) {
      // 1.155**0.25 and 1.40**0.25 (REAL*4 constant expressions in the Fortran).
      static const double c1155 = std::pow(1.155, 0.25);
      static const double c140 = std::pow(1.40, 0.25);
      static const double den = c140 - c1155;
      F2 = F2 * (std::pow(W2, 0.25) - c1155) / den;
      if (F2 < 0.0) F2 = 0.0;
    }
    if (is_one_of(sf_choice, 12, 15, 18)) F2 = F2 + allm.F2_error;
    if (target != 'P') {
      double x_eff = x, Q2_eff = Q2;
      if (Q2_eff < 0.4) {
        if (Q2_eff < 0.0001) return;
        Q2_eff = 0.4;
        x_eff = x * (1.0 + 0.2715 / Q2) / 1.67875;
        if (x_eff >= 1.0) return;
      }
      const double x_eff2 = x_eff * x_eff;
      const double x_eff3 = x_eff2 * x_eff;
      const double x_linear = ctx_.fixes.b26_signp_xeff ? x_eff : x;  // defect B26
      const double ratio_a = 0.979 - 1.692 * x_linear + 2.797 * x_eff2 - 4.313 * x_eff3 + 3.075 * x_eff3 * x_linear;
      const double ratio_b = (-.171) * x_eff2 + .244 * x_eff3;
      sigma_n_over_p = ratio_a * (1 + x_eff2 / Q2_eff) * std::pow(Q2_eff / 20., ratio_b);
      if (sigma_n_over_p <= 0.0) sigma_n_over_p = 0.0;
      if (sigma_n_over_p >= 1.0) sigma_n_over_p = 1.0;
      if (target == 'N') F2 = F2 * sigma_n_over_p;
      if (target == 'D') F2 = F2 * (1.0 + sigma_n_over_p);
      if (target == '3') F2 = F2 * (2.0 + sigma_n_over_p);
    }
    const R1998Result r = r1998(x, Q2);
    R = r.R;
    dR = r.dR;
    shift_R_by_error(sf_choice, R, dR);
    F1 = F1_from_F2(x, Q2, F2, R);
    if (do_resonance) {
      double blend_angle = 0.0;
      if (Q2 > 4.0) blend_angle = (Q2 - 4.0) / 6.0;
      if (W2 > 6.0) blend_angle = blend_angle + (1.0 - blend_angle) * (W2 - 6.0) / (9.0 - 6.0);
      blend_angle = blend_angle * 1.570796327;  // pi/2
      const double s = std::sin(blend_angle), c = std::cos(blend_angle);
      F1 = F1 * (s * s) + F1_res * (c * c);
      F2 = F2 * (s * s) + F2_res * (c * c);
    }
  }
}

// ---------------------------------------------------------------------------------
// dis_g1g2 [G1G2DIS] (lines 572-750): g1, g2 in DIS from A1 and the g2 model.
// g2^WW from the integral equation, solved on a log(x) grid from x_max (W = 2 GeV,
// where A2 is the boundary value) down to x (E143 tech. note 82, L. Stuart).
// ---------------------------------------------------------------------------------
void StructureFunctions2012::dis_g1g2(double x, double Q2, double theta_deg, char target, double& g1, double& g2,
                                     double& A1, double& A2, double& g1_over_F1, double& integral_at_x) {
  const Flags& flags = ctx_.flags;
  const int g2_model = flags.g2_model_code;
  constexpr double M = sf2012::nucleon_mass;
  const bool suppress = false;
  auto& integral = g2_integral_;
  double F1 = 0.0, F2 = 0.0, sigma_n_over_p = 0.0, R = 0.0, dR = 0.0;

  // W = dsqrt(M**2 + Q2*(1/x-1)) is computed in the Fortran but never used.
  int steps_per_unit_x = 20;
  if (!flags.internal_peaking || !flags.external_peaking) steps_per_unit_x = 10;
  const int n_steps = std::max(2, static_cast<int>((1.0 - x) * steps_per_unit_x));
  double x_max;
  if ((Q2 < 10.0) && (A2 != 0.0))
    x_max = Q2 / (4.0 - M * M + Q2);
  else
    x_max = 1.0;
  const double dlog_x = (std::log(x_max) - std::log(x)) / static_cast<double>(n_steps);

  int j_last = n_steps + 1;
  integral[j_last] = 0.0;
  if ((A2 != 0.0) && (x_max < 1.0)) {
    unpolarized_F1F2(x_max, Q2, target, F1, F2, sigma_n_over_p, suppress);
    const double tau = Q2 / 4.0 / (M * M) / (x_max * x_max);
    integral[j_last] = std::sqrt(tau) * F1 * A2;
  }
  double g2_bar = 0.0;
  const double gamma2_over_x2 = 4.0 * M * M / Q2;

  // g1 and g2^WW from A1 (differential equation, E143 tech. note 82, L. Stuart),
  // integration on a logarithmic grid.
  if (g2_model <= 3) {
    for (int j = n_steps; j >= 1; --j) {
      const double x_j = x * std::exp((static_cast<double>(j) - 0.5) * dlog_x);
      const double gamma2 = gamma2_over_x2 * x_j * x_j;
      const double tau = 1 / gamma2;
      unpolarized_F1F2(x_j, Q2, target, F1, F2, sigma_n_over_p, suppress);
      dis_A1(x_j, Q2, target, sigma_n_over_p, A1);
      if (g2_model == 2 || g2_model == 3) g2_twist3(x_j, Q2, target, g2_model - 1, g2_bar);
      const double dlog_x_over_1ptau = dlog_x / (1.0 + tau);
      integral[j] = (integral[j_last] * (1.0 + 0.5 * dlog_x_over_1ptau) + (g2_bar + tau * A1 * F1) * dlog_x_over_1ptau) / (1.0 - 0.5 * dlog_x_over_1ptau);
      j_last = j;
    }
  }

  const double gamma2 = gamma2_over_x2 * x * x;
  const double gamma = std::sqrt(gamma2);
  unpolarized_F1F2(x, Q2, target, F1, F2, sigma_n_over_p, suppress);
  dis_A1(x, Q2, target, sigma_n_over_p, A1);
  {
    const R1998Result r = r1998(x, Q2);  // used for DR only
    dR = r.dR;
  }
  if (x * F1 > 0.0)
    R = F2 / F1 / 2.0 / x * (1 + gamma2) - 1.0;
  else
    R = 0.0;

  double inv_F1 = 0.0;
  if (F1 > 0.0) inv_F1 = 1.0 / F1;

  if (g2_model <= 3) {
    integral_at_x = integral[1];
    if (g2_model == 2 || g2_model == 3) {
      g2_twist3(x, Q2, target, g2_model - 1, g2_bar);
      integral[1] = integral[1] + g2_bar;
    }
    g1 = (A1 * F1 + gamma2 * integral[1]) / (1.0 + gamma2);
    g2 = -g1 + integral[1];
    g1_over_F1 = g1 * inv_F1;
    A2 = gamma * inv_F1 * (g1 + g2);
  } else if (g2_model == 4) {
    g2 = 0.0;
    g1 = F1 * A1;
    A2 = gamma * inv_F1 * (g1 + g2);
    g1_over_F1 = A1;
    integral_at_x = 0.0;
  } else if (g2_model == 5) {
    A2 = 0.0;
    g1 = F1 * A1 / (1.0 + gamma2);
    g2 = -g1;
    g1_over_F1 = g1 * inv_F1;
    integral_at_x = 0.0;
  } else if (g2_model == 6) {
    // defect B03: the Fortran multiplies the angle TH by 25.0 instead of RADCON.
    const double arg = ctx_.fixes.b03_ipol6_angle ? theta_deg * constants::deg_to_rad / 2.0 : theta_deg * 25.0 / 2.0;
    const double s = std::sin(arg);
    const double sin2_half_theta = s * s;
    const double tan2_half_theta = sin2_half_theta / (1.0 - sin2_half_theta);
    const double Q = std::sqrt(Q2);
    const double nu = Q2 / (2.0 * M * x);
    const double E_beam = 0.5 * (nu + std::sqrt(nu * nu + Q2 / sin2_half_theta));
    const double E_prime = E_beam - nu;
    const double epsilon = 1.0 / (1.0 + 2.0 * tan2_half_theta * (1.0 + nu * nu / Q2));
    const double eta = epsilon * Q / (E_beam - E_prime * epsilon);
    const double zeta = eta * (1.0 + epsilon) / (2.0 * epsilon);
    g1 = F1 * A1 * (1.0 + gamma * zeta) / (1.0 + gamma2);
    g2 = F1 * A1 * (zeta / gamma - 1.0) / (1.0 + gamma2);
    g1_over_F1 = g1 * inv_F1;
    A2 = gamma * inv_F1 * (g1 + g2);
    integral_at_x = 0.0;
  } else if (g2_model == 7) {
    A2 = std::sqrt(0.5 * (A1 + 1.0) * R);  // Soffer limit
    g1_over_F1 = 1.0 / (1.0 + gamma2) * (A1 + gamma * A2);
    g1 = g1_over_F1 * F1;
    g2 = F1 / (1.0 + gamma2) * (A2 / gamma - A1);
    integral_at_x = g1 + g2;
  } else {
    A1 = 0.0;
    A2 = 0.0;
    g1 = 0.0;
    g2 = 0.0;
    g1_over_F1 = 0.0;
    integral_at_x = 0.0;
  }
  // At low Q2 < 0.5 A2 can get too big. Constrain.
  const double A2_limit = std::sqrt(R + dR);
  if (std::fabs(A2) > A2_limit) {
    if (A2 > A2_limit) A2 = A2_limit;
    if (A2 < -A2_limit) A2 = -A2_limit;
    g1 = F1 * (A1 + gamma * A2) / (1.0 + gamma2);
    g2 = F1 * (A2 / gamma - A1) / (1.0 + gamma2);
    g1_over_F1 = g1 * inv_F1;
    integral_at_x = g2 + g1;
  }
}

// ---------------------------------------------------------------------------------
// polarized_g1g2 [G1G2new] (lines 754-1056): resonance-region A1, A2 tables on a
// (log Q2, W) grid, DIS above W = 2.035 GeV, linear blending in 2.005 < W < 2.035 GeV.
// ---------------------------------------------------------------------------------
void StructureFunctions2012::load_resonance_asymmetry_tables() {
  for (auto* row : {&res_A1p_table_, &res_A1n_table_, &res_A2p_table_, &res_A2n_table_}) row->assign(40 * 203 * 3, 0.0);
  io::ListDirectedReader r77(path("resa1p_fit_final.dat")), r78(path("resa1n_fit_final.dat")),
      r79(path("resa2p_fit_final.dat")), r80(path("resa2n_fit_final.dat"));
  io::ListDirectedReader* readers[4] = {&r77, &r78, &r79, &r80};
  std::vector<double>* tables[4] = {&res_A1p_table_, &res_A1n_table_, &res_A2p_table_, &res_A2n_table_};
  double row[5];
  for (int i = 1; i <= 3840; ++i) {
    for (int k = 0; k < 4; ++k) {
      if (!readers[k]->read(row, 5)) throw std::runtime_error("End of file reading " + readers[k]->path());
      const int iQ2 = static_cast<int>(row[0]), iW = static_cast<int>(row[1]);
      if (1 <= iQ2 && iQ2 <= 40 && 108 <= iW && iW <= 203)
        for (int j = 1; j <= 3; ++j) (*tables[k])[table_index(iQ2, iW, j)] = row[1 + j];
    }
  }
  for (int i = 1; i <= 40; ++i)
    for (int j = 1; j <= 3; ++j) {
      res_A1p_table_[table_index(i, 107, j)] = 1.0;
      res_A1n_table_[table_index(i, 107, j)] = 1.0;
      res_A2p_table_[table_index(i, 107, j)] = 0.0;
      res_A2n_table_[table_index(i, 107, j)] = 0.0;
    }
}

void StructureFunctions2012::polarized_g1g2(double x, double Q2, double theta_deg, char target, double& g1, double& g2,
                                     double& A1, double& A2) {
  constexpr double M = sf2012::nucleon_mass;
  const char proton = 'P', neutron = 'N';
  const bool suppress = false;
  double& A1p = last_A1p_;
  double& A2p = last_A2p_;
  double& A1n = last_A1n_;
  double& A2n = last_A2n_;
  double F2 = 0, F1p = 0, F1n = 0, dummy = 0, g1_over_F1 = 0;

  ctx_.flags.polarized_resonance_code = 1;  // "I dont know why I have to say this here explicitely"
  const int asym_choice = ctx_.flags.resonance_asymmetry_choice;
  A1 = 0.0;
  A2 = 0.0;
  g1 = 0.0;
  g2 = 0.0;
  if (asym_choice < 11) return;  // defect B06
  int column_A1, column_A2;
  if (asym_choice < 14) {
    column_A1 = 14 - asym_choice;
    column_A2 = 3;
  } else if (asym_choice <= 15) {
    column_A1 = 3;
    column_A2 = 16 - asym_choice;
  } else {
    return;
  }
  if (!resonance_asym_loaded_ && ctx_.flags.polarized_resonance_code == 1) {
    resonance_asym_loaded_ = true;
    load_resonance_asymmetry_tables();
  }

  const double W2 = M * M + Q2 * (1.0 / x - 1.0);
  const double W = std::sqrt(W2);
  const int iW = static_cast<int>(W * 1.0e2 - 0.5);
  if (iW < 107) {
    A1 = 1.0;
    return;
  }
  const double frac_W_hi = W * 1.0e2 - 0.5 - iW;
  const double frac_W_lo = 1.0 - frac_W_hi;
  double frac_Q2_hi = (std::log(Q2 / sf2012::asym_table_Q2_min) / std::log(10.0)) * sf2012::table_bins_per_decade;
  double frac_Q2_lo;
  int iQ2;
  const bool below_Q2_grid = (frac_Q2_hi < 0.0);
  if (below_Q2_grid) {
    iQ2 = 1;
    frac_Q2_hi = 0.0;
    frac_Q2_lo = 1.0;
  } else {
    iQ2 = static_cast<int>(frac_Q2_hi + 1);
    frac_Q2_hi = frac_Q2_hi - (iQ2 - 1.0);
    frac_Q2_lo = 1.0 - frac_Q2_hi;
  }
  if (iQ2 > 40) {
    dis_g1g2(x, Q2, theta_deg, target, g1, g2, A1, A2, g1_over_F1, dummy);
    return;
  }

  // Transition region W > 2.005 GeV: DIS values at the same kinematics.
  if (iW > 199) {
    const int iW_edge = 199;
    const double w_lo = 0.5, w_hi = 0.5;
    double A2p_edge, A2n_edge;
    if (iQ2 > 39) {
      A2 = 0.0;
      A2p_edge = interpolate_top(res_A2p_table_, column_A2, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi, A2);
      A2n_edge = interpolate_top(res_A2n_table_, column_A2, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi, A2);
    } else {
      A2p_edge = interpolate(res_A2p_table_, column_A2, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi);
      A2n_edge = interpolate(res_A2n_table_, column_A2, iQ2, iW_edge, w_lo, w_hi, frac_Q2_lo, frac_Q2_hi);
      if (below_Q2_grid) {
        A2p_edge = A2p_edge * std::sqrt(Q2 / sf2012::asym_table_Q2_min);
        A2n_edge = A2n_edge * std::sqrt(Q2 / sf2012::asym_table_Q2_min);
      }
    }
    const double x_max = Q2 / (4.0 - M * M + Q2);  // limit of W = 2
    unpolarized_F1F2(x_max, Q2, proton, F1p, F2, dummy, suppress);
    unpolarized_F1F2(x_max, Q2, neutron, F1n, F2, dummy, suppress);
    if (target == 'P')
      A2 = A2p_edge;
    else if (target == 'N')
      A2 = A2n_edge;
    else if (target == '3')
      A2 = he3_asymmetry(A2n_edge, A2p_edge, F1n, F1p);
    else
      A2 = deuteron_asymmetry(A2p_edge, A2n_edge, F1p, F1n);
    A2p = A2p_edge;
    A2n = A2n_edge;
    // A2 at W=2 is the boundary condition of the g2^WW integral in dis_g1g2
    dis_g1g2(x, Q2, theta_deg, proton, g1, g2, A1p, A2p, g1_over_F1, dummy);
    dis_g1g2(x, Q2, theta_deg, neutron, g1, g2, A1n, A2n, g1_over_F1, dummy);
  }

  unpolarized_F1F2(x, Q2, proton, F1p, F2, dummy, suppress);
  unpolarized_F1F2(x, Q2, neutron, F1n, F2, dummy, suppress);

  if (iW > 202) {  // pure DIS
    if (target == 'P') {
      A2 = A2p;
      A1 = A1p;
    } else if (target == 'N') {
      A2 = A2n;
      A1 = A1n;
    } else if (target == '3') {
      A2 = he3_asymmetry(A2n, A2p, F1n, F1p);
      A1 = he3_asymmetry(A1n, A1p, F1n, F1p);
    } else {
      A2 = deuteron_asymmetry(A2p, A2n, F1p, F1n);
      A1 = deuteron_asymmetry(A1p, A1n, F1p, F1n);
    }
    g1g2_from_asymmetries(x, Q2, target, A1, A2, g1, g2);
    return;
  }

  double A1p_res, A2p_res, A1n_res, A2n_res;
  A2 = 0.0;
  if (iQ2 > 39) {
    dis_g1g2(x, Q2, theta_deg, proton, g1, g2, A1, A2, g1_over_F1, dummy);
    A1p_res = interpolate_top(res_A1p_table_, column_A1, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A1);
    A2p_res = interpolate_top(res_A2p_table_, column_A2, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A2);
    A2 = 0.0;
    dis_g1g2(x, Q2, theta_deg, neutron, g1, g2, A1, A2, g1_over_F1, dummy);
    A1n_res = interpolate_top(res_A1n_table_, column_A1, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A1);
    A2n_res = interpolate_top(res_A2n_table_, column_A2, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi, A2);
  } else {
    A1p_res = interpolate(res_A1p_table_, column_A1, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
    A2p_res = interpolate(res_A2p_table_, column_A2, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
    A1n_res = interpolate(res_A1n_table_, column_A1, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
    A2n_res = interpolate(res_A2n_table_, column_A2, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
  }
  if (below_Q2_grid) {
    A2p_res = A2p_res * std::sqrt(Q2 / sf2012::asym_table_Q2_min);
    if (ctx_.fixes.b02_a2n_lowq2_scaling)
      A2n_res = A2n_res * std::sqrt(Q2 / sf2012::asym_table_Q2_min);
    else
      A2p_res = A2p_res * std::sqrt(Q2 / sf2012::asym_table_Q2_min);  // defect B02
  }

  if (iW > 199) {  // linear blending RR -> DIS over 2.005 < W < 2.035
    double w_hi = (W - 2.005) / 0.030;
    if (w_hi > 1.0) w_hi = 1.0;
    if (w_hi < 0.0) w_hi = 0.0;
    const double w_lo = 1.0 - w_hi;
    A1p = w_lo * A1p_res + w_hi * A1p;
    A1n = w_lo * A1n_res + w_hi * A1n;
    A2p = w_lo * A2p_res + w_hi * A2p;
    A2n = w_lo * A2n_res + w_hi * A2n;
  } else {
    A1p = A1p_res;
    A1n = A1n_res;
    A2p = A2p_res;
    A2n = A2n_res;
  }

  if (target == 'P') {
    A2 = A2p;
    A1 = A1p;
  } else if (target == 'N') {
    A2 = A2n;
    A1 = A1n;
  } else if (target == '3') {
    if (ctx_.fixes.b18_he3_rr_weighting) {
      // A(3He) = (P_n F1n A_n + 2 P_p F1p A_p) / (F1n + 2 F1p), P_n = 0.87, P_p = -0.027.
      // Below the pion threshold F1p = F1n = 0 (then g1 = g2 = 0 whatever A1, A2): avoid 0/0.
      const double weight_sum = 2.0 * F1p + F1n;
      if (weight_sum > 0.0) {
        A2 = he3_asymmetry(A2n, A2p, F1n, F1p);
        A1 = he3_asymmetry(A1n, A1p, F1n, F1p);
      } else {
        A2 = 0.0;
        A1 = 0.0;
      }
    } else {  // defect B18: `dummy` = sigma_n/sigma_p of the last unpolarized_F1F2('N')
              // call (0 in the resonance region) instead of F1n/F1p
      A2 = (sf2012::he3_neutron_polarization * A2n * dummy - 2.0 * sf2012::he3_proton_polarization * A2p) / (2.0 + dummy);
      A1 = (sf2012::he3_neutron_polarization * A1n * dummy - 2.0 * sf2012::he3_proton_polarization * A1p) / (2.0 + dummy);
    }
  } else {
    A2 = deuteron_asymmetry(A2p, A2n, F1p, F1n);
    A1 = deuteron_asymmetry(A1p, A1n, F1p, F1n);
  }
  g1g2_from_asymmetries(x, Q2, target, A1, A2, g1, g2);
}

void StructureFunctions2012::g1g2_from_asymmetries(double x, double Q2, char target, double A1, double A2, double& g1,
                                                   double& g2) {
  const double nu = Q2 / (2.0 * sf2012::nucleon_mass * x);
  const double gamma2 = Q2 / (nu * nu);
  const double gamma = std::sqrt(gamma2);
  const double one_plus_gamma2 = 1.0 + gamma2;
  double F1 = 0, F2 = 0, dummy = 0;
  unpolarized_F1F2(x, Q2, target, F1, F2, dummy, false);
  g1 = F1 * (A1 + gamma * A2) / one_plus_gamma2;
  g2 = F1 * (A2 / gamma - A1) / one_plus_gamma2;
}

// ---------------------------------------------------------------------------------
// g2_twist3 [G2TW3new] (lines 1061-1093): twist-3 part of g2 (fits to E155x data)
// ---------------------------------------------------------------------------------
void StructureFunctions2012::g2_twist3(double x, double Q2, char target, int variant, double& g2_bar) {
  if (variant <= 2) {  // fits to E155x data
    if (target == 'P') g2_bar = 0.137 * std::log(4.582 * x) * fc::ipow<3>(1.0 - x);
    if (target == 'D') g2_bar = 0.0943 * std::log(6.827 * x) * fc::ipow<3>(1.0 - x);
    if (target == 'N' || target == '3')
      g2_bar = 0.0943 * std::log(6.827 * x) * fc::ipow<3>(1.0 - x) - 0.137 * std::log(4.582 * x) * fc::ipow<3>(1.0 - x);
    if (variant == 2) g2_bar = g2_bar * std::sqrt(3.0 / Q2);
  } else if (variant == 3) {
    if (target == 'P')
      g2_bar = fc::ipow<3>(1.0 - x) * std::pow(x, 1.037) * (-0.682 + 3.510 * x - 4.089 * (x * x));
    if (target == 'D')
      g2_bar = fc::ipow<3>(1.0 - x) * std::pow(x, 2.779) * (-21.726 + 88.233 * x - 82.085 * (x * x));
  }
}

// ---------------------------------------------------------------------------------
// inelastic_structure_functions [INELnew] (lines 1097-1170): the K&S W1, W2, G1, G2
// from F1, F2 (unpolarized_F1F2 or the deuteron smearing) and g1, g2 (polarized_g1g2).
// ---------------------------------------------------------------------------------
void StructureFunctions2012::inelastic_structure_functions(double E_beam, double E_prime, double theta_deg, char target, double& W1, double& W2, double& G1,
                                  double& G2) {
  const Flags& flags = ctx_.flags;
  W1 = 0.0;
  W2 = 0.0;
  G1 = 0.0;
  G2 = 0.0;
  const double s = std::sin(theta_deg * constants::deg_to_rad / 2.0);
  const double sin2_half_theta = s * s;
  const double Q2 = 4.0 * E_beam * E_prime * sin2_half_theta;
  const double nu = E_beam - E_prime;
  const double x = Q2 / (2.0 * nucleon_mass * nu);
  const double W_squared = nucleon_mass2 + 2.0 * nucleon_mass * nu - Q2;
  if (W_squared < 1.15 && target == 'P') return;

  double F1 = 0, F2 = 0, sigma_n_over_p = 0, g1 = 0, g2 = 0, A1 = 0, A2 = 0;
  bool have_deuteron = false;
  if (!(flags.do_polarized && !flags.do_unpolarized)) {
    suppress_resonances_ = false;
    if (flags.suppress_resonances) suppress_resonances_ = true;
    if (target != 'D') {
      unpolarized_F1F2(x, Q2, target, F1, F2, sigma_n_over_p, suppress_resonances_);
    } else {
      deuteron_structure_functions(x, Q2, 2, F1, F2, sigma_n_over_p, g1, g2, A1, A2, suppress_resonances_);
      have_deuteron = true;
    }
    W1 = F1 / nucleon_mass;
    W2 = F2 / nu;
  }
  if (flags.do_polarized) {
    if (target != 'D')
      polarized_g1g2(x, Q2, theta_deg, target, g1, g2, A1, A2);
    else if (!have_deuteron)  // the Fortran calls DSFs again with identical arguments;
      deuteron_structure_functions(x, Q2, 2, F1, F2, sigma_n_over_p, g1, g2, A1, A2, suppress_resonances_);  // DSFs is pure
    G1 = g1 / (nucleon_mass * nucleon_mass * nu);
    G2 = g2 / (nucleon_mass * nu * nu);
  }
}

// ---------------------------------------------------------------------------------
// pauli_suppression [PAULI_SUPPnew] (lines 1234-1296)
// ---------------------------------------------------------------------------------
void StructureFunctions2012::pauli_suppression(int pauli_model, int A, double Q2, double E_beam, double& suppression_W1, double& suppression_W2) {
  const double k_fermi = ctx_.run_constants.fermi_momentum;
  suppression_W1 = 1.0;
  suppression_W2 = 1.0;
  if (pauli_model == 1) {  // Stein
    double form_factor = 0.0;
    if (A == 2 && Q2 <= 8.) {
      const double q_fm = std::sqrt(Q2 / (sf2012::stein_hbarc * sf2012::stein_hbarc));
      form_factor = 1.58 / q_fm * (std::atan(q_fm / 0.93) - 2.0 * std::atan(q_fm / 3.19) + std::atan(q_fm / 5.45));
      if (form_factor <= 0.) form_factor = 0.0;
    }
    if (A == 3) {
      double GE, GM;
      he3_form_factors(Q2, GE, GM);
      const double tau = Q2 / (4.0 * (constants::he3_mass * constants::he3_mass));
      const double W1 = tau * (GM * GM);
      const double W2 = (GE * GE + W1) / (1.0 + tau);
      form_factor = std::sqrt(W2) / 2.0;  // iZ of 3He
    }
    suppression_W2 = (1.0 - form_factor * form_factor);
  } else if (pauli_model == 2) {  // Tsai, RMP 46, 816 (1974) eq. B54
    const double tau = Q2 / (4.0 * (nucleon_mass * nucleon_mass));
    const double q = std::sqrt(Q2 * tau + Q2);
    if (q < 2.0 * k_fermi) {
      const double q_over_kf = q / k_fermi;
      suppression_W2 = 3.0 * q * (1.0 - 0.08333 * (q_over_kf * q_over_kf)) / (4.0 * k_fermi);
      suppression_W1 = suppression_W2;
    }
  } else if (pauli_model == 3) {  // De Forest and Walecka, Adv. Phys. 15, 1 (1966)
    const double q = std::sqrt(Q2) / k_fermi;
    if (q < 2.0) {
      suppression_W2 = 0.75 * q - q * q * q / 16.0;
      suppression_W1 = suppression_W2;
    }
  } else if (pauli_model == 4) {  // Van Orden
    double suppression = 0.0;
    van_orden_suppression(Q2, E_beam, suppression);
    suppression_W2 = suppression;
    suppression_W1 = suppression_W2;
  }
}

// ---------------------------------------------------------------------------------
// van_orden_suppression [Q_E_VANORDENnew] + van_orden_init [ENTRY
// Q_E_VANORDEN_INITnew] (lines 1300-1441): Fermi-gas quasi-elastic response integrated
// over the energy transfer omega and divided by the free elastic cross section.
// Internal units MeV.
// ---------------------------------------------------------------------------------
void StructureFunctions2012::van_orden_init(double Z_in, double A_in, double k_fermi_GeV, int option) {
  VanOrden& vo = van_orden_;
  vo.Z = Z_in;
  vo.A = A_in;
  vo.k_fermi = 1000.0 * k_fermi_GeV;
  vo.k_fermi3 = fc::ipow<3>(vo.k_fermi);
  vo.option = option;
  vo.alpha_over_pi = constants::alpha / constants::pi;
  vo.target_mass_MeV = vo.A * sf2012::amu_MeV;
  vo.factor = 4.0 * constants::pi / vo.target_mass_MeV * 1.0e33;
  vo.N = vo.A - vo.Z;
  const double proton_mass_MeV = nucleon_mass * 1000.0;
  vo.proton_mass2 = proton_mass_MeV * proton_mass_MeV;
  vo.target_mass_ZN_MeV = sf2012::amu_MeV * (vo.Z + vo.N);
  vo.E_fermi = std::sqrt(vo.k_fermi * vo.k_fermi + vo.proton_mass2);
  vo.target_mass_over_4pi = vo.target_mass_ZN_MeV / 4.0 / constants::pi;
}

void StructureFunctions2012::van_orden_suppression(double Q2_elastic_GeV2, double E_beam_GeV, double& suppression) {
  VanOrden& vo = van_orden_;
  constexpr double mu_p2 = sf2012::van_orden_mu_p2, mu_n2 = sf2012::van_orden_mu_n2;
  constexpr double binding_energy = 1.0, omega_step = 2.0;  // [MeV]
  // squared dipole form factor G_D^2 = (1 + Q^2/0.855^2)^-4, Q^2 in MeV^2
  auto dipole2 = [](double Q2_MeV2) {
    const double d = 1.0 + Q2_MeV2 / (sf2012::van_orden_dipole_MeV * sf2012::van_orden_dipole_MeV);
    return 1.0 / fc::ipow<4>(d);
  };
  double E_beam_MeV = 1000.0 * E_beam_GeV;
  const double Q2_elastic = 1.0e6 * Q2_elastic_GeV2;
  const double proton_mass_MeV = nucleon_mass * 1000.0;
  const double proton_mass2 = vo.proton_mass2, k_fermi = vo.k_fermi, k_fermi3 = vo.k_fermi3, E_fermi = vo.E_fermi, Z = vo.Z, N = vo.N;
  double integral = 0.0;

  if (vo.option == 1) {
    double E_prime_elastic;
    for (;;) {
      E_prime_elastic = E_beam_MeV - Q2_elastic / (2.0 * proton_mass_MeV);
      if (E_prime_elastic > 0) break;
      E_beam_MeV = E_beam_MeV + 5.0;
    }
    vo.sin2_half_theta = Q2_elastic / (4.0 * E_beam_MeV * E_prime_elastic);
    const double theta = 2.0 * std::asin(std::sqrt(vo.sin2_half_theta));
    const double c = std::cos(theta / 2.0);
    const double mott = constants::alpha * constants::alpha * (c * c) / 4.0 / vo.sin2_half_theta / vo.sin2_half_theta * constants::hbarc2 * 1.0e-24;
    vo.mott_factor = mott / (E_beam_MeV * E_beam_MeV);
    const double t = std::tan(theta / 2.0);
    vo.tan2_half_theta = t * t;
    const double q_elastic = std::sqrt(Q2_elastic * Q2_elastic / (4.0 * proton_mass2) + Q2_elastic);
    if (q_elastic > 2.0 * k_fermi) {
      suppression = 1.0;
      return;
    }
    vo.omega_min = std::max(E_beam_MeV - (E_prime_elastic + 2.0 * k_fermi), 2.0);
    vo.omega_max = std::max(E_beam_MeV - (E_prime_elastic - 2.0 * k_fermi), 0.0);
  }
  vo.R_L = 0.0;
  vo.R_T = 0.0;
  double ratio = 1.0;
  double omega = vo.omega_min;
  const int i_first = static_cast<int>(vo.omega_min / omega_step);
  const int i_last = static_cast<int>(vo.omega_max / omega_step);
  double& Q2 = vo.Q2;
  for (int i = i_first; i <= i_last; ++i) {
    const double omega_bar = omega - binding_energy;
    if (!(omega_bar <= 0.)) {
      if (vo.option == 1) Q2 = 4.0 * E_beam_MeV * (E_beam_MeV - omega) * vo.sin2_half_theta;
      const double omega2 = omega * omega;
      const double q_vec2 = Q2 + omega2;
      const double q_vec = std::sqrt(q_vec2);
      const double Q2_bar = q_vec2 - omega_bar * omega_bar;
      const double E_min = std::sqrt(q_vec2 * proton_mass2 / Q2_bar + q_vec2 / 4.0) - omega_bar / 2.0;
      if (E_fermi < E_min) {  // GO TO 18
        omega = omega + omega_step;
        continue;
      }
      ratio = Q2 / (Q2 + omega2);
      const double G_dipole2 = dipole2(Q2);
      const double tau_p = Q2 / (4.0 * proton_mass2);
      const double one_plus_tau_p = 1.0 + tau_p;
      const double T1 = G_dipole2 * Q2 / 2.0 * (mu_p2 + N / Z * mu_n2);
      const double T2 = 2.0 * proton_mass2 * G_dipole2 * ((1.0 + mu_p2 * tau_p) / one_plus_tau_p + N / Z * (0.0 + mu_n2 * tau_p) / one_plus_tau_p);
      const double E_max = E_fermi - omega_bar;
      double E_low = E_min;
      if (E_max > E_min) E_low = E_max;
      vo.R_L = (.75 * Z / (k_fermi3 * q_vec)) *
              (T2 * ((fc::ipow<3>(E_fermi) - fc::ipow<3>(E_low)) / 3.0 + omega * (E_fermi * E_fermi - E_low * E_low) / 2.0 + omega2 * (E_fermi - E_low) / 4.0) / proton_mass2 -
               q_vec2 * T1 * (E_fermi - E_low) / Q2);
      vo.R_T = (.75 * Z / (k_fermi3 * q_vec)) *
              (2.0 * T1 * (E_fermi - E_low) + T2 * (Q2_bar * (fc::ipow<3>(E_fermi) - fc::ipow<3>(E_low)) / (3.0 * q_vec2) +
                                            Q2_bar * omega_bar * (E_fermi * E_fermi - E_low * E_low) / (2.0 * q_vec2) -
                                            (Q2_bar * Q2_bar / (4.0 * q_vec2) + proton_mass2) * (E_fermi - E_low)) /
                                           proton_mass2);
    }
    // label 15
    const double S_L = vo.R_L * vo.target_mass_over_4pi;
    const double S_T = vo.R_T * vo.target_mass_over_4pi;
    const double response = ratio * ratio * S_L + (0.5 * ratio + vo.tan2_half_theta) * S_T;
    const double sigma = vo.factor * vo.mott_factor * response;
    if (!(S_L == 0 && S_T == 0.)) {
      if (vo.option == 1) integral = integral + sigma * omega_step;
    }
    omega = omega + omega_step;  // label 18
  }
  const double G_dipole2 = dipole2(Q2_elastic);
  const double tau_p = Q2_elastic / (4.0 * proton_mass2);
  const double one_plus_tau_p = 1.0 + tau_p;
  const double sigma_elastic = vo.mott_factor * G_dipole2 * 1.0e33 *
                       (Z * ((1.0 + mu_p2 * tau_p) / one_plus_tau_p + 2.0 * vo.tan2_half_theta * mu_p2 * tau_p) +
                        N * ((0.0 + mu_n2 * tau_p) / one_plus_tau_p + 2.0 * vo.tan2_half_theta * mu_n2 * tau_p));
  suppression = integral / sigma_elastic;
}

}  // namespace rcslacpol::models
