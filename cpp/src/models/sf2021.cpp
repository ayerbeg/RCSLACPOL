/*
 * sf2021.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: newSFs.f (version of 1/19/2026: F1F2new, A1new), sek_2021.f
 *                  (S. E. Kuhn; received 2026-12-22), with the fixes of defects B55, B56
 *                  agreed with S. Kuhn (fortran/, 2021 build)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file sf2021.cpp
 * @brief The 2021 model set (see sf2021.hpp).  Fortran names in [brackets]; "lines"
 *        refer to fortran/src/newSFs.f and sek_2021.f (2021 build).
 */
#include "rcslacpol/models/sf2021.hpp"

#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/io/list_directed.hpp"
#include "rcslacpol/models/christy21.hpp"
#include "rcslacpol/models/r1998.hpp"
#include "sf2012_helpers.hpp"

namespace rcslacpol::models {

using constants::nucleon_mass;
using constants::nucleon_mass2;
using namespace sf_detail;

namespace {
/// SFchoice 13, 16, 19, 22, 25: R moved by its error, away from zero [F1F2new 2021].
inline void shift_R_by_error_2021(int sf_choice, double& R, double dR) {
  if (sf_choice == 13 || sf_choice == 16 || sf_choice == 19 || sf_choice == 22 || sf_choice == 25) {
    if (R < dR)
      R = R + dR;
    else
      R = R - dR;
  }
}
/// SFchoice 12, 15, 18, 21, 24: the "+ error" variants [F1F2new 2021].
inline bool is_plus_error_choice(int sf_choice) {
  return sf_choice == 12 || sf_choice == 15 || sf_choice == 18 || sf_choice == 21 || sf_choice == 24;
}
}  // namespace

StructureFunctions2021::StructureFunctions2021(Context& ctx, std::string data_dir, Options2021 options)
    : StructureFunctions2012(ctx, std::move(data_dir)), options_(options) {
  // G1G2new of the 2021 file scales A2p and A2n once each below the table grid (B02 fixed).
  ctx_.fixes.b02_a2n_lowq2_scaling = true;
}

StructureFunctions2021::~StructureFunctions2021() = default;

bool StructureFunctions2021::old_resonance_fits_usable(int sf_choice, double Q2) const {
  if (options_.old_fits_above_Q2_limit == OldFitsAboveQ2Limit::Unprotected) return true;
  // fortran/src/newSFs.f: IF(SFChoice.LE.19 .AND. Q2.GE.11.0D0) DORES = .FALSE.  (B55)
  return !(sf_choice <= 19 && Q2 >= options_.old_fits_Q2_limit);
}

// ---------------------------------------------------------------------------------
// unpolarized_F1F2 [F1F2new 2021] (lines 329-745)
// ---------------------------------------------------------------------------------
void StructureFunctions2021::unpolarized_F1F2(double x, double Q2, char target, double& F1, double& F2,
                                              double& sigma_n_over_p, bool suppress) {
  const int sf_choice = ctx_.flags.unpolarized_sf_choice;
  constexpr double pival = sf2021::F1F2new_pi;
  constexpr double alpha = constants::alpha;
  F1 = 0.0;
  F2 = 0.0;
  sigma_n_over_p = 0.0;
  if (x <= 0.0) return;
  const double nu = Q2 / (2.0 * nucleon_mass * x);
  double W2 = nucleon_mass2 + 2.0 * nucleon_mass * nu - Q2;
  if (W2 <= 0.0 || Q2 <= 0.0 || Q2 > sf2021::Q2_max) return;

  if (!resonance_R_loaded_) {
    resonance_R_loaded_ = true;
    load_resonance_R_table();
  }
  bool blend_old_new = false;
  if (sf_choice < 10 || sf_choice > 25) return;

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
  if (std::fabs(A_nucleus - 1.0) > 1.0e-5 && sf_choice > 19) return;  // latest models only for p and n

  double q2lo, q2hi, w2lo, w2hi;
  if (sf_choice > 22) {
    q2lo = 16.0;
    q2hi = 32.0;
    w2lo = 16.0;
    w2hi = 32.0;
  } else {
    q2lo = 8.0;
    q2hi = 12.0;
    w2lo = 6.0;
    w2hi = 10.0;
  }
  bool do_resonance = false, do_dis = false;
  if (Q2 < q2hi && W2 < w2hi && !suppress) do_resonance = true;
  if (!old_resonance_fits_usable(sf_choice, Q2)) do_resonance = false;  // B55
  if (!do_resonance || W2 > w2lo || Q2 > q2lo) do_dis = true;

  double& R = last_R_;  // static local in the Fortran (in/out of F1F2IN09)
  double dR = 0.0;
  double F1_res = 0.0, F2_res = 0.0;

  if (do_resonance) {
    const double W = std::sqrt(W2);
    if (W2 <= cb09::w2_min && A_nucleus < 1.5) return;
    double frac_old = 0.0, frac_new = 0.0, R_new = 0.0;
    if (sf_choice > 22) {  // Christy et al. 2021 (SF21)
      const Christy21SF s = sf21(W2, Q2);
      const double FL = (Z_nucleus >= 0.99) ? s.FLp : s.FLn;
      F1 = (Z_nucleus >= 0.99) ? s.F1p : s.F1n;
      F2 = (Z_nucleus >= 0.99) ? s.F2p : s.F2n;
      if ((F1 * x) > 0.0)
        R = FL / (2.0 * F1 * x);
      else
        R = 0.0;
      dR = 0.1 * std::fabs(R) + 0.02;
      // goto 444
    } else {
      double Q2_old, Q2_new;  // low-Q^2 window where the 2014 fit is blended with 2009
      if (W2 <= 4.0) {
        Q2_old = 0.08 * (W2 - 2.0);
        Q2_new = 0.08 * W2;
      } else {
        Q2_old = 0.16;
        Q2_new = 0.32;
      }
      if ((sf_choice > 19) && (Q2 > Q2_old)) {  // Christy-Kalantarians 2014
        blend_old_new = (Q2 <= Q2_new);
        double F1_new, F2_new;
        if (Z_nucleus >= 0.99) {
          double sigtp, siglp;
          christy_kalantarians_.rescsp(W2, Q2, sigtp, siglp);
          double f2pm = sigtp + siglp;
          f2pm = f2pm * 2.0 * x * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3;
          f2pm = f2pm / (1.0 + 4.0 * nucleon_mass2 * x * x / Q2);
          const double f1pm = sigtp * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3;
          R_new = 0.0;
          if (sigtp > 0.0) R_new = siglp / sigtp;
          F1_new = f1pm;
          F2_new = f2pm;
        } else {
          double sigt, sigl;
          christy_kalantarians_.rescsn(W2, Q2, sigt, sigl);  // xvaln of F1F2new
          double f2nm = sigt + sigl;
          const double rn = sigl / sigt;
          f2nm = f2nm * 2.0 * x * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3;
          f2nm = f2nm / (1.0 + 4.0 * nucleon_mass2 * x * x / Q2);
          const double f1nm = sigt * (W2 - nucleon_mass2) / 8.0 / pival / pival / alpha / 0.3894e3;
          R_new = rn;
          F1_new = f1nm;
          F2_new = f2nm;
        }
        if (blend_old_new) {
          double F1_old, F2_old;
          christy_bosted_->inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1_old, F2_old, R);
          frac_old = (Q2_new - Q2) / (Q2_new - Q2_old);
          frac_new = (Q2 - Q2_old) / (Q2_new - Q2_old);
          F1 = F1_old * frac_old + F1_new * frac_new;
          F2 = F2_old * frac_old + F2_new * frac_new;
          R = R * frac_old + R_new * frac_new;
        } else {
          F1 = F1_new;
          F2 = F2_new;
          R = R_new;
        }
      } else if (sf_choice > 16) {  // 2009 "dr" variant, blended into the standard one above W = 2.1
        if (W > 2.414159265) {
          christy_bosted_->inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1, F2, R);
        } else {
          christy_bosted_dr_->inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1, F2, R);
          if (W > 2.1) {
            double F1_std, F2_std;
            christy_bosted_->inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1_std, F2_std, last_Rtemp_);
            F1 = F1_std + 0.5 * (F1 - F1_std) * (1.0 + std::cos(10.0 * (W - 2.1)));
            F2 = F2_std + 0.5 * (F2 - F2_std) * (1.0 + std::cos(10.0 * (W - 2.1)));
            R = last_Rtemp_ + 0.5 * (R - last_Rtemp_) * (1.0 + std::cos(10.0 * (W - 2.1)));
          }
        }
      } else if (sf_choice == 10) {
        christy_bosted_->inelastic_F1F2_2007(Z_nucleus, A_nucleus, Q2, W2, F1, F2, R);
      } else {
        christy_bosted_->inelastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1, F2, R);
      }

      last_Rtemp_ = R;
      const double dR_default = 0.1 * std::fabs(R) + 0.02;
      const int iW = static_cast<int>(W * 1.0e2 - 0.5);
      dR = dR_default;
      // ad-hoc R table (sf_choice 10-13, and inside the 2014/2009 blending window)
      if (iW >= 107 && (sf_choice < 14 || blend_old_new) && iW <= 202) {
        R = 0.0;
        dR = 0.0;
        const double frac_W_hi = W * 1.0e2 - 0.5 - iW;
        const double frac_W_lo = 1.0 - frac_W_hi;
        double frac_Q2_hi =
            (std::log(Q2 / sf2012::R_table_Q2_origin) / std::log(10.0)) * sf2012::table_bins_per_decade;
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
          R = (frac_W_lo * resonance_R_table_[table_index(1, iW, 2)] +
               frac_W_hi * resonance_R_table_[table_index(1, iW + 1, 2)]) *
              Q2 / sf2012::R_table_Q2_first;
          dR = (frac_W_lo * resonance_R_table_[table_index(1, iW, 1)] +
                frac_W_hi * resonance_R_table_[table_index(1, iW + 1, 1)]) *
               Q2 / sf2012::R_table_Q2_first;
          dR = std::fabs(R - dR) + 0.1 * std::fabs(R) + 0.02;
          done = true;
        }
        if (!done) {
          R = interpolate(resonance_R_table_, 2, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
          if (blend_old_new) R = frac_old * R + frac_new * R_new;
          dR = interpolate(resonance_R_table_, 1, iQ2, iW, frac_W_lo, frac_W_hi, frac_Q2_lo, frac_Q2_hi);
          dR = 0.5 * std::fabs(R - dR) + 0.1 * std::fabs(R) + 0.02;
        }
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
    shift_R_by_error_2021(sf_choice, R, dR);
    F1 = F1_from_F2(x, Q2, F2, R);
    if (A_nucleus > 1.5) {
      double F1qe = 0.0, F2qe = 0.0;
      if ((sf_choice > 10) && (sf_choice < 17))
        christy_bosted_->quasielastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1qe, F2qe);
      else if (sf_choice == 10)
        christy_bosted_->quasielastic_F1F2_2007(Z_nucleus, A_nucleus, Q2, W2, F1qe, F2qe);
      else
        christy_bosted_dr_->quasielastic_F1F2(Z_nucleus, A_nucleus, Q2, W2, F1qe, F2qe);
      if (F1qe > 0.0) F1 = F1 + F1qe;
      if (F2qe > 0.0) F2 = F2 + F2qe;
    }
    if (is_plus_error_choice(sf_choice)) {
      F1 = F1 * 1.03;
      F2 = F2 * 1.03;
    }
    F1_res = F1;
    F2_res = F2;
  }

  if (do_dis) {  // unchanged from 2012 except the error-variant lists and the blending limits
    const AllmResult allm = allm07_->evaluate(x, Q2, W2, 1);
    W2 = allm.W2;  // SIGMATOT_PARAM overwrites its W2 argument (flag=1)
    F2 = allm.F2;
    if (W2 <= 1.4) {
      static const double c1155 = std::pow(1.155, 0.25);
      static const double c140 = std::pow(1.40, 0.25);
      static const double den = c140 - c1155;
      F2 = F2 * (std::pow(W2, 0.25) - c1155) / den;
      if (F2 < 0.0) F2 = 0.0;
    }
    if (is_plus_error_choice(sf_choice)) F2 = F2 + allm.F2_error;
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
      const double x_linear = ctx_.fixes.b26_signp_xeff ? x_eff : x;  // defect B26 (also in 2021)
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
    shift_R_by_error_2021(sf_choice, R, dR);
    F1 = F1_from_F2(x, Q2, F2, R);
    if (do_resonance && (Q2 < q2hi) && (W2 < w2hi)) {
      double blend_angle = 0.0;
      if (Q2 > q2lo) blend_angle = (Q2 - q2lo) / (q2hi - q2lo);
      if (W2 > w2lo) blend_angle = blend_angle + (1.0 - blend_angle) * (W2 - w2lo) / (w2hi - w2lo);
      blend_angle = blend_angle * 1.570796327;  // pi/2
      const double s = std::sin(blend_angle), c = std::cos(blend_angle);
      F1 = F1 * (s * s) + F1_res * (c * c);
      F2 = F2 * (s * s) + F2_res * (c * c);
    }
  }
}

// ---------------------------------------------------------------------------------
// dis_A1 [A1new 2021]
// ---------------------------------------------------------------------------------
void StructureFunctions2021::dis_A1(double x, double Q2, char target, double& sigma_n_over_p, double& A1) {
  const int A1_model = ctx_.flags.dis_A1_model_code;
  A1 = 0.0;
  double W2;
  if (x >= 0.000001)
    W2 = sf2012::nucleon_mass * sf2012::nucleon_mass + Q2 * (1.0 / x - 1.0);
  else
    W2 = x;  // "cludge to be able to handle real photons" (Fortran comment)
  if (A1_model >= 4 && A1_model <= 6) {
    dis_A1_fit(W2, Q2, target, sigma_n_over_p, A1, last_delA1_);
    if (A1_model == 5) A1 = A1 + last_delA1_;
    if (A1_model == 6) A1 = A1 - last_delA1_;
  } else if (A1_model >= 7 && A1_model <= 9) {
    dis_A1_fit_2021(W2, Q2, target, A1, last_delA1_);
    if (A1_model == 8) A1 = A1 + last_delA1_;
    if (A1_model == 9) A1 = A1 - last_delA1_;
  } else {
    std::printf("  \n ***** ERROR:  invalid value for parameter IA1 !\n  \n");
  }
}

// ---------------------------------------------------------------------------------
// dis_A1_fit_2021 [sek_2021] (sek_2021.f): proton only.  The neutron and nuclear
// branches of the Fortran are unreachable (`goto 111` after the proton branch and an early
// return for targ /= 'P') and are not ported.
// ---------------------------------------------------------------------------------
void StructureFunctions2021::load_dis_A1_fit_2021() {
  constexpr int n = sf2021::dis_A1_2021_n_params;
  {
    io::ListDirectedReader reader(path("disa1p_2021.dat"));
    for (int i = 1; i <= n; ++i)
      if (!reader.read(&A1p_2021_params_[i], 1))
        throw std::runtime_error("End of file reading " + reader.path() + " (sek_2021 needs 9 parameters)");
  }
  {
    io::ListDirectedReader reader(path("disa1p_err_2021.dat"));
    for (int i = 1; i <= n; ++i)
      if (!reader.read(&A1p_2021_error_matrix_[i][1], n))
        throw std::runtime_error("End of file reading " + reader.path() + " (sek_2021 needs a 9x9 error matrix)");
  }
}

void StructureFunctions2021::dis_A1_fit_2021(double W2, double Q2, char target, double& A1, double& A1_error) {
  if (target != 'P') return;  // "Awaiting new fit by Pushpa": A1, A1_error unchanged
  if (!dis_A1p_2021_loaded_) {
    load_dis_A1_fit_2021();
    dis_A1p_2021_loaded_ = true;
  }
  constexpr double py = constants::pi;  // [py = 3.141592654]
  A1 = 0.0;
  A1_error = 1.0;
  const double photon_point_Q2 = 0.27150;
  constexpr double Mp = sf2012::sekme_proton_mass;  // 0.93827
  const double nu = (W2 - Mp * Mp + Q2) / sf2012::sekme_two_proton_mass;
  double xi;
  if (nu > 0.0 && Q2 >= 0.0) {
    xi = (Q2 + photon_point_Q2) / Mp / (nu + std::sqrt(nu * nu + Q2));
  } else {
    std::printf(" Bad nu, Wsq or Qsq! %25.16E %25.16E %25.16E\n", nu, W2, Q2);
    return;
  }
  const auto& p = A1p_2021_params_;
  const double a = p[1] + p[2] * std::atan(p[3] * p[3] * Q2);
  const double b = p[4] + p[5] * std::atan(p[6] * p[6] * Q2);
  const double c = std::sin(py * std::pow(xi, p[7] * p[7]));
  const double d = p[8] * std::pow(1.0 - xi, p[9] * p[9]);
  const double A1p = std::pow(xi, a) * (1.0 + b * c + d);

  double deriv[10];
  deriv[1] = std::log(xi) * A1p;
  deriv[2] = deriv[1] * std::atan(p[3] * p[3] * Q2);
  deriv[3] = deriv[1] * 2.0 * p[2] * p[3] * Q2 / (p[3] * p[3] * p[3] * p[3] * Q2 * Q2 + 1.0);
  deriv[4] = std::pow(xi, a) * c;
  deriv[5] = deriv[4] * std::atan(p[6] * p[6] * Q2);
  deriv[6] = deriv[4] * 2.0 * p[5] * p[6] * Q2 / (p[6] * p[6] * p[6] * p[6] * Q2 * Q2 + 1);
  deriv[7] = 2.0 * py * p[7] * std::pow(xi, p[7] * p[7]) * std::cos(py * std::pow(xi, p[7] * p[7])) *
             std::pow(xi, a) * b * std::log(xi);
  deriv[8] = std::pow(xi, a) * std::pow(1.0 - xi, p[9] * p[9]);
  deriv[9] = std::pow(xi, a) * p[8] * 2.0 * p[9] * std::pow(1.0 - xi, p[9] * p[9]) * std::log(1.0 - xi);
  double variance = 0.0;
  for (int j = 1; j <= sf2021::dis_A1_2021_n_params; ++j)
    for (int k = 1; k <= sf2021::dis_A1_2021_n_params; ++k)
      variance = variance + A1p_2021_error_matrix_[j][k] * deriv[j] * deriv[k];
  A1 = A1p;
  A1_error = std::sqrt(variance);
}

}  // namespace rcslacpol::models
