/*
 * sf2012_deuteron.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: DSFs.f, Yoni.f, sek_me.f (Fortran RCSLACPOL, 2012 version)
 *                  S. E. Kuhn (smearing after W. Melnitchouk and Y. Kahn);
 *                  A1 fit: D. Teama, N. Guler, S. E. Kuhn
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file sf2012_deuteron.cpp
 * @brief The 2012 model set, part 2: deuteron by smearing of the free nucleons, and the
 *        DIS A1 fit (see sf2012.hpp).
 *
 * Deuteron model [DSFs.f, Yoni.f, S.E. Kuhn 2009]: "Implementation of Wally
 * Melnitchouk/Yoni Kahn smearing to calculate F2d and g1d" (Fortran comment).  Each
 * nucleon structure function is folded with a smearing function f(y, gamma) of the
 * light-cone momentum fraction y of the bound nucleon, tabulated in 21 bins of
 * gamma = sqrt(1 + 4 M^2 x^2/Q^2) and 1000 bins of y (files f00 for F2, f90/f99 for F_L,
 * f11/f12 for g1, f21/f22 for g2).  The inelastic part sums the nucleon structure
 * functions at x/y over 19 bins of the cumulative f00 distribution; the quasi-elastic
 * part uses the nucleon form factors at the elastic y(x, Q2) (table yelas.dat).
 *
 * DIS A1 fit [sek_me.f]: "Millenium Edition" fit by D. Teama, N. Guler and S.E. Kuhn
 * (2006-2007) to ELSA photon, E143/E155, EMC/SMC, HERMES and EG1a/b data, with the error
 * estimated from the MINUIT error matrix (Fortran comments).
 *
 * Fortran names are given in [brackets]; line numbers refer to the original Fortran files.
 */
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/io/list_directed.hpp"
#include "rcslacpol/models/form_factors.hpp"
#include "rcslacpol/models/sf2012.hpp"
#include "sf2012_yoni_tables.hpp"

namespace rcslacpol::models {

StructureFunctions2012::~StructureFunctions2012() = default;

// ---------------------------------------------------------------------------------
// load_smearing_tables [Yoni.f initialisation, lines 37-193]: read f??.ful and
// yelas.dat, build the cumulative distributions and the 19 y bins per gamma bin.
// ---------------------------------------------------------------------------------
bool StructureFunctions2012::load_smearing_tables() {
  SmearingTables& t = *smearing_;
  using Tables = SmearingTables;
  if (smearing_log_) *smearing_log_ << " Yoni first called!\n";  // goes to fort.66 in the Fortran
  t.first_call = false;
  t.bin_center_cdf[1] = t.bin_edge_cdf[1] / 2.0;
  for (int i = 2; i <= Tables::NB; ++i) t.bin_center_cdf[i] = (t.bin_edge_cdf[i] + t.bin_edge_cdf[i - 1]) / 2.0;

  io::ListDirectedReader in_f99(path("f99.ful")), in_f90(path("f90.ful")), in_f00(path("f00.ful")), in_f11(path("f11.ful")),
      in_f12(path("f12.ful")), in_f21(path("f21.ful")), in_f22(path("f22.ful"));
  io::ListDirectedReader in_yelas(path("yelas.dat"));
  auto fail = [&]() {
    if (smearing_log_) *smearing_log_ << " Unexpected initialization error\n";
    return false;
  };
  auto read_row = [&](io::ListDirectedReader& u, std::vector<double>& tab, int ig, int j, const char* tag) -> bool {
    double v[3];
    if (!u.read(v, 3)) return false;
    const double gamma = v[0], y = v[1];
    tab[Tables::index(ig, j)] = v[2];
    if ((std::fabs(gamma * 10.0 - 9.0 - ig) > 0.01) || (std::fabs(y * 5.0e2 - j) > 0.01))
      if (smearing_log_) *smearing_log_ << " Wrong " << tag << " input: " << ig << ' ' << gamma << ' ' << j << ' ' << y << '\n';
    if (y < 0.3 || (y / gamma) >= 1.5) tab[Tables::index(ig, j)] = 0.0;
    return true;
  };
  for (int ig = 1; ig <= Tables::NG; ++ig) {
    t.norm_f00[ig] = 0.0;
    t.norm_f11[ig] = 0.0;
    for (int j = 1; j <= Tables::NY; ++j) {
      if (!read_row(in_f99, t.f99in, ig, j, "99")) return fail();
      if (!read_row(in_f90, t.f90in, ig, j, "90")) return fail();
      if (!read_row(in_f00, t.f00in, ig, j, "00")) return fail();
      t.norm_f00[ig] = t.norm_f00[ig] + t.f00in[Tables::index(ig, j)] * 0.002;
      if (!read_row(in_f11, t.f11in, ig, j, "11")) return fail();
      t.norm_f11[ig] = t.norm_f11[ig] + t.f11in[Tables::index(ig, j)] * 0.002;
      if (!read_row(in_f12, t.f12in, ig, j, "12")) return fail();
      if (!read_row(in_f21, t.f21in, ig, j, "21")) return fail();
      if (!read_row(in_f22, t.f22in, ig, j, "22")) return fail();
    }
    if (smearing_log_) *smearing_log_ << " Pol. Integral for I=" << ig << " is " << t.norm_f11[ig] << '\n';
    const auto first_y = Tables::index(ig, 1);
    t.f00sum[first_y] = t.f00in[first_y] * 0.001 / t.norm_f00[ig];
    t.f90sum[first_y] = t.f90in[first_y] * 0.001;
    t.f99sum[first_y] = t.f99in[first_y] * 0.001;
    t.f11sum[first_y] = t.f11in[first_y] * 0.001;
    t.f12sum[first_y] = t.f12in[first_y] * 0.001;
    t.f21sum[first_y] = t.f21in[first_y] * 0.001;
    t.f22sum[first_y] = t.f22in[first_y] * 0.001;
    for (int j = 2; j <= Tables::NY; ++j) {
      const auto a = Tables::index(ig, j - 1), b = Tables::index(ig, j);
      t.f00sum[b] = t.f00sum[a] + (t.f00in[a] + t.f00in[b]) * 0.001 / t.norm_f00[ig];
      t.f99sum[b] = t.f99sum[a] + (t.f99in[a] + t.f99in[b]) * 0.001;
      if (ctx_.fixes.b25_yoni_f90sum)
        t.f90sum[b] = t.f90sum[a] + (t.f90in[a] + t.f90in[b]) * 0.001;
      // else defect B25: the Fortran assigns this to f12sum(I,J), overwritten below,
      // so f90sum(I,J>=2) keeps its initial value 0.
      t.f11sum[b] = t.f11sum[a] + (t.f11in[a] + t.f11in[b]) * 0.001;
      t.f12sum[b] = t.f12sum[a] + (t.f12in[a] + t.f12in[b]) * 0.001;
      t.f21sum[b] = t.f21sum[a] + (t.f21in[a] + t.f21in[b]) * 0.001;
      t.f22sum[b] = t.f22sum[a] + (t.f22in[a] + t.f22in[b]) * 0.001;
    }
  }
  // defect B24: the Fortran closes units 2,3,4,5,7,8,9 here and unit 10 below
  // (test.out!) instead of its own units 62-70.  Not reproduced.

  for (int ig = 1; ig <= Tables::NG; ++ig) {
    int iy = 2;
    for (int j = 1; j <= Tables::NB; ++j) {
      while (t.bin_center_cdf[j] > t.f00sum[Tables::index(ig, iy)]) {
        ++iy;
        if (iy > 999) {
          if (smearing_log_) *smearing_log_ << "Cant find centroid " << ig << ' ' << j << ' ' << iy << '\n';
          return false;
        }
      }
      double rupper = t.f00sum[Tables::index(ig, iy)] - t.bin_center_cdf[j];
      double rlower = t.bin_center_cdf[j] - t.f00sum[Tables::index(ig, iy - 1)];
      t.bin_centroid_y[ig][j] = (static_cast<double>(iy - 1) * rlower + static_cast<double>(iy - 2) * rupper) * 0.002 /
                         (rupper + rlower);
      if (j < Tables::NB) {
        while (t.bin_edge_cdf[j] > t.f00sum[Tables::index(ig, iy)]) {
          ++iy;
          if (iy > 999) {
            if (smearing_log_) *smearing_log_ << " Cant find up end! " << ig << ' ' << j << ' ' << iy << '\n';
            return false;
          }
        }
        rupper = t.f00sum[Tables::index(ig, iy)] - t.bin_edge_cdf[j];
        rlower = t.bin_edge_cdf[j] - t.f00sum[Tables::index(ig, iy - 1)];
        const double den = rupper + rlower;
        t.bin_upper_y[ig][j] = (static_cast<double>(iy - 1) * rlower + static_cast<double>(iy - 2) * rupper) * 0.002 / den;
        const auto a = Tables::index(ig, iy), b = Tables::index(ig, iy - 1);
        t.pol90sum[ig][j] = (t.f90sum[a] * rlower + t.f90sum[b] * rupper) / den;
        t.pol99sum[ig][j] = (t.f99sum[a] * rlower + t.f99sum[b] * rupper) / den;
        t.pol11sum[ig][j] = (t.f11sum[a] * rlower + t.f11sum[b] * rupper) / den;
        t.pol12sum[ig][j] = (t.f12sum[a] * rlower + t.f12sum[b] * rupper) / den;
        t.pol21sum[ig][j] = (t.f21sum[a] * rlower + t.f21sum[b] * rupper) / den;
        t.pol22sum[ig][j] = (t.f22sum[a] * rlower + t.f22sum[b] * rupper) / den;
      } else {
        const auto e = Tables::index(ig, 1000);
        t.bin_upper_y[ig][j] = 2.0;
        t.pol90sum[ig][j] = t.f90sum[e];
        t.pol99sum[ig][j] = t.f99sum[e];
        t.pol11sum[ig][j] = t.f11sum[e];
        t.pol12sum[ig][j] = t.f12sum[e];
        t.pol21sum[ig][j] = t.f21sum[e];
        t.pol22sum[ig][j] = t.f22sum[e];
      }
    }
  }
  if (!in_yelas.read(&t.x_grid_y_elastic[1], 31)) return fail();
  for (int j = 1; j <= 40; ++j)
    if (!in_yelas.read(&t.y_elastic_table[j][1], 31)) return fail();
  return true;
}

// ---------------------------------------------------------------------------------
// smeared_nucleon [Yoni, lines 1-352]: one nucleon in the deuteron, quasi-elastic part
// (parts <= 2) + inelastic part (parts >= 2); F1, R, A1, A2 from the smeared F2, F_L,
// g1, g2.
// ---------------------------------------------------------------------------------
void StructureFunctions2012::smeared_nucleon(double x, double Q2, char nucleon, int parts, double& F1, double& F2, double& R,
                                  double& g1, double& g2, double& A1, double& A2, bool suppress) {
  constexpr double M = sf2012::nucleon_mass;
  if (!smearing_) smearing_ = std::make_unique<SmearingTables>();
  SmearingTables& t = *smearing_;
  using Tables = SmearingTables;
  // On an initialisation error the Fortran returns at once (outputs not set) and never
  // retries; the partially filled tables are used by later calls.
  if (t.first_call && !load_smearing_tables()) return;

  F1 = 0.0;
  F2 = 0.0;
  double FL = 0.0;
  g1 = 0.0;
  g2 = 0.0;
  A1 = 1.0;
  A2 = 0.0;
  R = 0.0;

  const int ix = static_cast<int>(x / 0.002);
  if (x <= 0.0 || ix > 999) return;
  const double tau = Q2 / 4.0 / M / M / x / x;
  const double gamma = std::sqrt(1.0 + 1 / tau);
  int ig = static_cast<int>((gamma - 0.85) * 10.0);
  if (ig < 1) return;
  const bool high_gamma = (ig > 21);
  if (high_gamma) ig = 21;

  int iQ2 = static_cast<int>(27 + 13.0 * (std::log(Q2 / 0.91883882) / std::log(10.0)));
  if (iQ2 < 1) iQ2 = 1;
  if (iQ2 > 40) iQ2 = 40;
  double x_index = (x - 1.0 / 30.0) * 15.0 + 2.0;
  int ix_el = static_cast<int>(x_index);
  if (ix_el < 2) {
    ix_el = 1;
    x_index = x * 30.0 + 1.0;
  } else if (ix_el > 30) {
    ix_el = 30;
    x_index = ix_el + 0.5;
  }
  double rupper = x_index - ix_el;
  double rlower = 1.0 - rupper;
  const double y_elastic = t.y_elastic_table[iQ2][ix_el] * rlower + t.y_elastic_table[iQ2][ix_el + 1] * rupper;

  // ---- quasi-elastic part -------------------------------------------------------
  do {
    if (parts > 2) break;
    if (y_elastic < 0.0001) break;
    const double x_star_el = x / y_elastic;
    if (x_star_el < 0.01) break;
    const double M_star2 = M * M + (1.0 - 1.0 / x_star_el) * Q2;
    if (M_star2 < 0.1) break;
    const double tau_el = Q2 / 4.0 / M_star2 / x_star_el / x_star_el;
    int iy_el;
    double y_el_scaled = 0.0;
    if (high_gamma) {
      y_el_scaled = (y_elastic - 1.0) * 3.0 / gamma + 1.0;
      iy_el = static_cast<int>(y_el_scaled / 0.002);
      rupper = (iy_el + 1) - y_el_scaled / 0.002;
    } else {
      iy_el = static_cast<int>(y_elastic / 0.002);
      rupper = (iy_el + 1) - y_elastic / 0.002;
    }
    if (iy_el < 1 || iy_el > 999) break;
    rlower = 1.0 - rupper;
    const auto a = Tables::index(ig, iy_el), b = Tables::index(ig, iy_el + 1);

    NucleonFormFactors ff = nucleon_form_factors(22, Q2);
    F2 = (rupper * t.f00in[a] + rlower * t.f00in[b]);
    double FLloop = (rupper * t.f99in[a] + rlower * t.f99in[b]);
    double F2loop = (rupper * t.f90in[a] + rlower * t.f90in[b]);
    if (high_gamma) {
      F2 = F2 * 3.0 / gamma;
      FLloop = FLloop * 3.0 / gamma * y_elastic * y_elastic / y_el_scaled / y_el_scaled;
      F2loop = F2loop * gamma / 3.0;
    }
    if (nucleon == 'P') {
      FL = y_elastic * (F2loop * (ff.GEp * ff.GEp + tau_el * ff.GMp * ff.GMp) / (1.0 + tau_el) + FLloop * ff.GEp * ff.GEp / tau_el);
      F2 = y_elastic * F2 * (ff.GEp * ff.GEp + tau_el * ff.GMp * ff.GMp) / (1.0 + tau_el);
    } else {
      F2 = y_elastic * F2 * (ff.GEn * ff.GEn + tau_el * ff.GMn * ff.GMn) / (1.0 + tau_el);
      FL = y_elastic * (F2loop * (ff.GEn * ff.GEn + tau_el * ff.GMn * ff.GMn) / (1.0 + tau_el) + FLloop * ff.GEn * ff.GEn / tau_el);
    }
    ff = nucleon_form_factors(21, Q2);
    double G1loop = (rupper * t.f11in[a] + rlower * t.f11in[b]);
    double G2loop = (rupper * t.f12in[a] + rlower * t.f12in[b]);
    if (high_gamma) G1loop = G1loop * 3.0 / gamma;
    if (nucleon == 'P')
      g1 = 0.5 / x_star_el / (1.0 + tau_el) *
           (G1loop * (ff.GEp * ff.GMp + tau_el * ff.GMp * ff.GMp) + G2loop * tau_el * (ff.GEp * ff.GMp - ff.GMp * ff.GMp));
    else
      g1 = 0.5 / x_star_el / (1.0 + tau_el) *
           (G1loop * (ff.GEn * ff.GMn + tau_el * ff.GMn * ff.GMn) + G2loop * tau_el * (ff.GEn * ff.GMn - ff.GMn * ff.GMn));
    G1loop = (rupper * t.f21in[a] + rlower * t.f21in[b]);
    G2loop = (rupper * t.f22in[a] + rlower * t.f22in[b]);
    if (high_gamma) {
      G1loop = G1loop * 9.0 / gamma / gamma;
      G2loop = G2loop * 3.0 / gamma;
    }
    if (nucleon == 'P')
      g2 = 0.5 / x_star_el / (1.0 + tau_el) *
           (G1loop * (ff.GEp * ff.GMp + tau_el * ff.GMp * ff.GMp) + G2loop * tau_el * (ff.GEp * ff.GMp - ff.GMp * ff.GMp));
    else
      g2 = 0.5 / x_star_el / (1.0 + tau_el) *
           (G1loop * (ff.GEn * ff.GMn + tau_el * ff.GMn * ff.GMn) + G2loop * tau_el * (ff.GEn * ff.GMn - ff.GMn * ff.GMn));
  } while (false);

  // ---- inelastic part (label 1789) ----------------------------------------------
  if (!(parts < 2 || high_gamma)) {
    const double xthr = Q2 / (1.07 * 1.07 - M * M + Q2);
    const double ythr = x / xthr;
    for (int ib = 1; ib <= Tables::NB; ++ib) {
      const double y = t.bin_centroid_y[ig][ib];
      if (y <= ythr) continue;
      const double xOVy = x / y;
      double dF00sum, dF90sum, dF99sum, dF11sum, dF12sum, dF21sum, dF22sum;
      if (ib == 1) {
        dF00sum = t.bin_edge_cdf[ib];
        dF90sum = t.pol90sum[ig][ib];
        dF99sum = t.pol99sum[ig][ib];
        dF11sum = t.pol11sum[ig][ib];
        dF12sum = t.pol12sum[ig][ib];
        dF21sum = t.pol21sum[ig][ib];
        dF22sum = t.pol22sum[ig][ib];
      } else {
        dF00sum = t.bin_edge_cdf[ib] - t.bin_edge_cdf[ib - 1];
        dF90sum = t.pol90sum[ig][ib] - t.pol90sum[ig][ib - 1];
        dF99sum = t.pol99sum[ig][ib] - t.pol99sum[ig][ib - 1];
        dF11sum = t.pol11sum[ig][ib] - t.pol11sum[ig][ib - 1];
        dF12sum = t.pol12sum[ig][ib] - t.pol12sum[ig][ib - 1];
        dF21sum = t.pol21sum[ig][ib] - t.pol21sum[ig][ib - 1];
        dF22sum = t.pol22sum[ig][ib] - t.pol22sum[ig][ib - 1];
      }
      double F1loop, F2loop, Rloop, G1loop, G2loop, A1loop, A2loop;
      unpolarized_F1F2(xOVy, Q2, nucleon, F1loop, F2loop, Rloop, suppress);
      const double theta_deg = 25.0;  // arbitrary, not really needed
      polarized_g1g2(xOVy, Q2, theta_deg, nucleon, G1loop, G2loop, A1loop, A2loop);
      const double FLloop = gamma * gamma * F2loop - 2.0 * xOVy * F1loop;
      F2 = F2 + dF00sum * F2loop;
      FL = FL + dF90sum * F2loop + dF99sum * FLloop;
      g1 = g1 + dF11sum * G1loop / y + dF12sum * G2loop / y;
      g2 = g2 + dF21sum * G1loop / y + dF22sum * G2loop / y;
    }
  }

  // label 451
  F1 = (gamma * gamma * F2 - FL) / 2.0 / x;
  if (F1 > 0.0 && x > 0.0 && Q2 > 0.0) {
    R = FL / F1 / 2.0 / x;
    A1 = (g1 - (gamma * gamma - 1.0) * g2) / F1;
    A2 = std::sqrt(gamma * gamma - 1.0) * (g1 + g2) / F1;
  } else {
    R = 0.0;
    A1 = 0.0;
    A2 = 0.0;
  }
}

// ---------------------------------------------------------------------------------
// deuteron_structure_functions [DSFs]: smeared proton + smeared neutron.
// ---------------------------------------------------------------------------------
void StructureFunctions2012::deuteron_structure_functions(double x, double Q2, int parts, double& F1, double& F2, double& R, double& g1,
                                  double& g2, double& A1, double& A2, bool suppress) {
  double F1p, F2p, g1p, g2p, F1n, F2n, g1n, g2n;
  smeared_nucleon(x, Q2, 'P', parts, F1p, F2p, R, g1p, g2p, A1, A2, suppress);
  smeared_nucleon(x, Q2, 'N', parts, F1n, F2n, R, g1n, g2n, A1, A2, suppress);
  F1 = F1p + F1n;
  F2 = F2p + F2n;
  g1 = g1p + g1n;
  g2 = g2p + g2n;
  if (F1 > 0. && Q2 > 0.) {
    // Q_over_nu holds gamma^2 = (Q/nu)^2 = 4 M^2 x^2/Q^2 first, then Q/nu
    double Q_over_nu = 4.0 * sf2012::nucleon_mass * sf2012::nucleon_mass * x * x / Q2;
    R = F2 / F1 / 2.0 / x * (1 + Q_over_nu) - 1.0;
    A1 = (g1 - Q_over_nu * g2) / F1;
    Q_over_nu = std::sqrt(Q_over_nu);
    A2 = Q_over_nu * (g1 + g2) / F1;
  } else {
    A1 = 0.0;
    A2 = 0.0;
    R = 0.0;
  }
}

// ---------------------------------------------------------------------------------
// dis_A1_fit [sek_me]: A1p, A1n fit and its error; deuteron = F1-weighted average
// times (1 - 1.5 w_D) with w_D = 0.05; 3He with effective polarizations 0.87, -0.027.
// ---------------------------------------------------------------------------------
// The Fortran reads the four files at the first call of SEK_ME and stops if one is
// incomplete.  Here each nucleon's files are read when its fit is first needed.  The archived
// neutron fit is incomplete (6 parameters instead of 7, defect B21).  For a proton target
// (NH3) the neutron fit is evaluated in the DIS region but never enters the result (checked:
// proton results are bit-identical with two different neutron fits), so in that case an
// incomplete neutron file is replaced by NaN with a warning instead of stopping the run.  For
// every other target the run stops, as in the Fortran.  No number changes.
void StructureFunctions2012::load_dis_A1_fit(char nucleon) {
  constexpr int n_params_p = 7, n_params_n = 7;
  if (nucleon == 'P') {
    {
      io::ListDirectedReader reader(path("disa1p_fit_param.dat"));
      for (int n = 1; n <= n_params_p; ++n)
        if (!reader.read(&A1p_fit_params_[n], 1)) throw std::runtime_error("End of file reading " + reader.path() + " (sek_me)");
    }
    {
      io::ListDirectedReader reader(path("disa1p_fit_error.dat"));
      for (int n = 1; n <= n_params_p; ++n)
        if (!reader.read(&A1p_fit_error_matrix_[n][1], n_params_p)) throw std::runtime_error("End of file reading " + reader.path() + " (sek_me)");
    }
    return;
  }
  std::string problem;
  {
    io::ListDirectedReader reader(path("disa1n_fit_param.dat"));
    for (int n = 1; n <= n_params_n && problem.empty(); ++n)
      if (!reader.read(&A1n_fit_params_[n], 1))
        problem = "End of file reading " + reader.path() + " (the DIS A1 fit needs 7 parameters)";
  }
  if (problem.empty()) {
    io::ListDirectedReader reader(path("disa1n_fit_error.dat"));
    for (int n = 1; n <= n_params_n && problem.empty(); ++n)
      if (!reader.read(&A1n_fit_error_matrix_[n][1], n_params_n))
        problem = "End of file reading " + reader.path() + " (the DIS A1 fit needs a 7x7 error matrix)";
  }
  if (problem.empty()) return;
  if (ctx_.flags.target != "NH3")
    throw std::runtime_error(problem + "; the neutron DIS A1 fit is required for this target (data/README.md, defect B21)");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  A1n_fit_params_.fill(nan);
  for (auto& row : A1n_fit_error_matrix_) row.fill(nan);
  std::fprintf(stderr, " WARNING: %s.\n WARNING: neutron DIS A1 fit unavailable (defect B21); it does not enter proton (NH3) results.\n",
               problem.c_str());
}

void StructureFunctions2012::dis_A1_fit(double W2, double Q2, char target, double& sigma_n_over_p, double& A1, double& A1_error) {
  using constants::pi;
  using constants::nucleon_mass2;  // 0.938272^2 (sek_me writes the number out)
  const double d_state_factor = 1.0 - 1.5 * sf2012::deuteron_D_state_probability;  // F1F2 puts F1d, F2d as per nucleUS!
  A1 = 0.0;
  A1_error = 1.0;

  const double photon_point_Q2 = 0.27150;  // extrapolates smoothly to the photon point
  constexpr double Mp = sf2012::sekme_proton_mass;  // differs from 0.939 of A1new (defect B29)
  const double nu = (W2 - Mp * Mp + Q2) / sf2012::sekme_two_proton_mass;
  double xi, x;
  if (nu > 0.0 && Q2 >= 0.0) {
    xi = (Q2 + photon_point_Q2) / Mp / (nu + std::sqrt(nu * nu + Q2));
    x = Q2 / 2.0 / Mp / nu;
  } else {
    std::printf(" Bad nu, Wsq or Qsq! %25.16E %25.16E %25.16E\n", nu, W2, Q2);
    return;
  }

  // A1 = xi^(p1 + p2 atan(p3^2 Q2)) * (1 + (p4 + p5 atan(p6^2 Q2)) sin(pi xi^p7))
  auto fit = [&](const std::array<double, 8>& par, const std::array<std::array<double, 8>, 8>& error_matrix, double& A1_value,
                 double& variance) {
    const double exponent = (par[1] + par[2] * std::atan(par[3] * par[3] * Q2));
    const double amplitude = (par[4] + par[5] * std::atan(par[6] * par[6] * Q2));
    const double sine_term = std::sin(pi * std::pow(xi, par[7]));
    A1_value = std::pow(xi, exponent) * (1.0 + amplitude * sine_term);
    double derivative[8];
    derivative[1] = std::log(xi) * A1_value;
    derivative[2] = derivative[1] * std::atan(par[3] * par[3] * Q2);
    derivative[3] = derivative[1] * 2 * par[2] * par[3] * Q2 / (par[3] * par[3] * par[3] * par[3] * Q2 * Q2 + 1);
    derivative[4] = std::pow(xi, exponent) * sine_term;
    derivative[5] = derivative[4] * std::atan(par[6] * par[6] * Q2);
    derivative[6] = derivative[4] * 2 * par[5] * par[6] * Q2 / (par[6] * par[6] * par[6] * par[6] * Q2 * Q2 + 1);
    derivative[7] = pi * std::pow(xi, par[7]) * std::cos(pi * std::pow(xi, par[7])) * std::pow(xi, exponent) * amplitude * std::log(xi);
    variance = 0.0;
    for (int j = 1; j <= 7; ++j)
      for (int k = 1; k <= 7; ++k) variance = variance + error_matrix[j][k] * derivative[j] * derivative[k];
  };
  // The Fortran keeps A1p, A1n, delA1p, delA1n as static locals.
  double A1p = 0, A1n = 0, variance_A1p = 0, variance_A1n = 0;
  if (target == 'P' || target == 'D' || target == '3') {
    if (!dis_A1p_fit_loaded_) {
      load_dis_A1_fit('P');
      dis_A1p_fit_loaded_ = true;
    }
    fit(A1p_fit_params_, A1p_fit_error_matrix_, A1p, variance_A1p);
  }
  if (target == 'N' || target == 'D' || target == '3') {
    if (!dis_A1n_fit_loaded_) {
      load_dis_A1_fit('N');
      dis_A1n_fit_loaded_ = true;
    }
    fit(A1n_fit_params_, A1n_fit_error_matrix_, A1n, variance_A1n);
  }

  if (target == 'P') {
    A1 = A1p;
    A1_error = std::sqrt(variance_A1p);
  } else if (target == 'N') {
    A1 = A1n;
    A1_error = std::sqrt(variance_A1n);
  } else if (target == 'D') {
    bool suppress = false;
    if ((nucleon_mass2 - Q2 + Q2 / x) < 4.0) suppress = true;  // sek_me only called for DIS
    double F1p, F1n, dummy1, dummy2;
    unpolarized_F1F2(x, Q2, 'P', F1p, dummy1, dummy2, suppress);
    unpolarized_F1F2(x, Q2, 'N', F1n, dummy1, dummy2, suppress);
    if ((F1p == 0.0) && (F1n == 0.0)) {
      A1 = 0.0;
    } else {
      A1 = d_state_factor * (F1p * A1p + F1n * A1n) / (F1p + F1n);
      if (ctx_.fixes.b22_b23_sekme_errors)
        A1_error = d_state_factor / (F1p + F1n) * std::sqrt(F1p * F1p * variance_A1p + F1n * F1n * variance_A1n);
      else  // defect B22: variances squared again
        A1_error = d_state_factor / (F1p + F1n) * std::sqrt(F1p * F1p * variance_A1p * variance_A1p + F1n * F1n * variance_A1n * variance_A1n);
    }
  } else if (target == '3') {
    bool suppress = false;
    double dummy1, dummy2;
    unpolarized_F1F2(x, Q2, '3', dummy1, dummy2, sigma_n_over_p, suppress);
    if (ctx_.fixes.b28_sekme_he3_signp) {  // sigma_n/sigma_p from F1n/F1p (defect B28)
      double F1p, F1n;
      unpolarized_F1F2(x, Q2, 'P', F1p, dummy1, dummy2, suppress);
      unpolarized_F1F2(x, Q2, 'N', F1n, dummy1, dummy2, suppress);
      sigma_n_over_p = (F1p > 0.0) ? F1n / F1p : 0.0;
    }
    constexpr double Pn = sf2012::he3_neutron_polarization, Pp = sf2012::he3_proton_polarization;
    A1 = (Pn * A1n * sigma_n_over_p - 2.0 * Pp * A1p) / (sigma_n_over_p + 2.0);
    if (ctx_.fixes.b22_b23_sekme_errors)
      A1_error = std::sqrt((Pn * sigma_n_over_p) * (Pn * sigma_n_over_p) * variance_A1n + (2.0 * Pp) * (2.0 * Pp) * variance_A1p) / (sigma_n_over_p + 2.0);
    else  // defect B23
      A1_error = Pn * variance_A1n * sigma_n_over_p / (sigma_n_over_p + 2.0);
  } else {
    std::printf("%%%%%% illegal Target in SEK_ME: >%c< !!!\n", target);
  }
}

}  // namespace rcslacpol::models
