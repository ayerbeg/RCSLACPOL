/*
 * model_tables.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 *
 * Tabulates the structure-function, form-factor and energy-loss models shown in the
 * figures of the Physics manual ("Structure-function models", "External radiative
 * correction") into model_tables/*.dat; make_model_figures.C plots them.  Uses the 2021
 * model set (the default) with the nominal choices.  Build and run (see the Makefile,
 * "make figures"):
 *     g++ -std=c++17 -O2 -I../../../../include model_tables.cpp ../../../../build/librcslacpol.a -o model_tables.exe
 *     ./model_tables.exe ../../../../data
 */
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>

#include "rcslacpol/core/context.hpp"
#include "rcslacpol/models/allm07.hpp"
#include "rcslacpol/models/form_factors.hpp"
#include "rcslacpol/models/r1998.hpp"
#include "rcslacpol/models/sf2021.hpp"
#include "rcslacpol/rc/eloss.hpp"

using namespace rcslacpol;
using models::StructureFunctions2021;

namespace {

constexpr double M = 0.938272;  // nucleon mass of the kinematics [GeV]

double x_of(double W2, double Q2) { return Q2 / (W2 - M * M + Q2); }

struct Table {
  FILE* f;
  explicit Table(const std::string& name, const char* header) {
    f = std::fopen(("model_tables/" + name).c_str(), "w");
    if (!f) throw std::runtime_error("cannot write model_tables/" + name);
    std::fprintf(f, "# %s\n", header);
  }
  ~Table() { std::fclose(f); }
};

void set_nominal(Context& ctx) {
  auto& f = ctx.flags;
  f.target = "ND3";
  f.unpolarized_sf_choice = 11;   // CB09
  f.dis_A1_model_code = 4;        // sek_me
  f.resonance_asymmetry_choice = 11;
  f.g2_model_code = 1;            // Wandzura-Wilczek
  f.polarized_resonance_code = 1;
  f.do_polarized = f.do_unpolarized = true;
}

double F2_of(StructureFunctions2021& sf, double x, double Q2, char t) {
  double F1 = 0, F2 = 0, snp = 0;
  sf.unpolarized_F1F2(x, Q2, t, F1, F2, snp, false);
  return F2;
}

double R_of(StructureFunctions2021& sf, double x, double Q2, char t) {
  double F1 = 0, F2 = 0, snp = 0;
  sf.unpolarized_F1F2(x, Q2, t, F1, F2, snp, false);
  const double g2 = 4 * M * M * x * x / Q2;
  return F1 > 0 ? F2 * (1 + g2) / (2 * x * F1) - 1 : NAN;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string data = argc > 1 ? argv[1] : "../../../../data";
  std::filesystem::create_directories("model_tables");
  std::ostringstream quiet;   // the models print diagnostics on std::cout: keep them out
  auto* old = std::cout.rdbuf(quiet.rdbuf());

  Context ctx;
  set_nominal(ctx);
  StructureFunctions2021 sf(ctx, data);
  models::Allm07 allm(data);

  // ---- F2 of the proton for the four resonance fits, and ALLM07 alone -------------
  {
    Table t("F2p.dat", "Q2  W  F2p: CB09(11) CB07(10) CK14(20) Christy21(23) ALLM07");
    for (double Q2 : {0.5, 2.0, 6.0})
      for (double W = 1.08; W <= 3.2; W += 0.005) {
        const double x = x_of(W * W, Q2);
        double v[4];
        int i = 0;
        for (int code : {11, 10, 20, 23}) {
          ctx.flags.unpolarized_sf_choice = code;
          v[i++] = F2_of(sf, x, Q2, 'P');
        }
        ctx.flags.unpolarized_sf_choice = 11;
        std::fprintf(t.f, "%g %.4f %.6e %.6e %.6e %.6e %.6e\n", Q2, W, v[0], v[1], v[2], v[3],
                     allm.evaluate(x, Q2, W * W, 2).F2);
      }
  }
  // ---- targets: F2 per nucleon at Q2 = 1.5 ---------------------------------------
  {
    Table t("targets.dat", "W  F2 per nucleon at Q2 = 1.5: p  n  3He/3  d(smeared)/2");
    const double Q2 = 1.5;
    for (double W = 1.0; W <= 3.0; W += 0.0125) {
      const double x = x_of(W * W, Q2);
      double F1 = 0, F2d = 0, R = 0, g1 = 0, g2 = 0, A1 = 0, A2 = 0;
      sf.deuteron_structure_functions(x, Q2, 2, F1, F2d, R, g1, g2, A1, A2, false);
      std::fprintf(t.f, "%.4f %.6e %.6e %.6e %.6e\n", W, F2_of(sf, x, Q2, 'P'), F2_of(sf, x, Q2, 'N'),
                   F2_of(sf, x, Q2, '3') / 3, F2d / 2);
    }
  }
  // ---- R1998 and R in the resonance region ----------------------------------------
  {
    Table t("R_dis.dat", "Q2  x  R  dR  (R1998)");
    for (double Q2 : {0.5, 2.0, 10.0})
      for (double lx = -2.5; lx <= std::log10(0.85); lx += 0.0125) {
        const auto r = models::r1998(std::pow(10, lx), Q2);
        std::fprintf(t.f, "%g %.6e %.6e %.6e\n", Q2, std::pow(10, lx), r.R, r.dR);
      }
  }
  {
    Table t("R_res.dat", "Q2  W  R(CB09 + R table, 11)  R(CB09 own R, 14)  (proton)");
    for (double Q2 : {0.5, 5.0})
      for (double W = 1.1; W <= 2.6; W += 0.0075) {
        const double x = x_of(W * W, Q2);
        ctx.flags.unpolarized_sf_choice = 11;
        const double r11 = R_of(sf, x, Q2, 'P');
        ctx.flags.unpolarized_sf_choice = 14;
        const double r14 = R_of(sf, x, Q2, 'P');
        ctx.flags.unpolarized_sf_choice = 11;
        std::fprintf(t.f, "%g %.4f %.6e %.6e\n", Q2, W, r11, r14);
      }
  }
  // ---- A1 ----------------------------------------------------------------------------
  {
    Table t("A1_W.dat", "Q2  W  A1p (full model, theta = 10 deg)");
    for (double Q2 : {0.3, 1.0, 3.0})
      for (double W = 1.08; W <= 2.8; W += 0.0075) {
        double g1 = 0, g2 = 0, A1 = 0, A2 = 0;
        sf.polarized_g1g2(x_of(W * W, Q2), Q2, 10.0, 'P', g1, g2, A1, A2);
        std::fprintf(t.f, "%g %.4f %.6e\n", Q2, W, A1);
      }
  }
  {
    Table t("A1_x.dat", "Q2  x  A1p(sek_me) err  A1p(sek_2021) err  A1n(sek_me) err");
    for (double Q2 : {1.0, 5.0})
      for (double x = 0.01; x <= 0.9; x += 0.006) {
        const double W2 = M * M + Q2 * (1 / x - 1);
        double snp = 0, a = 0, ea = 0, b = 0, eb = 0, n = 0, en = 0;
        sf.dis_A1_fit(W2, Q2, 'P', snp, a, ea);
        sf.dis_A1_fit_2021(W2, Q2, 'P', b, eb);
        sf.dis_A1_fit(W2, Q2, 'N', snp, n, en);
        std::fprintf(t.f, "%g %.4f %.6e %.6e %.6e %.6e %.6e %.6e\n", Q2, x, a, ea, b, eb, n, en);
      }
  }
  // ---- g1, g2 for the g2 options ---------------------------------------------------
  {
    Table t("g1g2.dat", "IPOL  x  g1p  g2p  (Q2 = 3, theta = 7 deg)");
    for (int code : {1, 2, 7, 4}) {
      ctx.flags.g2_model_code = code;
      for (double x = 0.03; x <= 0.75; x += 0.006) {
        double g1 = 0, g2 = 0, A1 = 0, A2 = 0;
        sf.polarized_g1g2(x, 3.0, 7.0, 'P', g1, g2, A1, A2);
        std::fprintf(t.f, "%d %.4f %.6e %.6e\n", code, x, g1, g2);
      }
    }
    ctx.flags.g2_model_code = 1;
  }
  // ---- form factors and Pauli suppression ------------------------------------------
  {
    Table t("ff_nucleon.dat", "Q2  model21: GEp/D GMp/(mu_p D) GMn/(mu_n D)  model22: same  (D = dipole)");
    for (double lq = -2; lq <= 1.0001; lq += 0.015) {
      const double Q2 = std::pow(10, lq), D = std::pow(1 + Q2 / 0.71, -2);
      const auto a = models::nucleon_form_factors(21, Q2), b = models::nucleon_form_factors(22, Q2);
      std::fprintf(t.f, "%.6e %.6e %.6e %.6e %.6e %.6e %.6e\n", Q2, a.GEp / D, a.GMp / 2.7928 / D,
                   a.GMn / -1.9130 / D, b.GEp / D, b.GMp / 2.7928 / D, b.GMn / -1.9130 / D);
    }
  }
  {
    Table t("ff_nuclear.dat", "Q2  |GE_d| |GM_d| |GE_3He| |GM_3He|");
    for (double lq = -2; lq <= std::log10(2.0); lq += 0.0115) {
      const double Q2 = std::pow(10, lq);
      double Ed = 0, Md = 0, Eh = 0, Mh = 0;
      models::deuteron_form_factors(Q2, Ed, Md);
      models::he3_form_factors(Q2, Eh, Mh);
      std::fprintf(t.f, "%.6e %.6e %.6e %.6e %.6e\n", Q2, std::fabs(Ed), std::fabs(Md), std::fabs(Eh),
                   std::fabs(Mh));
    }
  }
  {
    Table t("pauli.dat", "Q2  W2 suppression of 3He, k_F = 0.17: Stein Tsai DeForest-Walecka");
    ctx.run_constants.fermi_momentum = 0.170;
    for (double lq = -3; lq <= 0.0001; lq += 0.015) {
      const double Q2 = std::pow(10, lq);
      double s[3], w1 = 0;
      for (int m = 1; m <= 3; ++m) sf.pauli_suppression(m, 3, Q2, 5.0, w1, s[m - 1]);
      std::fprintf(t.f, "%.6e %.6e %.6e %.6e\n", Q2, s[0], s[1], s[2]);
    }
    ctx.run_constants.fermi_momentum = 0.0;
  }
  // ---- external bremsstrahlung spectrum --------------------------------------------
  {
    Table t("eloss.dat", "y  y dP/dy for t = 0.009, 0.026, 0.047 (Z = 7, E0 = 10 GeV)");
    rc::BremsstrahlungConstants c;
    const double E0 = 10.0;
    for (double ly = -4; ly <= std::log10(0.99); ly += 0.01) {
      const double y = std::pow(10, ly);
      std::fprintf(t.f, "%.6e", y);
      for (double th : {0.009, 0.026, 0.047})
        std::fprintf(t.f, " %.6e", rc::bremsstrahlung_probability(E0, E0 * (1 - y), th, 7.0, c) * E0 * y);
      std::fprintf(t.f, "\n");
    }
  }
  // ---- check: the sigma_n/sigma_p formula of the figure against the code ------------
  int checked = 0, bad = 0;
  for (double Q2 : {1.0, 5.0, 20.0})
    for (double x = 0.02; x < 0.9; x += 0.01) {
      if (M * M + Q2 * (1 / x - 1) < 10.5) continue;   // the DIS branch alone sets it
      double F1 = 0, F2 = 0, snp = 0;
      sf.unpolarized_F1F2(x, Q2, 'N', F1, F2, snp, false);
      const double a = 0.979 - 1.692 * x + 2.797 * x * x - 4.313 * x * x * x + 3.075 * x * x * x * x;
      const double b = -0.171 * x * x + 0.244 * x * x * x;
      const double r = std::min(1.0, std::max(0.0, a * (1 + x * x / Q2) * std::pow(Q2 / 20.0, b)));
      ++checked;
      if (std::fabs(r - snp) > 1e-9) ++bad;
    }
  std::cout.rdbuf(old);
  std::printf("model tables written to model_tables/; sigma_n/sigma_p formula checked at %d points, %d mismatches\n",
              checked, bad);
  return bad ? 1 : 0;
}
