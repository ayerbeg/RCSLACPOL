/*
 * test_sf2012.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Unit validation of StructureFunctions2012 (newSFs.f, DSFs.f, Yoni.f, sek_me.f) and of
// the form factors against the Fortran oracle.  Runs in a fresh directory (Yoni.out is
// opened with STATUS='NEW') with the validation overlay of the neutron A1 fit files
// (tests/data, see defect B21).
#include <cmath>
#include <cstdio>
#include <map>
#include <string>

#include "compare.hpp"
#include "oracle.hpp"
#include "rcslacpol/core/context.hpp"
#include "rcslacpol/models/form_factors.hpp"
#include "rcslacpol/models/sf2012.hpp"

using namespace rcslacpol;
using models::StructureFunctions2012;

namespace {
std::map<std::string, cmp::Stat> stats;
cmp::Stat& S(const std::string& n) { return stats.try_emplace(n, n, 0.0).first->second; }
char where[256];

void sync_commons(const Context& c) {
  const Flags& f = c.flags;
  instructl_ = {f.internal_peaking, f.do_polarized, f.do_unpolarized, f.legacy_nmc, f.suppress_resonances, f.legacy_bodek1, f.legacy_error, f.radiators_minus_5pct, f.radiators_plus_5pct,
                f.external_cut_test, f.external_Z_test, f.tails_on, f.external_peaking, f.beam_depolarization, f.multi_soft_photons};
  instructi_ = {f.unpolarized_model_code, f.g2_model_code, f.form_factor_model_code, f.pauli_suppression_code, f.polarized_resonance_code, f.dis_A1_model_code, f.external_code, f.resonance_asymmetry_choice, f.unpolarized_sf_choice};
  const RunConstants& r = c.run_constants;
  radconst_ = {r.target_mass, r.lepton_mass, r.alpha_over_pi, r.charge_u_squared, r.charge_d_squared, r.target_mass2, r.lepton_mass2, r.muon_mass2, r.tau_mass2, r.pion_threshold_MX2, r.pi_squared, r.integration_tolerance, r.ode_first_step, r.ode_min_step, r.fermi_momentum};
}
// kinematic grids
double xg(int i) { return 0.005 + 0.0331 * i; }        // i = 0..29 -> 0.005 .. 0.965
double q2g(int j) { return 0.01 * std::pow(1.35, j); }  // j = 0..25 -> 0.01 .. 18.3
}  // namespace

int main(int argc, char** argv) {
  const std::string base = argc > 1 ? argv[1] : ".";
  cmp::enter_fresh_run_dir(base, RCSLACPOL_TESTDATA);

  Context ctx;
  ctx.flags.internal_peaking = ctx.flags.external_peaking = true;
  ctx.flags.do_polarized = ctx.flags.do_unpolarized = true;
  ctx.flags.g2_model_code = 1;
  ctx.flags.dis_A1_model_code = 4;
  ctx.flags.unpolarized_sf_choice = 11;
  ctx.flags.resonance_asymmetry_choice = 11;
  ctx.flags.pauli_suppression_code = 2;
  ctx.flags.polarized_resonance_code = 1;
  ctx.run_constants.fermi_momentum = 0.05;
  sync_commons(ctx);
  StructureFunctions2012 sf(ctx, ".");
  const char targets[4] = {'P', 'N', 'D', '3'};

  // ---- form factors ------------------------------------------------------------
  for (int i = 0; i < 400; ++i) {
    double q2 = (i < 300) ? 1e-3 * std::pow(1.04, i) : 0.69 + (i - 300) * 0.0012;
    std::snprintf(where, sizeof where, "Q2=%.6g", q2);
    for (int ig : {21, 22}) {
      double gep, gen, gmp, gmn;
      int g = ig;
      newform_(&g, &q2, &gep, &gen, &gmp, &gmn);
      const models::NucleonFormFactors f = models::nucleon_form_factors(ig, q2);
      const std::string t = "NewFORM" + std::to_string(ig);
      S(t + " GEp").add(gep, f.GEp, where); S(t + " GEn").add(gen, f.GEn, where);
      S(t + " GMp").add(gmp, f.GMp, where); S(t + " GMn").add(gmn, f.GMn, where);
    }
    double ge, gm, cge, cgm;
    ffdnew_(&q2, &ge, &gm); models::deuteron_form_factors(q2, cge, cgm);
    S("FFDnew GE").add(ge, cge, where); S("FFDnew GM").add(gm, cgm, where);
    ffhe3new_(&q2, &ge, &gm); models::he3_form_factors(q2, cge, cgm);
    S("FFHE3new GE").add(ge, cge, where); S("FFHE3new GM").add(gm, cgm, where);
  }

  // ---- F1F2new for all SFchoice, targets, suppress ------------------------------
  for (int sfc = 11; sfc <= 19; ++sfc) {
    ctx.flags.unpolarized_sf_choice = sfc;
    sync_commons(ctx);
    for (char t : targets)
      for (int sup = 0; sup < 2; ++sup)
        for (int j = 0; j < 26; ++j)
          for (int i = 0; i < 30; ++i) {
            double x = xg(i), q2 = q2g(j), F1, F2, SP, cF1, cF2, cSP;
            char tt = t;
            int s = sup;
            std::snprintf(where, sizeof where, "SF%d %c sup=%d x=%.6g Q2=%.6g", sfc, t, sup, x, q2);
            f1f2new_(&x, &q2, &tt, &F1, &F2, &SP, &s, 1);
            sf.unpolarized_F1F2(x, q2, t, cF1, cF2, cSP, sup != 0);
            S(std::string("F1F2new F1 ") + t).add(F1, cF1, where);
            S(std::string("F1F2new F2 ") + t).add(F2, cF2, where);
            S(std::string("F1F2new SIGNP ") + t).add(SP, cSP, where);
          }
  }
  ctx.flags.unpolarized_sf_choice = 11;
  sync_commons(ctx);

  // ---- sek_me / A1new --------------------------------------------------------------
  for (int ia1 = 4; ia1 <= 6; ++ia1) {
    ctx.flags.dis_A1_model_code = ia1;
    sync_commons(ctx);
    for (char t : targets)
      for (int j = 0; j < 26; ++j)
        for (int i = 0; i < 30; ++i) {
          double x = xg(i), q2 = q2g(j), sp = 0.3, a1 = -9, csp = 0.3, ca1 = -9;
          char tt = t;
          std::snprintf(where, sizeof where, "IA1=%d %c x=%.6g Q2=%.6g", ia1, t, x, q2);
          a1new_(&x, &q2, &tt, &sp, &a1, 1);
          sf.dis_A1(x, q2, t, csp, ca1);
          S(std::string("A1new A1 ") + t).add(a1, ca1, where);
          S(std::string("A1new SIGNP ") + t).add(sp, csp, where);
          if (ia1 == 4) {
            double w2 = 0.939 * 0.939 + q2 * (1 / x - 1), sp2 = 0.3, a, da, csp2 = 0.3, cda, caa;
            sek_me_(&w2, &q2, &tt, &sp2, &a, &da, 1);
            sf.dis_A1_fit(w2, q2, t, csp2, caa, cda);
            S(std::string("sek_me A1 ") + t).add(a, caa, where);
            S(std::string("sek_me delA1 ") + t).add(da, cda, where);
          }
        }
  }
  ctx.flags.dis_A1_model_code = 4;
  sync_commons(ctx);

  // ---- G2TW3new --------------------------------------------------------------------
  for (int ip = 1; ip <= 3; ++ip)
    for (char t : targets)
      for (int j = 0; j < 26; ++j)
        for (int i = 0; i < 30; ++i) {
          double x = xg(i), q2 = q2g(j), m = -5, cm = -5;
          char tt = t;
          int ipp = ip;
          g2tw3new_(&x, &q2, &tt, &ipp, &m, 1);
          StructureFunctions2012::g2_twist3(x, q2, t, ip, cm);
          std::snprintf(where, sizeof where, "IP=%d %c x=%.6g Q2=%.6g", ip, t, x, q2);
          S("G2TW3new").add(m, cm, where);
        }

  // ---- G1G2DIS for IPOL 1..7 ----------------------------------------------------------
  for (int ipol = 1; ipol <= 7; ++ipol) {
    ctx.flags.g2_model_code = ipol;
    sync_commons(ctx);
    for (char t : targets)
      for (double a2in : {0.0, 0.05})
        for (int j = 0; j < 26; j += 2)
          for (int i = 0; i < 30; i += 2) {
            double x = xg(i), q2 = q2g(j), th = 7.0;
            double g1, g2, a1 = 0, a2 = a2in, g1f1, ix, cg1, cg2, ca1 = 0, ca2 = a2in, cg1f1, cix;
            char tt = t;
            g1g2dis_(&x, &q2, &th, &tt, &g1, &g2, &a1, &a2, &g1f1, &ix, 1);
            sf.dis_g1g2(x, q2, th, t, cg1, cg2, ca1, ca2, cg1f1, cix);
            std::snprintf(where, sizeof where, "IPOL=%d %c A2in=%g x=%.6g Q2=%.6g", ipol, t, a2in, x, q2);
            const std::string p = "G1G2DIS ";
            S(p + "G1").add(g1, cg1, where); S(p + "G2").add(g2, cg2, where);
            S(p + "A1").add(a1, ca1, where); S(p + "A2").add(a2, ca2, where);
            S(p + "G1F1").add(g1f1, cg1f1, where); S(p + "IX").add(ix, cix, where);
          }
  }
  ctx.flags.g2_model_code = 1;
  sync_commons(ctx);

  // ---- G1G2new for AsymChoice 11..15 -----------------------------------------------
  for (int ac = 11; ac <= 15; ++ac) {
    ctx.flags.resonance_asymmetry_choice = ac;
    sync_commons(ctx);
    for (char t : targets)
      for (int j = 0; j < 26; ++j)
        for (int i = 0; i < 30; ++i) {
          double x = xg(i), q2 = q2g(j), th = 7.0, g1, g2, a1, a2, cg1, cg2, ca1, ca2;
          char tt = t;
          g1g2new_(&x, &q2, &th, &tt, &g1, &g2, &a1, &a2, 1);
          sf.polarized_g1g2(x, q2, th, t, cg1, cg2, ca1, ca2);
          std::snprintf(where, sizeof where, "AC=%d %c x=%.6g Q2=%.6g", ac, t, x, q2);
          const std::string p = std::string("G1G2new ") + t + " ";
          S(p + "G1").add(g1, cg1, where); S(p + "G2").add(g2, cg2, where);
          S(p + "A1").add(a1, ca1, where); S(p + "A2").add(a2, ca2, where);
        }
  }
  ctx.flags.resonance_asymmetry_choice = 11;
  sync_commons(ctx);

  // ---- Yoni and DSFs directly ------------------------------------------------------
  for (int yi = 1; yi <= 3; ++yi)
    for (int j = 0; j < 26; j += 3)
      for (int i = 0; i < 30; i += 2) {
        double x = xg(i), q2 = q2g(j);
        int y = yi, sup = 0;
        std::snprintf(where, sizeof where, "YI=%d x=%.6g Q2=%.6g", yi, x, q2);
        for (char t : {'P', 'N'}) {
          double o[7], c[7];
          char tt = t;
          yoni_(&x, &q2, &tt, &y, &o[0], &o[1], &o[2], &o[3], &o[4], &o[5], &o[6], &sup, 1);
          sf.smeared_nucleon(x, q2, t, yi, c[0], c[1], c[2], c[3], c[4], c[5], c[6], false);
          const char* nm[7] = {"F1", "F2", "R", "g1", "g2", "A1", "A2"};
          for (int k = 0; k < 7; ++k) S(std::string("Yoni ") + t + " " + nm[k]).add(o[k], c[k], where);
        }
        double o[7], c[7];
        dsfs_(&x, &q2, &y, &o[0], &o[1], &o[2], &o[3], &o[4], &o[5], &o[6], &sup);
        sf.deuteron_structure_functions(x, q2, yi, c[0], c[1], c[2], c[3], c[4], c[5], c[6], false);
        const char* nm[7] = {"F1", "F2", "R", "G1", "G2", "A1", "A2"};
        for (int k = 0; k < 7; ++k) S(std::string("DSFs ") + nm[k]).add(o[k], c[k], where);
      }

  // ---- ELASnew and Pauli suppression -------------------------------------------------
  {
    double z = 1, a = 2, kf = 0.05;
    int iopt = 1;
    q_e_vanorden_initnew_(&z, &a, &kf, &iopt);
    sf.van_orden_init(1, 2, 0.05, 1);
  }
  const char* etarg[5] = {"NH3", "ND3", "LID", "HE3", "NEU"};
  const double emass[5] = {0.938272, 1.87561339, 1.87561339, 2.80841, 0.938272};
  for (double pf : {0.05, 0.17}) {
    ctx.run_constants.fermi_momentum = pf;
    sync_commons(ctx);
    for (int ip = 1; ip <= 4; ++ip)
      for (int k = 0; k < 5; ++k)
        for (int itail = 1; itail <= 2; ++itail)
          for (int j = 0; j < 60; ++j) {
            double q2 = 0.005 * std::pow(1.12, j), e0 = 5.7, m = emass[k];
            if (ip == 4 && j % 6) continue;  // Van Orden is slow
            int iff = 20, cif = 20, ipa = ip, it = itail;
            double w1 = -1, w2 = -1, g1 = -1, g2 = -1, cw1 = -1, cw2 = -1, cg1 = -1, cg2 = -1;
            char tt[3] = {etarg[k][0], etarg[k][1], etarg[k][2]};
            elasnew_(&iff, &ipa, &q2, &e0, tt, &it, &m, &w1, &w2, &g1, &g2, 3);
            sf.elastic_structure_functions(cif, ip, q2, e0, etarg[k], itail, m, cw1, cw2, cg1, cg2);
            std::snprintf(where, sizeof where, "%s IPAULI=%d ITAIL=%d PF=%g Q2=%.6g", etarg[k], ip, itail, pf, q2);
            S("ELASnew W1").add(w1, cw1, where); S("ELASnew W2").add(w2, cw2, where);
            S("ELASnew G1").add(g1, cg1, where); S("ELASnew G2").add(g2, cg2, where);
            S("ELASnew IFFMOD").add(iff, cif, where);
          }
  }
  ctx.run_constants.fermi_momentum = 0.05;
  sync_commons(ctx);

  // ---- INELnew (unpolarized+polarized, and polarized only) -------------------------
  for (int mode = 0; mode < 2; ++mode) {
    ctx.flags.do_unpolarized = (mode == 0);
    sync_commons(ctx);
    for (char t : targets)
      for (int j = 0; j < 24; ++j)
        for (int i = 0; i < 24; ++i) {
          if (t == 'D' && ((i % 3) || (j % 3))) continue;  // deuteron (Yoni) is slow
          double E = 5.7, th = 4.0 + 1.0 * j, EP = 0.4 + i * 0.22;
          if (EP >= E) continue;
          double w1, w2, g1, g2, cw1, cw2, cg1, cg2;
          char tt = t;
          inelnew_(&E, &EP, &th, &tt, &w1, &w2, &g1, &g2, 1);
          sf.inelastic_structure_functions(E, EP, th, t, cw1, cw2, cg1, cg2);
          std::snprintf(where, sizeof where, "mode=%d %c E=%g EP=%.6g TH=%g", mode, t, E, EP, th);
          const std::string p = std::string("INELnew ") + t + " ";
          S(p + "W1").add(w1, cw1, where); S(p + "W2").add(w2, cw2, where);
          S(p + "G1").add(g1, cg1, where); S(p + "G2").add(g2, cg2, where);
        }
  }

  std::printf("\n");
  int bad = 0;
  for (auto& [n, s] : stats) {
    s.print();
    if (!s.ok()) ++bad;
  }
  std::printf("%s\n", bad ? "RESULT: FAIL" : "RESULT: PASS");
  return bad ? 1 : 0;
}
