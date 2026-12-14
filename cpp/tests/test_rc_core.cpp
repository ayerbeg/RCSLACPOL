/*
 * test_rc_core.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Unit/integration validation of the RC core against the Fortran oracle:
//   numerics::adaptive_simpson vs QUADMO1        (util_opt3.f)
//   numerics::RungeKuttaQuadrature vs ODEINT_EX1    (util_opt3.f)
//   rc::brems/eloss_prob/gamma/depolarization vs eloss_prob.f
//   InternalRC::spence / sigmar (whole sigmarNEW.f chain, all PRINPLOT outputs)
//   ExternalRC::extern1new/extern2new/extern1/extern2 (externnew.f, extern.f)
// Both implementations keep their own SAVEd state (integrand caches, model tables); the
// test drives them through the same call sequence, so results must agree bit for bit.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "compare.hpp"
#include "oracle.hpp"
#include "rcslacpol/core/context.hpp"
#include "rcslacpol/models/sf2012.hpp"
#include "rcslacpol/numerics/runge_kutta.hpp"
#include "rcslacpol/numerics/adaptive_simpson.hpp"
#include "rcslacpol/rc/eloss.hpp"
#include "rcslacpol/rc/external_rc.hpp"
#include "rcslacpol/rc/internal_rc.hpp"

using namespace rcslacpol;

namespace {
std::map<std::string, cmp::Stat> stats;
cmp::Stat& S(const std::string& n) { return stats.try_emplace(n, n, 0.0).first->second; }
char where[256];

// ---- test integrands with the Fortran FUNCT(X,DUM,RESULT) signature ----------------
int g_fun = 0;
std::vector<double> g_xs_f, g_xs_c;
double testf(double x) {
  switch (g_fun) {
    case 0: return std::sin(x) * std::exp(-x);
    case 1: return 1.0 / std::sqrt(x + 1e-3);
    case 2: return 1.0 / ((x - 0.3) * (x - 0.3) + 1e-4);
    case 3: return x * x * x - 2.0 * x;
    default: return std::exp(-50.0 * x * x) * std::cos(7.0 * x);
  }
}
extern "C" void ftest(double* x, double* dum, double* res) {
  g_xs_f.push_back(*x);
  *res = testf(*x);
}

void sync_commons(const Context& c) {
  const Flags& f = c.flags;
  instructl_ = {f.internal_peaking, f.do_polarized, f.do_unpolarized, f.legacy_nmc, f.suppress_resonances, f.legacy_bodek1, f.legacy_error, f.radiators_minus_5pct, f.radiators_plus_5pct,
                f.external_cut_test, f.external_Z_test, f.tails_on, f.external_peaking, f.beam_depolarization, f.multi_soft_photons};
  instructi_ = {f.unpolarized_model_code, f.g2_model_code, f.form_factor_model_code, f.pauli_suppression_code, f.polarized_resonance_code, f.dis_A1_model_code, f.external_code, f.resonance_asymmetry_choice, f.unpolarized_sf_choice};
  const RunConstants& r = c.run_constants;
  radconst_ = {r.target_mass, r.lepton_mass, r.alpha_over_pi, r.charge_u_squared, r.charge_d_squared, r.target_mass2, r.lepton_mass2, r.muon_mass2, r.tau_mass2, r.pion_threshold_MX2, r.pi_squared, r.integration_tolerance, r.ode_first_step, r.ode_min_step, r.fermi_momentum};
}
void sync_fix(const rc::InternalRC& in) {
  std::memcpy(radvarfix2_.poltype, in.point.polarization_type.data(), 4);
  std::memcpy(radvarfix2_.lepton, in.point.lepton.data(), 4);
  std::memcpy(radvarfix2_.targ, in.point.target.data(), 3);
  radvarfix3_.PL = in.point.lepton_polarization;
  radvarfix3_.PN = in.point.target_polarization;
  radvarfix3_.XCUT = in.point.x_cut;
  radvarfix3_.TS_ALPHA = in.point.target_spin_theta;
  radvarfix3_.TS_BETA = in.point.target_spin_phi;
  radvarfix3_.SCAT_PHIR = in.point.scattering_phi;
  info_.external = in.in_external_rc;
  info_.next = in.slot;
}

void compare_pp(const std::string& tag, const rc::InternalRC& in, int n) {
  const auto& p = in.results;
  const PrinPlotC& F = prinplot_;
  const int i = n - 1;
// fortran = /PRINPLOT/ name (also the test label), cpp = PointResults member
#define CMP(fortran, cpp) S(tag + " " #fortran).add(F.fortran[i], p.cpp[n], where)
  CMP(SIGA, born_unpol); CMP(SIGP, born_pol); CMP(SIGELTAILA, elastic_tail_unpol);
  CMP(SIGELTAILP, elastic_tail_pol); CMP(SIGQTAILA, quasielastic_tail_unpol);
  CMP(SIGQTAILP, quasielastic_tail_pol); CMP(SIGINTAILA, inelastic_tail_unpol);
  CMP(SIGINTAILP, inelastic_tail_pol); CMP(SIGRADA, radiated_unpol); CMP(SIGRADP, radiated_pol);
  CMP(DVR, delta_vr); CMP(DELTA_I, delta_internal_unpol); CMP(DELTP_I, delta_internal_pol);
  CMP(A0, asym_born); CMP(ARAD_I, asym_radiated_internal); CMP(RAT1_I, ratio_born_over_radiated_internal);
  CMP(RAT2, tail_fraction_unpol); CMP(RAT3, tail_fraction_pol); CMP(ADIFF_I, asym_difference_internal);
  CMP(X, x); CMP(Y, y);
#undef CMP
}

struct Config {
  std::string name, targ, poltype;
  bool intpeaking, multisoft, tail_on, fl_pol, fl_unpol;
  int ipol, ipauli;
  double pfermi, xcut;
};

double ep_of_w2(double E, double th_deg, double W2) {
  const double M = 0.938272, s2 = std::pow(std::sin(th_deg * M_PI / 360.0), 2);
  return (M * M + 2 * M * E - W2) / (2 * M + 4 * E * s2);
}
}  // namespace

int main(int argc, char** argv) {
  const std::string base = argc > 1 ? argv[1] : ".";
  const bool quick = argc > 2 && std::string(argv[2]) == "quick";
  cmp::enter_fresh_run_dir(base, RCSLACPOL_TESTDATA);
  const auto t0 = std::chrono::steady_clock::now();

  // ---- 1. QUADMO ----------------------------------------------------------------------
  for (g_fun = 0; g_fun < 5; ++g_fun)
    for (double eps : {1e-3, 1e-4, 1e-6, 1e-9}) {
      double lo = (g_fun == 3) ? 2.0 : 0.0, hi = (g_fun == 3) ? -1.0 : (g_fun == 0 ? 5.0 : 1.0);
      if (g_fun == 4) lo = -1.0;
      double ans_f = 0, e = eps;
      int nl_f = 0, nl_c = 0;
      g_xs_f.clear();
      g_xs_c.clear();
      quadmo1_(&ans_f, ftest, &lo, &hi, &e, &nl_f);
      const double ans_c = numerics::adaptive_simpson(
          [](double x) {
            g_xs_c.push_back(x);
            return testf(x);
          },
          lo, hi, eps, nl_c);
      std::snprintf(where, sizeof where, "fun=%d eps=%g nevals F=%zu C=%zu", g_fun, eps, g_xs_f.size(), g_xs_c.size());
      S("QUADMO answer").add(ans_f, ans_c, where);
      S("QUADMO nlvl").add(nl_f, nl_c, where);
      S("QUADMO #evals").add(double(g_xs_f.size()), double(g_xs_c.size()), where);
      for (size_t k = 0; k < std::min(g_xs_f.size(), g_xs_c.size()); ++k) S("QUADMO x sequence").add(g_xs_f[k], g_xs_c[k], where);
    }

  // ---- 2. ODEINT_EX1 (cache of OPT_DERIVS_EXT1 is shared: same call sequence) --------
  {
    numerics::RungeKuttaQuadrature ode;
    for (g_fun = 0; g_fun < 5; ++g_fun)
      for (double eps : {5e-5, 3e-6}) {
        double lo = (g_fun == 3) ? 2.0 : 0.01, hi = (g_fun == 3) ? -1.0 : (g_fun == 0 ? 5.0 : 1.0);
        double y_f = 0, e = eps, h1 = 0.01, hmin = 1e-30;
        int nvar = 1, nok, nbad;
        odeint_ex1_(&y_f, &nvar, &lo, &hi, &e, &h1, &hmin, &nok, &nbad, ftest, rkqc_ex1_);
        const double y_c = ode.integrate([](double x) { return testf(x); }, 0.0, lo, hi, eps, h1, hmin);
        std::snprintf(where, sizeof where, "fun=%d eps=%g", g_fun, eps);
        S("ODEINT_EX1 answer").add(y_f, y_c, where);
      }
  }

  // ---- 3. eloss_prob.f, SPENCE ----------------------------------------------------------
  for (double z : {1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 13.0, 14.0, 26.0}) {
    for (int i = 0; i < 60; ++i) {
      double y = 1e-6 * std::pow(1.3, i);
      if (y >= 1) break;
      double fz_f = 0, b_f = 0, fz_c = 0, b_c = 0, zz = z;
      const double rf = brems_(&y, &zz, &fz_f, &b_f);
      const double rc = rc::bremsstrahlung_spectrum(y, z, fz_c, b_c);
      std::snprintf(where, sizeof where, "Z=%g y=%g", z, y);
      S("BREMS").add(rf, rc, where); S("BREMS FZ").add(fz_f, fz_c, where); S("BREMS B").add(b_f, b_c, where);
      for (double t : {1e-4, 0.01, 0.05}) {
        double e0 = 5.0, e = e0 * (1 - y), tt = t;
        int ion = 0;
        const double pf = eloss_prob_(&e0, &e, &tt, &zz, &ion);
        rc::BremsstrahlungConstants bc;
        const double pc = rc::energy_loss_probability(e0, e, t, z, false, bc);
        S("ELOSS_PROB").add(pf, pc, where);
        S("ELOSS_PROB /B_ELOSS/ FZ").add(b_eloss_.FZ, bc.F_Z, where);
        S("ELOSS_PROB /B_ELOSS/ BZ").add(b_eloss_.BZ, bc.b, where);
        S("DEPOLARIZATION").add(depolarization_(&e0, &e, &zz), rc::bremsstrahlung_depolarization(e0, e, z), where);
      }
    }
  }
  radconst_.PI2 = 3.141592654 * 3.141592654;  // as set by GETREADY
  for (int i = 0; i < 200; ++i) {
    double x = -3.0 + 0.0301 * i, xx = x;
    std::snprintf(where, sizeof where, "x=%g", x);
    S("GAMMA (eloss_prob.f)").add(gamma_(&xx), rc::gamma_function_polynomial(x), where);
    double s = -50.0 + 0.5 * i;
    if (s == 0) continue;
    for (double sx : {s, 1.0 / s, s / 51.0}) {
      double sxx = sx;
      std::snprintf(where, sizeof where, "x=%g", sx);
      S("SPENCE").add(spence_(&sxx), rc::InternalRC::spence(sx, radconst_.PI2), where);
    }
  }

  // ---- 4. SIGMAR (sigmarNEW.f) ----------------------------------------------------------
  Context ctx;
  ctx.flags.g2_model_code = 1;
  ctx.flags.dis_A1_model_code = 4;
  ctx.flags.unpolarized_sf_choice = 11;
  ctx.flags.resonance_asymmetry_choice = 11;
  ctx.flags.polarized_resonance_code = 1;
  ctx.flags.form_factor_model_code = 20;
  ctx.flags.beam_depolarization = true;
  ctx.run_constants.integration_tolerance = 1.0e-4;
  ctx.run_constants.ode_first_step = 0.01;
  ctx.run_constants.ode_min_step = 1.0e-30;
  models::StructureFunctions2012 sf(ctx, ".");
  rc::InternalRC in(ctx, sf);
  rc::ExternalRC ex(ctx, in);
  in.point.lepton = "ELEC";
  in.point.lepton_polarization = -1.0;
  in.point.target_polarization = 1.0;

  std::vector<Config> cfgs = {
      {"NEU  peak", "NEU", "LONG", true, false, true, true, true, 1, 2, 0.0, 1.0},  // first: M=0 at GETREADY(1)
      {"NH3  peak", "NH3", "LONG", true, false, true, true, true, 1, 2, 0.0, 1.0},
      {"NH3  full", "NH3", "LONG", false, false, true, true, true, 1, 2, 0.0, 1.0},
      {"NH3  peak TRAN ms", "NH3", "TRAN", true, true, true, true, true, 1, 2, 0.0, 1.0},
      {"NH3  peak TRAN ipol5", "NH3", "TRAN", true, false, true, true, true, 5, 2, 0.0, 1.0},
      {"NH3  peak notail", "NH3", "LONG", true, false, false, false, true, 1, 2, 0.0, 0.8},
      {"NH3  full notail", "NH3", "LONG", false, false, false, false, true, 1, 2, 0.0, 0.8},
      {"HE3  peak", "HE3", "LONG", true, false, true, true, true, 1, 2, 0.17, 1.0},
      {"HE3  full ms", "HE3", "LONG", false, true, true, true, true, 1, 3, 0.17, 1.0},
      {"ND3  peak", "ND3", "LONG", true, false, true, true, true, 1, 2, 0.05, 1.0},
      {"LID  peak ipauli4", "LID", "LONG", true, false, true, true, true, 1, 4, 0.05, 1.0},
  };
  struct Kin { double E, th; };
  std::vector<Kin> kins = {{5.735, 15.0}, {5.735, 35.0}, {48.35, 5.5}, {29.1, 10.5}};
  std::vector<double> w2s = {0.95, 1.3, 1.9, 3.0, 6.0};
  if (quick) {
    cfgs.resize(3);
    kins.resize(2);
  }
  int npt = 0;
  for (const auto& c : cfgs) {
    const auto tc = std::chrono::steady_clock::now();
    ctx.flags.internal_peaking = c.intpeaking;
    ctx.flags.multi_soft_photons = c.multisoft;
    ctx.flags.tails_on = c.tail_on;
    ctx.flags.do_polarized = c.fl_pol;
    ctx.flags.do_unpolarized = c.fl_unpol;
    ctx.flags.g2_model_code = c.ipol;
    ctx.flags.pauli_suppression_code = c.ipauli;
    ctx.run_constants.fermi_momentum = c.pfermi;
    in.point.target = c.targ;
    in.point.polarization_type = c.poltype;
    in.point.x_cut = c.xcut;
    sync_commons(ctx);
    if (c.ipauli == 4) {
      double zf = 1, af = 2, kf = c.pfermi;
      int io = 1;
      q_e_vanorden_initnew_(&zf, &af, &kf, &io);
      sf.van_orden_init(1.0, 2.0, c.pfermi, 1);
    }
    // ND3/LID/HE3 deuteron models are slow: fewer points
    const bool slow = (c.targ == "ND3" || c.targ == "LID");
    for (const auto& k : kins) {
      for (double w2 : w2s) {
        if (slow && w2 != 1.3 && w2 != 3.0) continue;
        const double EP = ep_of_w2(k.E, k.th, w2);
        if (EP < 0.3) continue;
        ++npt;
        in.slot = 1 + (npt % 499);
        in.in_external_rc = false;
        sync_fix(in);
        double E = k.E, ep = EP, th = k.th;
        std::snprintf(where, sizeof where, "%s E=%g th=%g W2=%g", c.name.c_str(), E, th, w2);
        const double rf = sigmar_(&E, &ep, &th);
        const double rcpp = in.sigma_radiated(k.E, EP, k.th);
        const std::string tag = "SIGMAR[" + c.targ + "]";
        S(tag + " return").add(rf, rcpp, where);
        compare_pp(tag, in, in.slot);
        S("/RADCONST/ M").add(radconst_.M, ctx.run_constants.target_mass, where);
        S("/RADCONST/ MPITHR").add(radconst_.MPITHR, ctx.run_constants.pion_threshold_MX2, where);
        S("/INSTRUCTi/ IFFMOD").add(instructi_.iffmod, ctx.flags.form_factor_model_code, where);
        S("/RADVARFIX3/ W2").add(radvarfix3_.W2, in.point.W2, where);
        S("/RADVARFIX3/ TR").add(radvarfix3_.TR, in.point.t_r, where);
      }
    }
    std::printf("  config %-22s done in %6.1f s\n", c.name.c_str(),
                std::chrono::duration<double>(std::chrono::steady_clock::now() - tc).count());
    std::fflush(stdout);
  }

  // ---- 5. external RC (externnew.f IEXTERNAL=2, extern.f IEXTERNAL=1) -------------------
  struct ExtCase { std::string name, targ; bool extpeak, tail_on, fl_pol, fl_unpol; int iext; double tb, ta; double E, th, w2, xcut; };
  std::vector<ExtCase> ecs = {
      {"E2N peak unpol", "NH3", true, true, false, true, 2, 0.026, 0.044, 48.35, 5.5, 3.0, 1.0},
      {"E2N peak pol", "NH3", true, true, true, false, 2, 0.026, 0.044, 48.35, 5.5, 3.0, 1.0},
      {"E2N peak notail", "NH3", true, false, false, true, 2, 0.026, 0.044, 48.35, 5.5, 3.0, 0.8},
      {"E1N unpol", "NH3", true, true, false, true, 2, 0.0, 0.044, 5.735, 25.0, 2.5, 1.0},
      {"E1N pol", "NH3", true, true, true, false, 2, 0.0, 0.044, 5.735, 25.0, 2.5, 1.0},
      {"E2N peak eg1b pol", "NH3", true, true, true, false, 2, 0.01, 0.02, 5.735, 25.0, 1.8, 1.0},
      {"E2N full unpol", "NH3", false, true, false, true, 2, 0.026, 0.044, 29.1, 10.5, 4.0, 1.0},
      {"E2N full pol", "NH3", false, true, true, false, 2, 0.026, 0.044, 29.1, 10.5, 4.0, 1.0},
      {"E2 (old) peak unpol", "NH3", true, true, false, true, 1, 0.026, 0.044, 48.35, 5.5, 3.0, 1.0},
      {"E1 (old) unpol", "NH3", true, true, false, true, 1, 0.0, 0.044, 5.735, 25.0, 2.5, 1.0},
  };
  if (quick) ecs.resize(2);
  for (const auto& e : ecs) {
    const auto tc = std::chrono::steady_clock::now();
    ctx.flags.internal_peaking = true;
    ctx.flags.multi_soft_photons = false;
    ctx.flags.external_peaking = e.extpeak;
    ctx.flags.tails_on = e.tail_on;
    ctx.flags.do_polarized = e.fl_pol;
    ctx.flags.do_unpolarized = e.fl_unpol;
    ctx.flags.g2_model_code = 1;
    ctx.flags.pauli_suppression_code = 2;
    ctx.flags.external_code = e.iext;
    in.point.target = e.targ;
    in.point.polarization_type = "LONG";
    in.point.x_cut = e.xcut;
    in.slot = 500;
    in.in_external_rc = true;
    sync_commons(ctx);
    sync_fix(in);
    const double EP = ep_of_w2(e.E, e.th, e.w2);
    kinlist_ = {e.E, EP, e.th, 0.0, 7.0, e.xcut};
    ex.kin = {e.E, EP, e.th, 0.0, 7.0, e.xcut};
    double tb = e.tb, ta = e.ta, af = 0, ac = 0;
    if (e.iext == 2) {
      if (tb > 0) { extern2new_(&tb, &ta, &af); ac = ex.sigma_external_new(e.tb, e.ta); }
      else { extern1new_(&ta, &af); ac = ex.sigma_external_new_after_only(e.ta); }
    } else {
      if (tb > 0) { extern2_(&tb, &ta, &af); ac = ex.sigma_external_old(e.tb, e.ta); }
      else { extern1_(&ta, &af); ac = ex.sigma_external_old_after_only(e.ta); }
    }
    std::snprintf(where, sizeof where, "%s E=%g th=%g W2=%g", e.name.c_str(), e.E, e.th, e.w2);
    S("EXTERN answer").add(af, ac, where);
    S("EXTERN /KINLIST/ E").add(kinlist_.E, ex.kin.E_vertex, where);
    S("EXTERN /B_ELOSS/ FZ").add(b_eloss_.FZ, ex.brems_constants.F_Z, where);
    std::printf("  external %-22s F=%.10e C=%.10e  (%5.1f s)\n", e.name.c_str(), af, ac,
                std::chrono::duration<double>(std::chrono::steady_clock::now() - tc).count());
    std::fflush(stdout);
  }

  std::printf("total time %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  std::vector<const cmp::Stat*> v;
  for (auto& [k, s] : stats) v.push_back(&s);
  int bad = 0;
  for (auto* s : v) { s->print(); if (!s->ok()) ++bad; }
  std::printf("%s\n", bad ? "RESULT: FAIL" : "RESULT: PASS");
  return bad ? 1 : 0;
}
