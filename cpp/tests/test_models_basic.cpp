/*
 * test_models_basic.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Unit validation: R1998, DR1998, rdcorr, SIGMATOT_PARAM (ALLM 2007) vs Fortran oracle.
#include <cstdio>
#include <string>

#include "compare.hpp"
#include "oracle.hpp"
#include "rcslacpol/models/allm07.hpp"
#include "rcslacpol/models/r1998.hpp"

using namespace rcslacpol::models;

int main(int argc, char** argv) {
  const std::string dir = cmp::enter_data_dir(argc, argv);
  cmp::Stat sR("R1998.R", 0), sdR("R1998.dR", 0), sG("R1998.goodfit", 0), sD("DR1998", 0);
  cmp::Stat sRd("rdcorr", 0);
  cmp::Stat sS1("ALLM sigtot (flag 1)", 0), sE1("ALLM esigtot (flag 1)", 0), sF1("ALLM F2 (flag 1)", 0),
      sW1("ALLM W2 out (flag 1)", 0);
  cmp::Stat sS2("ALLM sigtot (flag 2)", 0), sF2("ALLM F2 (flag 2)", 0), sX2("ALLM x out (flag 2)", 0),
      sS0("ALLM sigtot (Q2=0)", 0);

  Allm07 allm(dir);
  char where[128];
  for (int ix = 0; ix < 120; ++ix) {
    const double x = 0.001 + ix * 0.0083;
    for (int iq = 0; iq < 80; ++iq) {
      const double q2 = 0.01 * std::pow(1.09, iq);  // 0.01 .. ~9e1
      std::snprintf(where, sizeof where, "x=%.5g Q2=%.5g", x, q2);
      double fx = x, fq2 = q2, fr, fdr; int fg;
      r1998_(&fx, &fq2, &fr, &fdr, &fg);
      const auto c = r1998(x, q2);
      sR.add(fr, c.R, where); sdR.add(fdr, c.dR, where); sG.add(fg != 0, c.in_fit_range, where);
      sD.add(dr1998_(&fx, &fq2), dr1998(x, q2), where);

      // ALLM, flag 1 (x,Q2 input)
      double ax = x, aq = q2, aw = 0, st, est, f2, ef2; int fl = 1;
      sigmatot_param_(&ax, &aq, &aw, &fl, &st, &est, &f2, &ef2);
      const auto a = allm.evaluate(x, q2, 0.0, 1);
      sS1.add(st, a.sigma_tot, where); sE1.add(est, a.sigma_tot_error, where); sF1.add(f2, a.F2, where);
      sW1.add(aw, a.W2, where);
    }
  }
  for (int iw = 0; iw < 200; ++iw) {
    const double w2 = 0.9 + iw * 0.05;
    double fw = w2, fq = 1.0, drd; rdcorr_(&fw, &fq, &drd);
    std::snprintf(where, sizeof where, "W2=%.5g", w2);
    sRd.add(drd, rdcorr(w2, 1.0), where);
    for (int iq = 0; iq < 40; ++iq) {
      const double q2 = 0.05 * std::pow(1.15, iq);
      std::snprintf(where, sizeof where, "W2=%.5g Q2=%.5g", w2, q2);
      double ax = 0, aq = q2, aw = w2, st, est, f2, ef2; int fl = 2;
      sigmatot_param_(&ax, &aq, &aw, &fl, &st, &est, &f2, &ef2);
      const auto a = allm.evaluate(0.0, q2, w2, 2);
      sS2.add(st, a.sigma_tot, where); sF2.add(f2, a.F2, where); sX2.add(ax, a.x, where);
    }
    double ax = 0, aq = 0, aw = w2 + 1.0, st, est, f2, ef2; int fl = 2;
    sigmatot_param_(&ax, &aq, &aw, &fl, &st, &est, &f2, &ef2);
    sS0.add(st, allm.evaluate(0.0, 0.0, w2 + 1.0, 2).sigma_tot, where);
  }
  std::printf("test_models_basic: R1998, rdcorr, ALLM07 (C++ vs Fortran oracle)\n");
  return cmp::summary({&sR, &sdR, &sG, &sD, &sRd, &sS1, &sE1, &sF1, &sW1, &sS2, &sF2, &sX2, &sS0});
}
