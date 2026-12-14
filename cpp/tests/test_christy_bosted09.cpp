/*
 * test_christy_bosted09.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Unit validation of ChristyBosted09 (F1F209.f, f1f209_dr.f) against the Fortran oracle.
#include <cstdio>
#include <string>

#include "compare.hpp"
#include "oracle.hpp"
#include "rcslacpol/models/christy_bosted09.hpp"

using rcslacpol::models::ChristyBosted09;

int main(int argc, char** argv) {
  cmp::enter_data_dir(argc, argv);
  ChristyBosted09 std09(ChristyBosted09::Variant::Standard), dr09(ChristyBosted09::Variant::DR);
  cmp::Stat sEmc("FITEMC", 0), sP1("christy507 F1", 0), sPR("christy507 R", 0), sPT("christy507 sigT", 0);
  struct NZ { double Z, A; const char* name; };
  const NZ nuc[] = {{1, 1, "p"}, {0, 1, "n"}, {1, 2, "d"}, {2, 3, "3He"}, {7, 14, "14N"}, {3, 6, "6Li"}};
  std::vector<cmp::Stat> st;
  for (const char* v : {"std", "dr"})
    for (auto& n : nuc)
      for (const char* q : {"IN09 F1", "IN09 F2", "IN09 R", "QE09 F1", "QE09 F2"})
        st.emplace_back(std::string(v) + " " + n.name + " " + q, 0.0);
  char where[160];
  for (int iq = 0; iq < 40; ++iq) {
    const double q2 = 0.03 * std::pow(1.16, iq);  // 0.03 .. 9.7
    for (int iw = 0; iw < 90; ++iw) {
      const double w2 = 0.6 + iw * 0.1;  // 0.6 .. 9.5
      std::snprintf(where, sizeof where, "Q2=%.6g W2=%.6g", q2, w2);
      if (w2 > 1.16) {
        double a = w2, b = q2, F1, R, T, L, cF1, cR, cT, cL;
        christy507_(&a, &b, &F1, &R, &T, &L);
        std09.christy507(w2, q2, cF1, cR, cT, cL);
        sP1.add(F1, cF1, where); sPR.add(R, cR, where); sPT.add(T, cT, where);
      }
      int k = 0;
      for (int ivar = 0; ivar < 2; ++ivar) {
        ChristyBosted09& m = ivar ? dr09 : std09;
        for (auto& n : nuc) {
          double Z = n.Z, A = n.A, q = q2, w = w2, F1, F2, rc = -7.0, cF1, cF2, crc = -7.0;
          if (ivar) f1f2in09dr_(&Z, &A, &q, &w, &F1, &F2, &rc); else f1f2in09_(&Z, &A, &q, &w, &F1, &F2, &rc);
          m.inelastic_F1F2(n.Z, n.A, q2, w2, cF1, cF2, crc);
          std::string wh = std::string(where) + " " + n.name;
          st[k++].add(F1, cF1, wh); st[k++].add(F2, cF2, wh); st[k++].add(rc, crc, wh);
          double qF1, qF2, cqF1, cqF2;
          if (ivar) f1f2qe09dr_(&Z, &A, &q, &w, &qF1, &qF2); else f1f2qe09_(&Z, &A, &q, &w, &qF1, &qF2);
          m.quasielastic_F1F2(n.Z, n.A, q2, w2, cqF1, cqF2);
          st[k++].add(qF1, cqF1, wh); st[k++].add(qF2, cqF2, wh);
        }
      }
    }
  }
  for (int ia : {3, 4, 6, 12, 14, 27, 56, 197})
    for (int ix = 0; ix < 400; ++ix) {
      float x = 0.001f + ix * 0.0025f, a = static_cast<float>(ia);
      int g;
      bool cg;
      std::snprintf(where, sizeof where, "x=%.6g A=%d", x, ia);
      sEmc.add(fitemc_(&x, &a, &g), ChristyBosted09::fitemc(x, a, cg), where);
    }
  std::printf("test_christy_bosted09: F1F209 / f1f209_dr (C++ vs Fortran oracle)\n");
  std::vector<const cmp::Stat*> all{&sEmc, &sP1, &sPR, &sPT};
  for (auto& s : st) all.push_back(&s);
  int bad = 0;
  for (auto* s : all) { s->print(); if (!s->ok()) ++bad; }
  std::printf("%s\n", bad ? "RESULT: FAIL" : "RESULT: PASS");
  return bad ? 1 : 0;
}
