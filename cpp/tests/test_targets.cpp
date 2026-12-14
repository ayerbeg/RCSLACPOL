/*
 * test_targets.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Unit validation of the target radiator models against the Fortran oracle:
//   RLE143/L143 (inte143.f), RLE155/L/ZEE/L2 (rle155.f), RLEG1/RADXY (rleg1.f),
//   RLEG1B/RADXY1 (rleg1b.f).
// The grids cover all branches (end cap / side wall / hanger / front steps / tail-piece
// flange; EG1 exit window / wall / NMR coil / outside; error exits).  Calls are made in
// the same order for C++ and Fortran so that SAVEd locals evolve identically.
// Requirement: bit-identical results (tolerance 0).
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include "compare.hpp"
#include "rcslacpol/target/radiator_models.hpp"

extern "C" {
void rle143_(double* rada, double* radb, double* r, double* z, double* phib, double* tha,
             double* phia, int* i, int* j, char* holder, std::size_t holder_len);
double l143_(double* tha, double* phib, double* phia, double* r, double* rc);
void rle155_(double* rada, double* radb, double* r, double* z, double* phib, double* tha,
             double* phia, double* xshift, double* yshift, int* i, int* j, int* k, int* pcoil,
             int* dcoil);
double l_(double* tha, double* phib, double* phia, double* r, double* rxy, double* xs, double* ys);
double zee_(double* tha, double* phib, double* phia, double* z, double* r, double* radius,
            double* xs, double* ys);
double l2_(double* tha, double* phib, double* phia, double* z, double* r, double* rxz, double* cl);
void rleg1_(double* rada, double* radb, double* x, double* y, double* z, double* tha, double* phia,
            int* i);
void rleg1b_(double* rada, double* radb, double* x, double* y, double* z, double* tha,
             double* phia, int* i);
double radxy_(double* tha, double* phia, double* x, double* y, double* z, double* zplane);
double radxy1_(double* tha, double* phia, double* x, double* y, double* z, double* zplane);
}

using namespace rcslacpol::target;

int main() {
  const double deg = 3.141592654 / 180.0;
  cmp::Stat s143a("RLE143 RADA", 0), s143b("RLE143 RADB", 0), sl143("L143", 0);
  cmp::Stat s155a("RLE155 RADA", 0), s155b("RLE155 RADB", 0), sl("L", 0), sz("ZEE", 0),
      sl2("L2", 0);
  cmp::Stat sg1a("RLEG1 RADA", 0), sg1b("RLEG1 RADB", 0), sxy("RADXY", 0);
  cmp::Stat sg1ba("RLEG1B RADA", 0), sg1bb("RLEG1B RADB", 0), sxy1("RADXY1", 0);
  char where[256];

  // ---- E143 ----
  {
    const double Rs[] = {0.0, 0.3, 0.6, 1.0, 1.26};
    const double Zs[] = {0.0, 0.4, 0.65, 1.5, 2.9, 3.0};
    const double PHIBs[] = {0.0, 0.7, 2.5, 4.0};
    const double THAs[] = {4.5 * deg, -4.5 * deg, 7.0 * deg, -7.0 * deg, 0.0, 25.0 * deg};
    const double PHIAs[] = {0.0, 0.02, -0.4};
    int cnt = 0;
    for (double R : Rs)
      for (double Z : Zs)
        for (double PHIB : PHIBs)
          for (double THA : THAs)
            for (double PHIA : PHIAs) {
              ++cnt;
              int I = 1 + cnt % 3;  // ND3, NH3, empty (carbon/Al tested below)
              int J = 1 + cnt % 2;
              char H = (cnt % 7 == 0) ? 'T' : 'A';
              double fa = -1, fb = -1, ca = -1, cb = -1;
              rle143_(&fa, &fb, &R, &Z, &PHIB, &THA, &PHIA, &I, &J, &H, 1);
              RadiatorE143::radiation_lengths(ca, cb, R, Z, PHIB, THA, PHIA, I, J, H);
              std::snprintf(where, sizeof where, "R=%g Z=%g PHIB=%g THA=%g PHIA=%g I=%d J=%d %c", R, Z,
                            PHIB, THA, PHIA, I, J, H);
              s143a.add(fa, ca, where);
              s143b.add(fb, cb, where);
              double RC = 1.27 + 0.0127 * (cnt % 2);
              sl143.add(l143_(&THA, &PHIB, &PHIA, &R, &RC), RadiatorE143::path_to_cylinder(THA, PHIB, PHIA, R, RC), where);
            }
    // carbon and aluminium targets, and a few points outside the cell (error exits)
    for (int I : {4, 5})
      for (double Z : {0.1, 0.5, 0.65, 0.7})
        for (double THA : {4.5 * deg, -7.0 * deg}) {
          double R = 0.2, PHIB = 1.0, PHIA = 0.0;
          int J = 1;
          char H = 'A';
          double fa = -1, fb = -1, ca = -1, cb = -1;
          rle143_(&fa, &fb, &R, &Z, &PHIB, &THA, &PHIA, &I, &J, &H, 1);
          RadiatorE143::radiation_lengths(ca, cb, R, Z, PHIB, THA, PHIA, I, J, H);
          s143a.add(fa, ca, "solid");
          s143b.add(fb, cb, "solid");
        }
    for (double R : {1.3}) {
      double Z = 1.0, PHIB = 0.0, THA = 0.1, PHIA = 0.0;
      int I = 2, J = 1;
      char H = 'A';
      double fa = -1, fb = -1, ca = -1, cb = -1;
      rle143_(&fa, &fb, &R, &Z, &PHIB, &THA, &PHIA, &I, &J, &H, 1);
      RadiatorE143::radiation_lengths(ca, cb, R, Z, PHIB, THA, PHIA, I, J, H);
      s143a.add(fa, ca, "outside");
      s143b.add(fb, cb, "outside");
    }
  }

  // ---- E155 ----
  {
    RadiatorE155 rle;
    const double Rs[] = {0.0, 0.4, 0.8, 1.2, 1.31};
    const double Zs[] = {0.0, 0.3, 0.7, 0.8, 1.0, 1.5, 2.5, 2.8, 3.0};
    const double PHIBs[] = {0.0, 1.0, 2.5, 3.5, 5.0};
    const double THAs[] = {2.75 * deg, -2.75 * deg, 5.5 * deg, -5.5 * deg, 10.5 * deg, -10.5 * deg,
                           0.0, 20.0 * deg, 35.0 * deg};
    const double PHIAs[] = {0.0, 0.01, -0.03};
    const double SH[] = {0.0, 0.1, -0.2};
    int cnt = 0;
    for (double R : Rs)
      for (double Z : Zs)
        for (double PHIB : PHIBs)
          for (double THA : THAs)
            for (double PHIA : PHIAs) {
              ++cnt;
              int I = 1 + cnt % 6, J = 1 + cnt % 3, K = 1 + (cnt / 3) % 2;
              int PCOIL = 1 + (cnt / 7) % 5, DCOIL = 1 + (cnt / 5) % 3;
              double XS = SH[cnt % 3], YS = SH[(cnt / 3) % 3];
              // valid geometry for the small solid targets most of the time
              double Ru = (I == 3 || I == 5) ? R * 0.4 : R;
              double Zu = (I == 3 || I == 5) ? 2.4 + Z * 0.2 : ((I == 4 || I == 6) ? 0.78 + Z * 0.2 : Z);
              double fa = -1, fb = -1, ca = -1, cb = -1;
              rle155_(&fa, &fb, &Ru, &Zu, &PHIB, &THA, &PHIA, &XS, &YS, &I, &J, &K, &PCOIL, &DCOIL);
              rle.radiation_lengths(ca, cb, Ru, Zu, PHIB, THA, PHIA, XS, YS, I, J, K, PCOIL, DCOIL);
              std::snprintf(where, sizeof where,
                            "R=%g Z=%g PHIB=%g THA=%g PHIA=%g XS=%g YS=%g I=%d J=%d K=%d PC=%d DC=%d", Ru,
                            Zu, PHIB, THA, PHIA, XS, YS, I, J, K, PCOIL, DCOIL);
              s155a.add(fa, ca, where);
              s155b.add(fb, cb, where);
              double RXY = 1.3564 + 0.05 * (cnt % 3), CL = 3.0;
              sl.add(l_(&THA, &PHIB, &PHIA, &R, &RXY, &XS, &YS), RadiatorE155::path_to_circle(THA, PHIB, PHIA, R, RXY, XS, YS),
                     where);
              sz.add(zee_(&THA, &PHIB, &PHIA, &Z, &R, &RXY, &XS, &YS),
                     RadiatorE155::z_at_radius(THA, PHIB, PHIA, Z, R, RXY, XS, YS), where);
              sl2.add(l2_(&THA, &PHIB, &PHIA, &Z, &R, &RXY, &CL), RadiatorE155::path_to_circle_xz(THA, PHIB, PHIA, Z, R, RXY, CL),
                      where);
            }
    // invalid flags (error exits)
    for (int bad = 0; bad < 3; ++bad) {
      double R = 0.5, Z = 1.0, PHIB = 0.3, THA = 0.05, PHIA = 0.0, XS = 0, YS = 0;
      int I = bad == 0 ? 7 : 2, J = bad == 1 ? 4 : 2, K = bad == 2 ? 3 : 2, PC = 2, DC = 2;
      double fa = -1, fb = -1, ca = -1, cb = -1;
      rle155_(&fa, &fb, &R, &Z, &PHIB, &THA, &PHIA, &XS, &YS, &I, &J, &K, &PC, &DC);
      rle.radiation_lengths(ca, cb, R, Z, PHIB, THA, PHIA, XS, YS, I, J, K, PC, DC);
      s155a.add(fa, ca, "bad flag");
      s155b.add(fb, cb, "bad flag");
    }
  }

  // ---- EG1a / EG1b ----
  for (int variant = 0; variant < 2; ++variant) {
    RadiatorEG1 rle(variant == 1);
    cmp::Stat& sa = variant ? sg1ba : sg1a;
    cmp::Stat& sb = variant ? sg1bb : sg1b;
    cmp::Stat& sx = variant ? sxy1 : sxy;
    const double XYs[] = {0.0, 0.3, -0.5, 0.7};
    const double Zs[] = {-55.5, -55.4, -55.0, -54.8, -54.55, -54.5};
    const double THAs[] = {0.0, 0.05, 0.15, 0.3, 0.6, -0.2};
    const double PHIAs[] = {0.0, 0.03, -0.1};
    int cnt = 0;
    for (double X : XYs)
      for (double Y : XYs)
        for (double Z : Zs)
          for (double THA : THAs)
            for (double PHIA : PHIAs) {
              ++cnt;
              int I = 1 + cnt % 4;
              double Zu = (I == 3) ? -55.5 + (Z + 55.5) * 0.2 : Z;
              double fa = -1, fb = -1, ca = -1, cb = -1;
              if (variant) rleg1b_(&fa, &fb, &X, &Y, &Zu, &THA, &PHIA, &I);
              else rleg1_(&fa, &fb, &X, &Y, &Zu, &THA, &PHIA, &I);
              rle.radiation_lengths(ca, cb, X, Y, Zu, THA, PHIA, I);
              std::snprintf(where, sizeof where, "X=%g Y=%g Z=%g THA=%g PHIA=%g I=%d", X, Y, Zu, THA, PHIA, I);
              sa.add(fa, ca, where);
              sb.add(fb, cb, where);
              double ZP = -46.0 + cnt % 5;
              sx.add(variant ? radxy1_(&THA, &PHIA, &X, &Y, &Zu, &ZP) : radxy_(&THA, &PHIA, &X, &Y, &Zu, &ZP),
                     RadiatorEG1::radius_at_plane(THA, PHIA, X, Y, Zu, ZP), where);
            }
    // the radiation lengths actually used by INTEG1(B): vertex on the axis, THA = 0
    for (double Z : {-55.0, -55.45, -54.55}) {
      double X = 0, Y = 0, THA = 0, PHIA = 0;
      for (int I : {1, 2}) {
        double fa = -1, fb = -1, ca = -1, cb = -1;
        if (variant) rleg1b_(&fa, &fb, &X, &Y, &Z, &THA, &PHIA, &I);
        else rleg1_(&fa, &fb, &X, &Y, &Z, &THA, &PHIA, &I);
        rle.radiation_lengths(ca, cb, X, Y, Z, THA, PHIA, I);
        sa.add(fa, ca, "on axis");
        sb.add(fb, cb, "on axis");
        if (Z == -55.0) std::printf("  %s I=%d z=-55: t_b=%.6f t_a=%.6f\n", variant ? "EG1B" : "EG1A", I, cb, ca);
      }
    }
  }

  return cmp::summary({&s143a, &s143b, &sl143, &s155a, &s155b, &sl, &sz, &sl2, &sg1a, &sg1b, &sxy,
                       &sg1ba, &sg1bb, &sxy1});
}
