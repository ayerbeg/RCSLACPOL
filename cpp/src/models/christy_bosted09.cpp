/*
 * christy_bosted09.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: F1F209.f, f1f209_dr.f (Fortran RCSLACPOL, 2012 version)
 *                  (M. E. Christy, P. E. Bosted)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Port of F1F209.f and f1f209_dr.f (Christy-Bosted 2009).  Line numbers in comments
// refer to the original F1F209.f.  All arithmetic in double precision (the Translation guide).
#include "rcslacpol/models/christy_bosted09.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/models/r1998.hpp"  // rdcorr

namespace rcslacpol::models {

using fc::ipow;

namespace {
#include "christy_bosted09_tables.inc"

// Fortran 1-based access helpers for the generated 0-based tables.
inline double xvald0(int i) { return XVALD0[i - 1]; }
inline double P(int i) { return PARCORR[i]; }  // P(0:23)

// MAX(0.0, x) with a single-precision 0.0 and REAL*8 x: gfortran promotes to REAL*8.
inline double max0(double x) { return std::max(0.0, x); }
}  // namespace

ChristyBosted09::ChristyBosted09(Variant v) : v_(v) { init_resmodd_table(); }

// ---------------------------------------------------------------------------------
// RESMODD first-call block (lines 970-1129): sigr(iw,i) for W = 0.001*(iw+0.5).
// ---------------------------------------------------------------------------------
void ChristyBosted09::init_resmodd_table() {
  sigr_.assign(5001, std::array<double, 8>{});
  const double mp = 0.9382727, mpi = 0.135, meta = 0.547;
  const double mp2 = mp * mp;
  double br[8][3];
  const double br1[8] = {0, 1.0, 0.5, 0.65, 0.65, 0.4, 0.65, 0.6};
  const double ang[8] = {0, 1., 0., 2., 3., 0., 1., 3.};
  double x0[8];
  for (int i = 1; i <= 7; ++i) { br[i][1] = br1[i]; x0[i] = 0.215; }
  x0[1] = 0.1446;
  for (int i = 1; i <= 7; ++i) br[i][2] = 1. - br[i][1];
  double mass[8], intwidth[8];
  for (int i = 1; i <= 6; ++i) mass[i] = XVAL0_RESMODD[i - 1];
  for (int i = 1; i <= 6; ++i) intwidth[i] = XVAL0_RESMODD[6 + i - 1];
  mass[7] = 1.9341;
  intwidth[7] = 0.380;

  for (int iw = 1073; iw <= 5000; ++iw) {
    const double w = 0.001 * (iw + 0.5);  // (single precision in the Fortran)
    const double w2 = ipow<2>(w);
    const double k = (w2 - mp2) / 2. / mp;
    const double kcm = (w2 - mp2) / 2. / w;
    const double epicm = (w2 + ipow<2>(mpi) - mp2) / 2. / w;
    const double ppicm = std::sqrt(max0(ipow<2>(epicm) - ipow<2>(mpi)));
    const double epi2cm = (w2 + ipow<2>(2. * mpi) - mp2) / 2. / w;
    const double ppi2cm = std::sqrt(max0(ipow<2>(epi2cm) - ipow<2>(2. * mpi)));
    const double eetacm = (w2 + meta * meta - mp2) / 2. / w;
    const double petacm = std::sqrt(max0(ipow<2>(eetacm) - ipow<2>(meta)));
    for (int i = 1; i <= 7; ++i) {
      const double kr = (ipow<2>(mass[i]) - mp2) / 2. / mp;
      const double kcmr = (ipow<2>(mass[i]) - mp2) / 2. / mass[i];
      const double epicmr = (ipow<2>(mass[i]) + ipow<2>(mpi) - mp2) / 2. / mass[i];
      const double ppicmr = std::sqrt(max0(ipow<2>(epicmr) - ipow<2>(mpi)));
      const double epi2cmr = (ipow<2>(mass[i]) + ipow<2>(2. * mpi) - mp2) / 2. / mass[i];
      const double ppi2cmr = std::sqrt(max0(ipow<2>(epi2cmr) - ipow<2>(2. * mpi)));
      const double eetacmr = (ipow<2>(mass[i]) + meta * meta - mp2) / 2. / mass[i];
      const double petacmr = std::sqrt(max0(ipow<2>(eetacmr) - ipow<2>(meta)));
      const double pwid1 = intwidth[i] * std::pow(ppicm / ppicmr, 2. * ang[i] + 1.) *
                           std::pow((ipow<2>(ppicmr) + ipow<2>(x0[i])) / (ipow<2>(ppicm) + ipow<2>(x0[i])), ang[i]);
      double pwid2;
      if (i != 2) {
        pwid2 = intwidth[i] * std::pow(ppi2cm / ppi2cmr, 2. * ang[i] + 4.) *
                std::pow((ipow<2>(ppi2cmr) + ipow<2>(x0[i])) / (ipow<2>(ppi2cm) + ipow<2>(x0[i])), ang[i] + 2.) *
                w / mass[i];
      } else {
        pwid2 = intwidth[2] * std::pow(petacm / petacmr, 2. * ang[i] + 1.) *
                std::pow((ipow<2>(petacmr) + ipow<2>(x0[i])) / (ipow<2>(petacm) + ipow<2>(x0[i])), ang[i]);
      }
      double pgam = ipow<2>(kcm / kcmr) * (ipow<2>(kcmr) + ipow<2>(x0[i])) / (ipow<2>(kcm) + ipow<2>(x0[i]));
      pgam = intwidth[i] * pgam;
      const double width = br[i][1] * pwid1 + br[i][2] * pwid2;
      sigr_[iw][i] = width * pgam / (ipow<2>(w2 - ipow<2>(mass[i])) + ipow<2>(mass[i] * width)) * kr / k * kcmr /
                     kcm / intwidth[i];
    }
  }
}

// RESMODD (lines 932-1226), per-call part.  xval is always XVALD0 in RCSLACPOL.
double ChristyBosted09::resmodd(double w2, double q2) const {
  const double mp = 0.9382727, mpi = 0.135;
  const double mp2 = mp * mp;
  const double pi = 3.141593;
  const double alpha = 1. / 137.036;  // (single precision in the Fortran)
  if (w2 < 1.07327 * 1.07327 || w2 > 25 || q2 < 0.0 || q2 > 11.0) {
    std::printf(" error, q2 or w2 out of range%8.3f%8.3f\n", w2, q2);
    return 0.0;
  }
  double rescoef[7][5], nr_coef[3][5], height[8];
  int num = 12;
  for (int i = 1; i <= 6; ++i)
    for (int j = 1; j <= 4; ++j) rescoef[i][j] = xvald0(++num);
  for (int i = 1; i <= 2; ++i)
    for (int j = 1; j <= 4; ++j) nr_coef[i][j] = xvald0(++num);
  // gfortran vectorises this loop (2 lanes, libmvec pow): pairs (1,2), (3,4), (5,6).
  double pw[7];
  const double base = 1. + q2 / 0.91;
  for (int i = 1; i <= 6; i += 2) fc::pow_simd2(base, rescoef[i][4], base, rescoef[i + 1][4], pw[i], pw[i + 1]);
  for (int i = 1; i <= 6; ++i)
    height[i] = rescoef[i][1] * (1. + rescoef[i][2] * q2 / (1. + rescoef[i][3] * q2)) / pw[i];
  const double dip = 1. / ipow<2>(1. + q2 / 0.91);
  height[7] = xvald0(49) * dip;
  const int iw = static_cast<int>(1000. * std::sqrt(w2));
  double sig_res = 0.;
  for (int i = 1; i <= 7; ++i) sig_res = sig_res + ipow<2>(height[i]) * sigr_[iw][i];
  sig_res = sig_res * std::sqrt(w2);
  double sig_nr = 0.;
  double xpr = 1. + (w2 - ipow<2>(mp + mpi)) / (q2 + 0.05);
  xpr = 1. / xpr;
  const double w = std::sqrt(w2);
  const double wdif = w - (mp + mpi);
  for (int i = 1; i <= 2; ++i)
    sig_nr = sig_nr + (nr_coef[i][1] * std::pow(wdif, static_cast<double>(2 * i + 1) / 2.)) /
                          std::pow(q2 + nr_coef[i][2], nr_coef[i][3] + nr_coef[i][4] * q2 + xvald0(44 + i) * ipow<2>(q2));
  sig_nr = sig_nr * xpr;
  const double sig = sig_res + sig_nr;
  double F1 = sig * (w2 - mp2) / 8. / pi / pi / alpha / 0.3894e3;
  if (v_ == Variant::DR) F1 = F1 * (1. + 0.0009 * w2 * w2 * std::sqrt(w2));
  return F1;
}

// christy507 (lines 1230-1290)
void ChristyBosted09::christy507(double w2, double q2, double& F1, double& R, double& sigt, double& sigl) const {
  const double mp = .9382727;
  const double mp2 = mp * mp;
  const double pi = 3.141593;
  const double alpha = 1. / 137.036;
  double xval1[51], xvalL[51];
  for (int i = 1; i <= 50; ++i) {
    xval1[i] = XVAL_CHRISTY507[i - 1];
    xvalL[i] = XVAL_CHRISTY507[50 + i - 1];
    if (i <= 12) xvalL[i] = xval1[i];
  }
  xvalL[43] = xval1[47];
  xvalL[44] = xval1[48];
  xvalL[50] = xval1[50];
  sigt = resmod507(1, w2, q2, xval1);
  sigl = resmod507(2, w2, q2, xvalL);
  F1 = sigt * (w2 - mp2) / 8. / pi / pi / alpha / 0.3894e3;
  R = sigl / sigt;
}

// RESMOD507 (lines 1292-1577)
double ChristyBosted09::resmod507(int sf, double w2, double q2, const double* xval) const {
  const double mp = 0.9382727, mpi = 0.135, meta = 0.547;
  const double mp2 = mp * mp;
  const double W = std::sqrt(w2), w = W;
  const double wdif1 = w - (mp + mpi);
  double m0 = 0.125;
  if (sf == 2) m0 = xval[49];
  const double q20 = (sf == 1) ? double(0.05) : double(0.125);
  const double br1[8] = {0, 1.0, 0.45, 0.65, 0.65, 0.4, 0.65, 0.50};
  const double br3[8] = {0, 0.0, 0.45, 0.0, 0.0, 0.1, 0.0, 0.0};
  double br2[8];
  for (int i = 1; i <= 7; ++i) br2[i] = 1. - br1[i] - br3[i];
  const double ang[8] = {0, 1., 0., 2., 3., 0., 1., 3.};
  double x0[8];
  for (int i = 1; i <= 7; ++i) x0[i] = 0.215;
  x0[1] = xval[50];
  const double xb = q2 / (q2 + w2 - mp2);
  double xpr1 = 1. + (w2 - ipow<2>(mp + mpi)) / (q2 + q20);
  xpr1 = 1. / xpr1;
  const double t = std::log(std::log((q2 + m0) / (0.330 * 0.330)) / std::log(m0 / (0.330 * 0.330)));
  const double k = (w2 - mp2) / 2. / mp;
  const double kcm = (w2 - mp2) / 2. / w;
  const double epicm = (w2 + ipow<2>(mpi) - mp2) / 2. / w;
  const double ppicm = std::sqrt(max0(ipow<2>(epicm) - ipow<2>(mpi)));
  const double epi2cm = (w2 + ipow<2>(2. * mpi) - mp2) / 2. / w;
  const double ppi2cm = std::sqrt(max0(ipow<2>(epi2cm) - ipow<2>(2. * mpi)));
  const double eetacm = (w2 + meta * meta - mp2) / 2. / w;
  const double petacm = std::sqrt(max0(ipow<2>(eetacm) - ipow<2>(meta)));

  double mass[8], intwidth[8], width[8], kr[8], kcmr[8], pgam[8];
  int num = 0;
  for (int i = 1; i <= 6; ++i) mass[i] = xval[++num];
  for (int i = 1; i <= 6; ++i) { intwidth[i] = xval[++num]; width[i] = intwidth[i]; }
  if (sf == 2) { mass[7] = xval[43]; intwidth[7] = xval[44]; }
  else { mass[7] = xval[47]; intwidth[7] = xval[48]; }
  width[7] = intwidth[7];

  for (int i = 1; i <= 7; ++i) {
    kr[i] = (ipow<2>(mass[i]) - mp2) / 2. / mp;
    kcmr[i] = (ipow<2>(mass[i]) - mp2) / 2. / mass[i];
    const double epicmr = (ipow<2>(mass[i]) + ipow<2>(mpi) - mp2) / 2. / mass[i];
    const double ppicmr = std::sqrt(max0(ipow<2>(epicmr) - ipow<2>(mpi)));
    const double epi2cmr = (ipow<2>(mass[i]) + ipow<2>(2. * mpi) - mp2) / 2. / mass[i];
    const double ppi2cmr = std::sqrt(max0(ipow<2>(epi2cmr) - ipow<2>(2. * mpi)));
    const double eetacmr = (ipow<2>(mass[i]) + meta * meta - mp2) / 2. / mass[i];
    const double petacmr = std::sqrt(max0(ipow<2>(eetacmr) - ipow<2>(meta)));
    const double pwid1 = intwidth[i] * std::pow(ppicm / ppicmr, 2. * ang[i] + 1.) *
                         std::pow((ipow<2>(ppicmr) + ipow<2>(x0[i])) / (ipow<2>(ppicm) + ipow<2>(x0[i])), ang[i]);
    double pwid2 = intwidth[i] * std::pow(ppi2cm / ppi2cmr, 2. * ang[i] + 4.) *
                   std::pow((ipow<2>(ppi2cmr) + ipow<2>(x0[i])) / (ipow<2>(ppi2cm) + ipow<2>(x0[i])), ang[i] + 2);
    pwid2 = W / mass[i] * pwid2;
    double pwid3 = 0.;
    if (i == 2 || i == 5)
      pwid3 = intwidth[i] * std::pow(petacm / petacmr, 2. * ang[i] + 1.) *
              std::pow((ipow<2>(petacmr) + ipow<2>(x0[i])) / (ipow<2>(petacm) + ipow<2>(x0[i])), ang[i]);
    pgam[i] = ipow<2>(kcm / kcmr[i]) * (ipow<2>(kcmr[i]) + ipow<2>(x0[i])) / (ipow<2>(kcm) + ipow<2>(x0[i]));
    pgam[i] = intwidth[i] * pgam[i];
    width[i] = br1[i] * pwid1 + br2[i] * pwid2 + br3[i] * pwid3;
  }

  double rescoef[7][5], height[8], nr_coef[4][5];
  for (int i = 1; i <= 6; ++i) {
    for (int j = 1; j <= 4; ++j) rescoef[i][j] = xval[++num];
    if (sf == 1)
      height[i] = rescoef[i][1] * (1. + rescoef[i][2] * q2 / (1. + rescoef[i][3] * q2)) /
                  std::pow(1. + q2 / 0.91, rescoef[i][4]);
    else
      height[i] = rescoef[i][1] * q2 / (1. + rescoef[i][2] * q2) * std::exp(-1. * rescoef[i][3] * q2);
    height[i] = height[i] * height[i];
  }
  if (sf == 2) height[7] = xval[45] * q2 / (1. + xval[46] * q2) * std::exp(-1. * xval[47] * q2);
  else height[7] = xval[49] / (1. + q2 / 0.91);  // (..)**1. folded to (..) by gcc
  height[7] = height[7] * height[7];
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 4; ++j) nr_coef[i][j] = xval[++num];

  double sig_res = 0.0;
  for (int i = 1; i <= 7; ++i) {
    double s = width[i] * pgam[i] / (ipow<2>(w2 - ipow<2>(mass[i])) + ipow<2>(mass[i] * width[i]));
    s = height[i] * kr[i] / k * kcmr[i] / kcm * s / intwidth[i];
    sig_res = sig_res + s;
  }
  sig_res = sig_res * w;

  double sig_nr = 0.;
  if (sf == 1) {
    for (int i = 1; i <= 2; ++i) {
      const double h_nr = nr_coef[i][1] /
                          std::pow(q2 + nr_coef[i][2], nr_coef[i][3] + nr_coef[i][4] * q2 + xval[44 + i] * ipow<2>(q2));
      sig_nr = sig_nr + h_nr * std::pow(wdif1, static_cast<double>(2 * i + 1) / 2.);
    }
    sig_nr = sig_nr * xpr1;
  } else if (sf == 2) {
    const int i = 1;
    sig_nr = sig_nr + nr_coef[i][1] * std::pow(1. - xpr1, nr_coef[i][3] + nr_coef[i][2] * t) / (1. - xb) /
                          (q2 + q20) * std::pow(q2 / (q2 + q20), nr_coef[i][4]) *
                          std::pow(xpr1, xval[41] + xval[42] * t);
  }
  return sig_res + sig_nr;
}

// pind (lines 667-771)
void ChristyBosted09::pind(double w2, double q2, double& F1, double& R, double& sigt, double& sigl) const {
  const double am = 0.9383, amd = 1.8756;
  const double nu = (w2 - ipow<2>(am) + q2) / 2. / am;
  const double qv = std::sqrt(ipow<2>(nu) + q2);
  F1 = 0.; R = 0.; sigt = 0.; sigl = 0.;
  const double thr = (v_ == Variant::DR) ? double(4.0) : double(1.30);
  double F1p, Rp, sigtp, siglp;
  if (w2 > thr) {
    for (int ism = 1; ism <= 20; ++ism) {
      const double w2p = ipow<2>(amd + nu - std::sqrt(ipow<2>(am) + AVP2_20[ism - 1])) - ipow<2>(qv) +
                         2. * qv * AVPZ20[ism - 1] - AVP2_20[ism - 1];
      if (w2p > 1.155) {
        christy507(w2p, q2, F1p, Rp, sigtp, siglp);
        sigt = sigt + sigtp * FYD20[ism - 1] / 10.;
        sigl = sigl + siglp * FYD20[ism - 1] / 10.;
        F1 = F1 + F1p * FYD20[ism - 1] / 10.;
      }
    }
  } else {
    for (int ism = 1; ism <= 200; ++ism) {
      const double pz = -1. + 0.01 * (ism - 0.5);  // (single precision in the Fortran)
      const double w2p = ipow<2>(amd + nu - std::sqrt(ipow<2>(am) + AVP2_200[ism - 1])) - ipow<2>(qv) +
                         2. * qv * pz - AVP2_200[ism - 1];
      if (w2p > 1.155) {
        christy507(w2p, q2, F1p, Rp, sigtp, siglp);
        sigt = sigt + sigtp * FYD200[ism - 1] / 100.;
        sigl = sigl + siglp * FYD200[ism - 1] / 100.;
        F1 = F1 + F1p * FYD200[ism - 1] / 100.;
      }
    }
  }
  if (sigt != 0.) R = sigl / sigt;
}

// mec (lines 1665-1681), f1 only
double ChristyBosted09::mec_f1(double q2, double w2) const {
  const double am = 0.9383;
  const double w = std::sqrt(w2);
  const double nu = (w2 - ipow<2>(am) + q2) / 2. / am;
  return xvald0(1) * std::exp(-ipow<2>(w - xvald0(2)) / xvald0(3)) /
         std::pow(1. + std::max(double(0.3), q2) / xvald0(4), xvald0(5)) * std::pow(nu, xvald0(6));
}

// resd (lines 774-880)
double ChristyBosted09::resd(double q2, double w2) const {
  const double am = 0.9383, amd = 1.8756;
  const double nu = (w2 - ipow<2>(am) + q2) / 2. / am;
  const double qv = std::sqrt(ipow<2>(nu) + q2);
  double F1 = 0.;
  const double thr = (v_ == Variant::DR) ? double(4.0) : double(1.30);
  if (w2 > thr) {
    for (int ism = 1; ism <= 20; ++ism) {
      const double w2p = ipow<2>(amd + nu - std::sqrt(ipow<2>(am) + AVP2_20[ism - 1])) - ipow<2>(qv) +
                         2. * qv * AVPZ20[ism - 1] - AVP2_20[ism - 1];
      if (w2p > 1.155) F1 = F1 + resmodd(w2p, q2) * FYD20[ism - 1] / 10.;
    }
  } else {
    for (int ism = 1; ism <= 200; ++ism) {
      const double pz = -1. + 0.01 * (ism - 0.5);
      const double w2p = ipow<2>(amd + nu - std::sqrt(ipow<2>(am) + AVP2_200[ism - 1])) - ipow<2>(qv) +
                         2. * qv * pz - AVP2_200[ism - 1];
      if (w2p > 1.155) F1 = F1 + resmodd(w2p, q2) * FYD200[ism - 1] / 100.;
    }
  }
  F1 = F1 + mec_f1(q2, w2);  // usemec = .true.
  return F1;
}

// MEC2009 (lines 303-351)
double ChristyBosted09::mec2009(double z, double a, double q2, double w2) const {
  const double am = 0.9383;
  if (w2 <= 0.0) return 0.0;
  const double w = std::sqrt(w2);
  const double nu = (w2 - ipow<2>(am) + q2) / 2. / am;
  const double x = q2 / (2.0 * am * nu);
  if (a < 2.5) return 0.0;
  double p18 = P(18);
  if (a > 2.5 && a < 3.5) p18 = 70;
  if (a > 3.5 && a < 4.5) p18 = 170.;
  if (a > 4.5) p18 = 215.;
  if (a > 20.) p18 = 235.;
  if (a > 50.) p18 = 230.;
  double f1 = P(0) * std::exp(-ipow<2>(w - P(1)) / (P(2))) /
              (std::pow(1.0 + std::max(double(0.3), q2) / P(3), P(4))) * std::pow(nu, P(5)) *
              (1.0 + p18 * std::pow(a, 1.0 + P(19) * x));
  if (f1 <= 1.0E-9) f1 = 0.0;
  return f1;
}

// FITEMC (lines 1582-1663).  REAL*4 function with REAL*4 arguments in the Fortran.
double ChristyBosted09::fitemc(double X, double A, bool& in_fit_range) {
  static const double ALPHA_COEF[9] = {-6.98871401e-02, 2.18888887e+00, -2.46673765e+01,
                                       1.45290967e+02,  -4.97236711e+02, 1.01312929e+03,
                                       -1.20839250e+03, 7.75766802e+02,  -2.05872410e+02};
  static const double C_COEF[3] = {1.69029097e-02, 1.80889367e-02, 5.04268396e-03};
  if (A < 2.5) return 1.;
  double X_U = 0.;
  if ((X > 0.70) || (X < 0.0085)) {
    if (X < 0.0085) X_U = .0085;
    if (X > 0.70) X_U = 0.70;
    in_fit_range = false;
  } else {
    X_U = X;
    in_fit_range = true;
  }
  // X_U**I with loop index I: gfortran emits calls to libgcc __powisf2 (checked in the
  // oracle disassembly), same multiplication order in fc::powi_rt.
  double LN_C = C_COEF[0];
  for (int I = 1; I <= 2; ++I) LN_C = LN_C + C_COEF[I] * fc::powi_rt(std::log(X_U), I);
  const double C = std::exp(LN_C);
  double ALPHA = ALPHA_COEF[0];
  for (int I = 1; I <= 8; ++I) ALPHA = ALPHA + ALPHA_COEF[I] * fc::powi_rt(X_U, I);
  return C * std::pow(A, ALPHA);
}

// F1F2IN09 (lines 92-300) and F1F2IN09dr
void ChristyBosted09::inelastic_F1F2(double Z, double A, double qsq, double wsq, double& F1, double& F2, double& rc) {
  const double PM = 0.93828;  // REAL*4 in the Fortran
  const int IA = static_cast<int>(A);
  const double nu = (wsq - PM * PM + qsq) / 2. / PM;  // (pm**2 in single precision in the Fortran)
  const double qv = std::sqrt(ipow<2>(nu) + qsq);
  const double W = std::sqrt(wsq);  // NaN for wsq<0 as in Fortran
  double x = qsq / (2.0 * PM * nu);
  if (wsq <= 0.0) x = 0.0;
  double W1 = 0., W2 = 0.;
  double F1p = 0, F1d = 0, sigt = 0, sigl = 0;
  double fr = 0.0;
  if (v_ == Variant::DR) fr = rdcorr(wsq, qsq);

  if (IA < 2 && wsq > 1.155) {
    christy507(wsq, qsq, F1p, rc, sigt, sigl);
    if (Z < 0.5) {
      F1d = resmodd(wsq, qsq);
      if (v_ == Variant::DR) {
        const double F1n = F1d * 2.0 - F1p;
        rc = rc * (1. + fr) * (1. + F1n / F1p) - rc;
        rc = rc * F1p / F1n;
        F1p = F1n;
      } else {
        F1p = F1d * 2.0 - F1p;
      }
    }
    W1 = F1p / PM;
    W2 = W1 * (1. + rc) / (1. + ipow<2>(nu) / qsq);
  }
  if (IA == 2) {
    double F1c;
    pind(wsq, qsq, F1c, rc, sigt, sigl);
    if (v_ == Variant::DR) rc = rc * (1. + fr);
    F1d = resd(qsq, wsq);
    W1 = F1d / PM * 2.0;
    W2 = W1 * (1. + rc) / (1. + ipow<2>(nu) / qsq);
  }
  if (IA > 2) {
    sigt = 0.; sigl = 0.; F1d = 0.; F1p = 0.;
    double kf = 0, es = 0;  // REAL*8 in F1F2IN09
    if (IA == 3) { kf = 0.115; es = 0.001; }
    if (IA > 3) { kf = 0.19; es = 0.017; }
    if (IA > 7) { kf = 0.228; es = 0.020; es = 0.0165; }
    if (IA > 16) { kf = 0.230; es = 0.025; }
    if (IA > 25) { kf = 0.236; es = 0.018; }
    if (IA > 38) { kf = 0.241; es = 0.028; }
    if (IA > 55) { kf = 0.241; es = 0.023; }
    if (IA > 60) { kf = 0.245; es = 0.028; }
    if (IA > 55) es = 0.018;
    const double pf = 0.5 * kf;
    const double DW2DPF = 2. * qv;
    const double dw2des = 2. * (nu + PM);
    double F1pp, sigtp, siglp;
    for (int ism = 1; ism <= 99; ++ism) {
      const double fyuse = FYP99[ism - 1] / 100.;
      const double wsqp = wsq + XXP99[ism - 1] * pf * DW2DPF - es * dw2des;
      if (wsqp > 1.159) {
        christy507(wsqp, qsq, F1pp, rc, sigtp, siglp);
        const double F1dp = resmodd(wsqp, qsq);
        F1d = F1d + F1dp * fyuse;
        F1p = F1p + F1pp * fyuse;
        sigt = sigt + sigtp * fyuse;
        sigl = sigl + siglp * fyuse;
      }
    }
    rc = 0.;
    if (sigt > 0.) rc = sigl / sigt;
    W1 = (2. * Z * F1d + (A - 2. * Z) * (2. * F1d - F1p)) / PM;
    W1 = W1 * (1.0 + P(13) * x + P(14) * ipow<2>(x) + P(15) * ipow<3>(x) + P(16) * ipow<4>(x) + P(17) * ipow<5>(x));
    if (W > 0.0) W1 = W1 * ipow<2>(1.0 + (P(20) * W + P(21) * ipow<2>(W)) / (1.0 + P(22) * qsq));
    const double F1M = mec2009(Z, A, qsq, wsq);
    W1 = W1 + F1M;
    if (wsq > 0.0) rc = rc * (1.0 + P(6) + P(23) * A);
    W2 = W1 * (1. + rc) / (1. + ipow<2>(nu) / qsq);
  }
  const double A4 = static_cast<double>(A);
  const double x4 = static_cast<double>(qsq / 2. / PM / nu);
  bool in_fit_range = false;
  const double emcfac = fitemc(x4, A4, in_fit_range);
  F1 = PM * W1 * emcfac;
  F2 = nu * W2 * emcfac;
}

// F1F2QE09 (lines 353-646) and F1F2QE09dr
void ChristyBosted09::quasielastic_F1F2(double Z, double A, double qsq, double wsq, double& F1, double& F2) {
  const double amp = 0.93828, amd = 1.8756;
  const double RMUP = 2.792782, RMUN = -1.913148;
  const bool dr = (v_ == Variant::DR);
  const double fac = 1.10;  // DR only (REAL*8 fac = 1.10)
  F1 = 0.;
  F2 = 0.;
  const int IA = static_cast<int>(A);
  const double avgN = A - Z;
  if (IA == 1) return;
  const double wsql = (wsq - ipow<2>(amp)) * fac + ipow<2>(amp);
  const double nu = (wsq - ipow<2>(amp) + qsq) / 2. / amp;
  const double nuloc = dr ? (wsql - ipow<2>(amp) + qsq) / 2. / amp : nu;
  if (nu <= 0.0 || qsq < 0.) return;
  const double TAU = qsq / 4.0 / ipow<2>(amp);
  const double qv = std::sqrt(ipow<2>(nu) + qsq);
  const double qvl = dr ? std::sqrt(ipow<2>(nuloc) + qsq) : qv;

  const double Q = std::sqrt(qsq);
  const double Q3 = qsq * Q;
  const double Q4 = ipow<2>(qsq);
  double GEP = 1. / (1. + 0.14 * Q + 3.01 * qsq + 0.02 * Q3 + 1.20 * Q4 + 0.32 * ipow<5>(Q));
  double GMP = RMUP * GEP;
  double GMN = RMUN / (1. - 1.74 * Q + 9.29 * qsq - 7.63 * Q3 + 4.63 * Q4);
  const double GEN = 1.25 * RMUN * TAU / (1. + 18.3 * TAU) / ipow<2>(1. + qsq / 0.71);
  if (dr) {
    GMN = (1. + 0.3321 * qsq * qsq / (qsq * qsq + 0.9937)) * (1. - 0.1038 * qsq) * GMN;
    GMP = RMUP / (1. - 0.29940 * Q + 5.65622 * qsq - 5.57350 * Q3 + 6.31574 * Q4 - 1.77642 * Q4 * Q +
                  0.30100 * Q4 * qsq);
    GEP = 1. / (1. - 0.31453 * Q + 7.15389 * qsq - 14.42166 * Q3 + 23.33935 * Q4 - 14.67906 * Q4 * Q +
                 4.03066 * Q4 * qsq);
  }

  double kf = 0., Es = 0.;  // REAL*4 in F1F2QE09
  if (IA == 2) { kf = 0.085; Es = 0.0022; }
  if (IA == 3) { kf = 0.115; Es = 0.001; }
  if (IA > 3) { kf = 0.19; Es = 0.017; }
  if (IA > 7) { kf = 0.228; Es = 0.020; Es = 0.0165; }
  if (IA > 16) { kf = 0.230; Es = 0.025; }
  if (IA > 25) { kf = 0.236; Es = 0.018; }
  if (IA > 38) { kf = 0.241; Es = 0.028; }
  if (IA > 55) { kf = 0.241; Es = 0.023; }
  if (IA > 60) { kf = 0.245; Es = 0.028; }
  if (IA > 55) Es = 0.018;

  double PAULI_SUP2;
  if ((qv > 2. * kf) || (IA == 1)) PAULI_SUP2 = 1.0;
  else PAULI_SUP2 = 0.75 * (qv / kf) * (1.0 - (ipow<2>(qv / kf)) / 12.);
  const double PAULI_SUP1 = PAULI_SUP2;

  // REAL*4 intermediates in the Fortran (double here)
  const double kappa = qv / 2. / amp;
  const double lam = nu / 2. / amp;
  const double lamp = lam - Es / 2. / amp;
  const double taup = ipow<2>(kappa) - ipow<2>(lamp);
  const double squigglef = std::sqrt(1. + ipow<2>(kf / amp)) - 1.;
  if (1. + lamp <= 0.) return;
  if (taup * (1. + taup) <= 0.) return;
  const double psi = (lam - TAU) / std::sqrt(squigglef) /
                    std::sqrt((1. + lam) * TAU + kappa * std::sqrt(TAU * (1. + TAU)));
  const double psip = (lamp - taup) / std::sqrt(squigglef) /
                     std::sqrt((1. + lamp) * taup + kappa * std::sqrt(taup * (1. + taup)));
  const double nuL = ipow<2>(TAU / ipow<2>(kappa));
  const double nuT = TAU / 2. / ipow<2>(kappa);
  const double GM2bar = PAULI_SUP1 * (Z * ipow<2>(GMP) + avgN * ipow<2>(GMN));
  const double GE2bar = PAULI_SUP2 * (Z * ipow<2>(GEP) + avgN * ipow<2>(GEN));
  const double W1bar = TAU * GM2bar;
  (void)W1bar;
  const double W2bar = (GE2bar + TAU * GM2bar) / (1. + TAU);
  const double Delta = squigglef * (1. - ipow<2>(psi)) *
                      (std::sqrt(TAU * (1. + TAU)) / kappa + squigglef / 3. * (1. - ipow<2>(psi)) * TAU / ipow<2>(kappa));
  const double GL = ipow<2>(kappa) / TAU * (GE2bar + Delta * W2bar) / 2. / kappa /
                   (1. + squigglef * (1. + ipow<2>(psi)) / 2.);
  double GT = (2. * TAU * GM2bar + Delta * W2bar) / 2. / kappa / (1. + squigglef * (1. + ipow<2>(psi)) / 2.);
  GT = std::max(0., GT);

  double FY = 1.5576 / (1. + 1.7720 * 1.7720 * ipow<2>(psip + 0.3014)) / (1. + std::exp(-2.4291 * psip)) / kf;

  if (IA == 2) {
    double pz = (qsq - 2. * amp * nuloc) / 2. / qvl;
    int izz = static_cast<int>((pz + 1.0) / 0.01) + 1;
    izz = std::min(200, std::max(1, izz));
    const int izznom = izz;
    const double dpz = AVP2_200[izznom - 1] / 2. / qvl;
    const int izdif = static_cast<int>(dpz * 150.);
    double dwmin = 1.E6;
    int izzmin = 0;
    double w2p = 0;
    const int iend = std::min(200, std::max(1, izznom + izdif));
    for (int izp = izznom; izp <= iend; ++izp) {
      pz = -1. + 0.01 * (izp - 0.5);
      w2p = ipow<2>(amd + nuloc - amp) - ipow<2>(qvl) + 2. * qvl * pz - AVP2_200[izp - 1];
      if (std::fabs(w2p - ipow<2>(amp)) > dwmin) break;  // goto 11
      if (std::fabs(w2p - ipow<2>(amp)) < dwmin) { dwmin = std::fabs(w2p - ipow<2>(amp)); izzmin = izp; }
    }
    izz = std::min(199, std::max(2, izzmin));
    const double pznom = -1. + 0.01 * (izz - 0.5);
    dwmin = 1.E6;
    for (int izp = 1; izp <= 19; ++izp) {
      pz = pznom - 0.01 + 0.001 * izp;
      w2p = ipow<2>(amd + nuloc - amp) - ipow<2>(qvl) + 2. * qvl * pz - AVP2_200[izz - 1];
      if (std::fabs(w2p - ipow<2>(amp)) < dwmin) { dwmin = std::fabs(w2p - ipow<2>(amp)); pzmin_ = pz; }
    }
    if (dwmin >= 1.e6 || std::fabs(pznom - pzmin_) > 0.01)
      std::printf(" error in dwmin,pzmin%4d%4d%4d%7.3f%7.3f%7.3f%7.3f%7.3f%7.3f\n", izznom, izzmin, izz, qsq, wsq,
                  w2p, dwmin / 1.e6, pzmin_, pznom);
    if (pzmin_ < pznom)
      FY = FYD200[izz - 1] - (FYD200[izz - 2] - FYD200[izz - 1]) * (pzmin_ - pznom) / 0.01;
    else
      FY = FYD200[izz - 1] + (FYD200[izz] - FYD200[izz - 1]) * (pzmin_ - pznom) / 0.01;
  }

  F2 = nuloc * FY * (nuL * GL + nuT * GT);
  F1 = amp * FY * GT / 2.;
  if (dr) {
    F2 = F2 * std::sqrt(fac);
    F1 = F1 * std::sqrt(fac);
  }
  if (F1 < 0.0) F1 = 0.;
  double R;
  if (nuloc > 0. && F1 > 0.) R = (F2 / nuloc) / (F1 / amp) * (1. + ipow<2>(nuloc) / qsq) - 1.0;
  else R = 0.4 / qsq;

  if (A > 2) {
    const double y = (wsq - ipow<2>(amp)) / qv;
    if (wsq > 0.0) {
      F1 = F1 * (1.0 + P(7) + P(8) * y + P(9) * ipow<2>(y) + P(10) * ipow<3>(y) + P(11) * ipow<4>(y));
      R = R * (1.0 + P(12));
      F2 = nu * F1 / amp * (1. + R) / (1. + ipow<2>(nu) / qsq);
      if (F1 < 0.0) F1 = 0.0;
    }
  }
}

}  // namespace rcslacpol::models
