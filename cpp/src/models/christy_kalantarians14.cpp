/*
 * christy_kalantarians14.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: newSFs.f (Fortran RCSLACPOL, 2021 version; S. E. Kuhn, file of
 *                  1/19/2026): RESCSP, DISP, RESCSN, RESMODP, RESMODN
 *                  (fits of M. E. Christy and N. Kalantarians, 2014)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Line numbers refer to fortran/src/newSFs.f (Kuhn's 2021 file with the package fixes).
#include "rcslacpol/models/christy_kalantarians14.hpp"

#include <algorithm>
#include <cmath>

#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/models/allm07.hpp"  // allm97_F2
#include "rcslacpol/models/r1998.hpp"   // r1990

namespace rcslacpol::models {

using fc::ipow;

namespace {
#include "christy_kalantarians14_tables.inc"

// Split the 100 parameters into the transverse (xval1) and longitudinal (xvalL) sets
// (RESCSP lines 1630-1637, RESCSN lines 1781-1788).  Arrays are 1-based.
void split_parameters(const double* xv, double* xval1, double* xvalL) {
  for (int i = 1; i <= 50; ++i) {
    xval1[i] = xv[i - 1];
    xvalL[i] = xv[50 + i - 1];
    if (i <= 12) xvalL[i] = xval1[i];  // same masses and widths for L as for T
  }
  xvalL[43] = xval1[47];
  xvalL[44] = xval1[48];
  xvalL[50] = xval1[50];
}

// The c.m. kinematics of cb09::resonance_kinematics for a nucleon of mass mn (RESMODN).
// Same order of operations as the Fortran.
cb09::ResonanceKinematics kinematics(double m, double m2, double mn, double mn2) {
  using cb09::eta_mass;
  using cb09::pion_mass;
  cb09::ResonanceKinematics r;
  r.k_lab = (m2 - mn2) / 2. / mn;
  r.k_cm = (m2 - mn2) / 2. / m;
  const double e_pi = (m2 + ipow<2>(pion_mass) - mn2) / 2. / m;
  r.p_pi = std::sqrt(std::max(0.0, ipow<2>(e_pi) - ipow<2>(pion_mass)));
  const double e_2pi = (m2 + ipow<2>(2. * pion_mass) - mn2) / 2. / m;
  r.p_2pi = std::sqrt(std::max(0.0, ipow<2>(e_2pi) - ipow<2>(2. * pion_mass)));
  const double e_eta = (m2 + eta_mass * eta_mass - mn2) / 2. / m;
  r.p_eta = std::sqrt(std::max(0.0, ipow<2>(e_eta) - ipow<2>(eta_mass)));
  return r;
}
}  // namespace

ChristyKalantarians14::ChristyKalantarians14() : cb_(ChristyBosted09::Variant::Standard) {}

const double* ChristyKalantarians14::f1f2new_xvaln() { return XVALN_F1F2NEW; }

// RESCSP (lines 1600-1653).  The Fortran calls DISP also below W^2 = 9 and discards the
// result; that call has no side effect and is omitted.
void ChristyKalantarians14::rescsp(double w2, double q2, double& sigt, double& sigl) const {
  double xval1[51], xvalL[51];
  split_parameters(XVALP_RESCSP, xval1, xvalL);
  sigt = resmodp(1, w2, q2, xval1);
  sigl = resmodp(2, w2, q2, xvalL);
  if (w2 > ck14::w2_dis) disp(w2, q2, sigt, sigl);
}

// RESCSN (lines 1775-1798)
void ChristyKalantarians14::rescsn(double w2, double q2, const double* xvaln, double& sigt, double& sigl) const {
  double xval1[51], xvalL[51];
  split_parameters(xvaln, xval1, xvalL);
  sigt = resmodn(1, w2, q2, xval1);
  sigl = resmodn(2, w2, q2, xvalL);
}

void ChristyKalantarians14::rescsn(double w2, double q2, double& sigt, double& sigl) const {
  rescsn(w2, q2, XVALN_F1F2NEW, sigt, sigl);
}

// RESMODP (lines 1800-2085): RESMOD507 of F1F209.f plus the last line (checked by diff).
double ChristyKalantarians14::resmodp(int sf, double w2, double q2, const double* xval) const {
  double sig = cb_.resmod507(sf, w2, q2, xval);
  if (w2 < ck14::w2_cut_proton) sig = 0.0;
  return sig;
}

// DISP (lines 1655-1688)
void ChristyKalantarians14::disp(double w2, double q2, double& sigt, double& sigl) {
  double mp2 = ck14::disp_proton_mass;
  mp2 = mp2 * mp2;
  const double pi2 = ck14::disp_pi * ck14::disp_pi;
  const double alpha = ck14::disp_alpha;
  const double x = q2 / (w2 + q2 - mp2);
  const double f2 = allm97_F2(x, q2);
  const double r = r1990(x, q2).R;
  const double f1 = f2 / 2. / x / (r + 1.0) * (1.0 + 4.0 * mp2 * x * x / q2);
  sigt = 0.3894e3 * f1 * pi2 * alpha * 8.0 / std::fabs(w2 - mp2);
  sigl = r * sigt;
}

// RESMODN (lines 2089-2385).  Differences from RESMOD507 (diff of the two routines):
// neutron mass; wdif(1) and xpr(1) set to 0 below the pion threshold; a different
// longitudinal background; |sig_res|, |sig_nr|; sigma = 0 below the pion threshold.
// wdif(2) and xpr(2) are computed by the Fortran but never used; omitted.
double ChristyKalantarians14::resmodn(int sf, double w2, double q2, const double* xval) {
  using namespace cb09;
  const double mp = ck14::neutron_mass, mp2 = mp * mp;
  const double W = std::sqrt(w2), w = W;
  double wdif1 = w - (mp + pion_mass);
  if (w < (mp + pion_mass)) wdif1 = 0.0;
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
  double xpr1 = 1. + (w2 - ipow<2>(mp + pion_mass)) / (q2 + q20);
  xpr1 = 1. / xpr1;
  if (w < (mp + pion_mass)) xpr1 = 0.0;
  const double t = std::log(std::log((q2 + m0) / (lambda_qcd * lambda_qcd)) / std::log(m0 / (lambda_qcd * lambda_qcd)));
  const ResonanceKinematics f = kinematics(w, w2, mp, mp2);

  double mass[8], intwidth[8], width[8], kr[8], kcmr[8], pgam[8];
  int num = 0;
  for (int i = 1; i <= 6; ++i) mass[i] = xval[++num];
  for (int i = 1; i <= 6; ++i) { intwidth[i] = xval[++num]; width[i] = intwidth[i]; }
  if (sf == 2) { mass[7] = xval[43]; intwidth[7] = xval[44]; }
  else { mass[7] = xval[47]; intwidth[7] = xval[48]; }
  width[7] = intwidth[7];

  for (int i = 1; i <= 7; ++i) {
    const ResonanceKinematics r = kinematics(mass[i], ipow<2>(mass[i]), mp, mp2);
    kr[i] = r.k_lab;
    kcmr[i] = r.k_cm;
    const double pwid1 = partial_width(intwidth[i], f.p_pi, r.p_pi, x0[i], 2. * ang[i] + 1., ang[i]);
    double pwid2 = partial_width(intwidth[i], f.p_2pi, r.p_2pi, x0[i], 2. * ang[i] + 4., ang[i] + 2);
    pwid2 = W / mass[i] * pwid2;
    double pwid3 = 0.;
    if (i == 2 || i == 5) pwid3 = partial_width(intwidth[i], f.p_eta, r.p_eta, x0[i], 2. * ang[i] + 1., ang[i]);
    pgam[i] = photon_width_factor(f.k_cm, kcmr[i], x0[i]);
    pgam[i] = intwidth[i] * pgam[i];
    width[i] = br1[i] * pwid1 + br2[i] * pwid2 + br3[i] * pwid3;
  }

  double rescoef[7][5], height[8], nr_coef[4][5];
  for (int i = 1; i <= 6; ++i) {
    for (int j = 1; j <= 4; ++j) rescoef[i][j] = xval[++num];
    if (sf == 1)
      height[i] = rescoef[i][1] * (1. + rescoef[i][2] * q2 / (1. + rescoef[i][3] * q2)) /
                  std::pow(1. + q2 / height_q2_scale, rescoef[i][4]);
    else
      height[i] = rescoef[i][1] * q2 / (1. + rescoef[i][2] * q2) * std::exp(-1. * rescoef[i][3] * q2);
    height[i] = height[i] * height[i];
  }
  if (sf == 2) height[7] = xval[45] * q2 / (1. + xval[46] * q2) * std::exp(-1. * xval[47] * q2);
  else height[7] = xval[49] / (1. + q2 / height_q2_scale);
  height[7] = height[7] * height[7];
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 4; ++j) nr_coef[i][j] = xval[++num];

  double sig_res = 0.0;
  for (int i = 1; i <= 7; ++i) {
    double s = breit_wigner(w2, mass[i], width[i], pgam[i]);
    s = height[i] * kr[i] / f.k_lab * kcmr[i] / f.k_cm * s / intwidth[i];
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
    // (1-xb)**(nr_coef(1,2)+0.0*t): the 0.0*t is kept (it propagates a NaN t as the Fortran).
    sig_nr = sig_nr + nr_coef[i][1] * std::pow(1. - xb, nr_coef[i][2] + 0.0 * t) *
                          std::pow(xb, xval[41] + xval[42] * t) *
                          std::pow(1. / (1. + q2 / nr_coef[i][3]), nr_coef[i][4]);
  }
  sig_res = std::fabs(sig_res);
  sig_nr = std::fabs(sig_nr);
  double sig = sig_res + sig_nr;
  if (w < (mp + pion_mass)) sig = 0.0;
  return sig;
}

}  // namespace rcslacpol::models
