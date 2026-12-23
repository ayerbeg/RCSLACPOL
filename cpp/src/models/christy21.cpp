/*
 * christy21.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: f1f221redux.f (Fortran RCSLACPOL, 2021 version): SF21, RESCSP21,
 *                  RESCSN21, RESMODP21, RESMODN21
 *                  (F1F221 v0.997 of M. E. Christy et al., reduced by S. E. Kuhn)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Line numbers refer to f1f221redux.f as received from S. E. Kuhn (kuhn_2026/).
#include "rcslacpol/models/christy21.hpp"

#include <algorithm>
#include <cmath>

#include "rcslacpol/core/fortran_compat.hpp"
#include "rcslacpol/models/christy_bosted09.hpp"  // cb09::partial_width, photon_width_factor, breit_wigner

namespace rcslacpol::models {

using fc::ipow;

namespace {
#include "christy21_tables.inc"

// RESCSP21 lines 62-67, RESCSN21 lines 124-129 (1-based arrays).
void split_parameters(const double* xv, double* xval1, double* xvalL) {
  for (int i = 1; i <= 50; ++i) {
    xval1[i] = xv[i - 1];
    xvalL[i] = xv[50 + i - 1];
    if (i <= 12) xvalL[i] = xval1[i];  // same masses for L as T
    if (i == 47 || i == 48) xvalL[i] = xval1[i];
  }
}

struct Kin {
  double k, kcm, ppi, ppi2, peta;  // [k, kcm, ppicm, ppi2cm, petacm] (or the k_r... of a resonance)
};

// Kinematics of RESMODP21/RESMODN21 (lines 236-244 and 263-270), same order of operations.
Kin kinematics(double m, double m2, double mn, double mn2) {
  using christy21::eta_mass;
  using christy21::pion_mass;
  Kin r;
  r.k = (m2 - mn2) / 2. / mn;
  r.kcm = (m2 - mn2) / 2. / m;
  const double epi = (m2 + ipow<2>(pion_mass) - mn2) / 2. / m;
  r.ppi = std::sqrt(std::max(0.0, ipow<2>(epi) - ipow<2>(pion_mass)));
  const double epi2 = (m2 + ipow<2>(2. * pion_mass) - mn2) / 2. / m;
  r.ppi2 = std::sqrt(std::max(0.0, ipow<2>(epi2) - ipow<2>(2. * pion_mass)));
  const double eeta = (m2 + eta_mass * eta_mass - mn2) / 2. / m;
  r.peta = std::sqrt(std::max(0.0, ipow<2>(eeta) - ipow<2>(eta_mass)));
  return r;
}

// RESMODP21 (lines 141-417) and RESMODN21 (lines 421-698) differ only in mp, in the
// monopole scale of mon (1.05 / 1.1) and in the offset of the transverse background
// exponents t1, t2 (2.0 / 2.51) (checked by diff).
double resmod21(int sf, double w2, double q2, const double* xval, double mp, double mon_scale, double t_offset) {
  using namespace christy21;
  const double mpi = pion_mass, meta = eta_mass;
  const double mp2 = mp * mp;
  const double W = std::sqrt(w2), w = W;
  const double wdif1 = w - (mp + mpi);
  const double q20 = xval[50];

  // branching ratios: single pion, eta; 2-pion = 1 - the others (lines 177-199)
  const double br1[8] = {0, 1.00, 0.45, 0.60, 0.65, 0.60, 0.65, 0.60};
  const double br3[8] = {0, 0.0, 0.40, 0.08, 0.0, 0.20, 0.0, 0.0};
  double br2[8];
  for (int i = 1; i <= 7; ++i) br2[i] = 1. - br1[i] - br3[i];
  const double ang[8] = {0, 1., 0., 2., 3., 0., 1., 3.};  // meson angular momentum
  double x0[8];
  for (int i = 1; i <= 7; ++i) x0[i] = 0.178;  // resonance damping parameter
  x0[1] = 0.142;

  const double mon = 1. / (1. + q2 / mon_scale);  // (..)**1. folded by gcc; dip is unused
  const double xb = q2 / (q2 + w2 - mp2);
  double xpr1 = 1. + (w2 - ipow<2>(mp + mpi)) / (q2 + q20);
  xpr1 = 1. / xpr1;
  double xpr2 = 1. + (w2 - ipow<2>(mp + meta)) / (q2 + q20);
  xpr2 = 1. / xpr2;
  if (w <= (mp + mpi)) xpr1 = 1.0;
  if (w <= (mp + meta)) xpr2 = 1.0;

  const Kin f = kinematics(w, w2, mp, mp2);

  double mass[8], intwidth[8], width[8], kr[8], kcmr[8], pgam[8];
  int num = 0;
  for (int i = 1; i <= 6; ++i) mass[i] = xval[++num];
  for (int i = 1; i <= 6; ++i) { intwidth[i] = xval[++num]; width[i] = intwidth[i]; }
  mass[7] = xval[47];
  intwidth[7] = xval[48];
  width[7] = intwidth[7];

  for (int i = 1; i <= 7; ++i) {
    const Kin r = kinematics(mass[i], ipow<2>(mass[i]), mp, mp2);
    kr[i] = r.k;
    kcmr[i] = r.kcm;
    const double pwid1 = cb09::partial_width(intwidth[i], f.ppi, r.ppi, x0[i], 2. * ang[i] + 1., ang[i]);
    double pwid2 = cb09::partial_width(intwidth[i], f.ppi2, r.ppi2, x0[i], 2. * ang[i] + 4., ang[i] + 2);
    pwid2 = W / mass[i] * pwid2;
    double pwid3 = 0.;  // eta decay only for the S11's
    if (i == 2 || i == 5) pwid3 = cb09::partial_width(intwidth[i], f.peta, r.peta, x0[i], 2. * ang[i] + 1., ang[i]);
    pgam[i] = cb09::photon_width_factor(f.kcm, kcmr[i], x0[i]);
    pgam[i] = intwidth[i] * pgam[i];
    width[i] = br1[i] * pwid1 + br2[i] * pwid2 + br3[i] * pwid3;
  }

  double rescoef[7][5], height[8];
  for (int i = 1; i <= 6; ++i) {
    for (int j = 1; j <= 4; ++j) rescoef[i][j] = xval[++num];
    if (sf == 1)
      height[i] = rescoef[i][1] * (1. + rescoef[i][2] * q2 / (1. + rescoef[i][3] * q2)) * std::pow(mon, rescoef[i][4]);
    else
      height[i] = (rescoef[i][1] + rescoef[i][2] * q2) * std::exp(-1. * rescoef[i][3] * q2);
    height[i] = height[i] * height[i];
  }
  if (sf == 2) height[7] = (xval[44] + xval[45] * q2) * std::exp(-1.0 * xval[46] * q2);
  else height[7] = xval[49] * mon;
  height[7] = height[7] * height[7];
  // nr_coef(3,4) = xval(37..48) is read by the Fortran but used only through xval(...).

  double sig_res = 0.0;
  for (int i = 1; i <= 7; ++i) {
    double s = cb09::breit_wigner(w2, mass[i], width[i], pgam[i]);
    s = height[i] * kr[i] / f.k * kcmr[i] / f.kcm * s / intwidth[i];
    sig_res = sig_res + s;
  }
  sig_res = sig_res * w;
  if (sf == 2) sig_res = sig_res * q2;

  double sig_nr = 0.;
  if (sf == 1 && xpr1 < 1.0) {
    const double A0 = (1.0 + xval[44] * q2) / std::pow(1. + q2 / xval[42], xval[43]);  // overall amplitude
    const double t1 = xval[38] * std::log(t_offset + q2 / xval[39]);  // exponent of (1-xpr)
    const double t2 = xval[40] * std::log(t_offset + q2 / xval[41]) + xval[45];  // exponent of xpr
    if (xpr1 <= 1.0) sig_nr = xval[37] * 389.4 * A0 * std::pow(1. - xpr1, t1) * std::pow(xpr1, t2);  // 1-pi threshold
    if (xpr2 <= 1.0) sig_nr = sig_nr + xval[46] * 389.4 * A0 * std::pow(1. - xpr2, t1) * std::pow(xpr2, t2);  // eta
  } else if (sf == 2 && xpr1 < 1.0) {
    const double t1 = xval[38] * std::log(1.001 + q2 / q20);
    const double t2 = xval[41] / std::pow(1.001 + q2 / xval[42], xval[43]);
    if (xpr1 <= 1.0) sig_nr = sig_nr + xval[37] * 389.4 * xb * std::pow(1. - xpr1, t1) * std::pow(xpr1, t2);
    sig_nr = sig_nr / std::log(1.001 + q2 / xval[39]);
  }
  double sig = sig_res + sig_nr;
  if ((w - mp) < wdif1) sig = 0.0;  // as in the Fortran (true only through rounding)
  return sig;
}
}  // namespace

double resmodp21(int sf, double w2, double q2, const double* xval) {
  return resmod21(sf, w2, q2, xval, christy21::proton_mass, 1.05, 2.0);
}

double resmodn21(int sf, double w2, double q2, const double* xval) {
  return resmod21(sf, w2, q2, xval, christy21::neutron_mass, 1.1, 2.51);
}

// RESCSP21 (lines 29-89).  The blend with DISP above W^2 = 36 is commented out in the Fortran.
void rescsp21(double w2, double q2, double& sigt, double& sigl) {
  double xval1[51], xvalL[51];
  split_parameters(XVALP_RESCSP21, xval1, xvalL);
  sigt = resmodp21(1, w2, q2, xval1);
  sigl = resmodp21(2, w2, q2, xvalL);
}

// RESCSN21 (lines 92-135)
void rescsn21(double w2, double q2, double& sigt, double& sigl) {
  double xval1[51], xvalL[51];
  split_parameters(XVALN_RESCSN21, xval1, xvalL);
  sigt = resmodn21(1, w2, q2, xval1);
  sigl = resmodn21(2, w2, q2, xvalL);
}

// SF21 (lines 702-729)
Christy21SF sf21(double w2, double q2) {
  using namespace christy21;
  const double mp = sf21_mass, mp2 = mp * mp;
  const double pi2 = sf21_pi * sf21_pi;
  const double alpha = sf21_alpha;
  const double x = q2 / (q2 + w2 - mp2);
  double sigTp, sigLp, sigTn, sigLn;
  rescsp21(w2, q2, sigTp, sigLp);
  rescsn21(w2, q2, sigTn, sigLn);
  Christy21SF r;
  r.F1p = sigTp / 0.3894e3 / pi2 / alpha / 8.0 * std::fabs(w2 - mp2);
  r.F1n = sigTn / 0.3894e3 / pi2 / alpha / 8.0 * std::fabs(w2 - mp2);
  r.FLp = sigLp * 2.0 * x / 0.3894e3 / pi2 / alpha / 8.0 * std::fabs(w2 - mp2);
  r.FLn = sigLn * 2.0 * x / 0.3894e3 / pi2 / alpha / 8.0 * std::fabs(w2 - mp2);
  r.F2p = (2. * x * r.F1p + r.FLp) / (1. + 4. * mp2 * x * x / q2);
  r.F2n = (2. * x * r.F1n + r.FLn) / (1. + 4. * mp2 * x * x / q2);
  return r;
}

}  // namespace rcslacpol::models
