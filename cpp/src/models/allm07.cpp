/*
 * allm07.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: f2allm.f (Fortran RCSLACPOL, 2012 version)
 *                  (D. Gabbert, L. De Nardo);
 *                  f2allm from newSFs.f (2021 version, S. E. Kuhn; ALLM97 of
 *                  H. Abramowicz and A. Levy, hep-ph/9712415)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Port of f2allm.f, SUBROUTINE SIGMATOT_PARAM (Gabbert & De Nardo 2007).
#include "rcslacpol/models/allm07.hpp"

#include <cmath>
#include <fstream>
#include <stdexcept>

#include "rcslacpol/core/fortran_compat.hpp"

namespace rcslacpol::models {

using fc::ipow;

namespace {
// The Fortran PARAMETER names, used in the formulas below (values: allm07.hpp).
constexpr double PI = allm07::pi;
constexpr double MP = allm07::proton_mass;
constexpr double ALPHA = allm07::alpha;
constexpr double HBARC = allm07::hbarc;
constexpr double MPBARN = allm07::m2_per_barn;
}  // namespace

Allm07::Allm07(const std::string& dir) {
  std::ifstream f1(dir + "/F2ALLM07.inp1"), f2(dir + "/F2ALLM07.inp2");
  if (!f1 || !f2) throw std::runtime_error("Allm07: cannot open F2ALLM07.inp1/inp2 in " + dir);
  for (int i = 1; i <= 23; ++i) {
    if (!(f1 >> par_[i] >> epar_[i])) throw std::runtime_error("Allm07: read error inp1");
    for (int j = 1; j <= 23; ++j)
      if (!(f2 >> cov_[i][j])) throw std::runtime_error("Allm07: read error inp2");
  }
}

AllmResult Allm07::evaluate(double XBJ, double QSQR, double WSQR, int FLAG) const {
  const auto& PAR = par_;
  const auto& COV = cov_;
  std::array<double, 24> DADP{};
  double A, DA;
  AllmResult o;

  const double NU = (WSQR - MP * MP + QSQR) / (2 * MP);
  if (FLAG == 2) XBJ = QSQR / (2 * MP * NU);
  else WSQR = (1 - XBJ) / XBJ * QSQR + ipow<2>(MP);

  const double T = std::log(std::log((QSQR + PAR[4]) / PAR[5]) / std::log(PAR[4] / PAR[5]));
  const double XP = (1. + (WSQR - MP * MP) / (QSQR + PAR[2]));
  const double XR = (1. + (WSQR - MP * MP) / (QSQR + PAR[3]));
  const double AP = PAR[6] + (PAR[6] - PAR[7]) * (1. / (1 + std::pow(T, PAR[8])) - 1.);
  const double BP = PAR[9] + PAR[10] * std::pow(T, PAR[11]);
  const double CP = PAR[12] + (PAR[12] - PAR[13]) * (1. / (1 + std::pow(T, PAR[14])) - 1.);
  const double AR = PAR[15] + PAR[16] * std::pow(T, PAR[17]);
  const double BR = PAR[18] + PAR[19] * std::pow(T, PAR[20]);
  const double CR = PAR[21] + PAR[22] * std::pow(T, PAR[23]);
  const double FP = CP * std::pow(XP, -AP) * std::pow(1 - XBJ, BP);
  const double FR = CR * std::pow(XR, -AR) * std::pow(1 - XBJ, BR);

  auto P = [](double x, double y) { return std::pow(x, y); };
  const double Q1 = QSQR + PAR[1];
  if (QSQR != 0.) {
    A = 1. / Q1 * (FP + FR);
    DADP[1] = -1. / Q1 * A;
    DADP[2] = 1. / Q1 * CP * P(1 - XBJ, BP) * AP * P(XP, -AP - 1) * (WSQR - MP * MP) /
              ipow<2>(QSQR + PAR[2]);
    DADP[3] = 1. / Q1 * CR * P(1 - XBJ, BR) * AR * P(XR, -AR - 1) * (WSQR - MP * MP) /
              ipow<2>(QSQR + PAR[3]);
    // DADP(4) and DADP(5) share the same bracket structure.
    auto common45 = [&]() {
      double d = -P(XP, -AP) * P(1 - XBJ, BP) * (PAR[12] - PAR[13]) * PAR[14] * P(T, PAR[14] - 1) /
                 ipow<2>(1 + P(T, PAR[14]));
      d = d - CP * P(XP, -AP) * P(1 - XBJ, BP) * std::log(1. / XP) * (PAR[6] - PAR[7]) * PAR[8] *
                  P(T, PAR[8] - 1) / ipow<2>(1 + P(T, PAR[8]));
      d = d + CP * P(XP, -AP) * P(1 - XBJ, BP) * std::log(1 - XBJ) * PAR[10] * PAR[11] *
                  P(T, PAR[11] - 1);
      d = d + P(XR, -AR) * P(1 - XBJ, BR) * PAR[22] * PAR[23] * P(T, PAR[23] - 1);
      d = d + CR * P(XR, -AR) * P(1 - XBJ, BR) * std::log(1. / XR) * PAR[16] * PAR[17] *
                  P(T, PAR[17] - 1);
      d = d + CR * P(XR, -AR) * P(1 - XBJ, BR) * std::log(1 - XBJ) * PAR[19] * PAR[20] *
                  P(T, PAR[20] - 1);
      return d;
    };
    DADP[4] = common45();
    DADP[4] = DADP[4] * 1. / Q1 *
              (1. / (QSQR + PAR[4]) * 1. / std::log((QSQR + PAR[4]) / PAR[5]) -
               1. / PAR[4] / std::log(PAR[4] / PAR[5]));
    DADP[5] = common45();
    DADP[5] = DADP[5] * 1. / Q1 * 1. / PAR[5] *
              (1. / std::log(PAR[4] / PAR[5]) - 1. / std::log((QSQR + PAR[4]) / PAR[5]));
    DADP[6] = 1. / Q1 * CP * P(1 - XBJ, BP) * P(XP, -AP) * 1. / (1 + P(T, PAR[8])) * std::log(XP);
    DADP[7] = 1. / Q1 * CP * P(1 - XBJ, BP) * P(XP, -AP) * (1 - 1. / (1 + P(T, PAR[8]))) *
              std::log(1. / XP);
    DADP[8] = -1. / Q1 * CP * P(1 - XBJ, BP) * P(XP, -AP) *
              ((PAR[6] - PAR[7]) / ipow<2>(1 + P(T, PAR[8]))) * P(T, PAR[8]) * std::log(T) *
              std::log(1. / XP);
    DADP[9] = 1. / Q1 * CP * P(XP, -AP) * P(1 - XBJ, BP) * std::log(1 - XBJ);
    DADP[10] = 1. / Q1 * CP * P(XP, -AP) * P(1 - XBJ, BP) * std::log(1 - XBJ) * P(T, PAR[11]);
    DADP[11] = 1. / Q1 * CP * P(XP, -AP) * P(1 - XBJ, BP) * std::log(1 - XBJ) * PAR[10] *
               P(T, PAR[11]) * std::log(T);
    DADP[12] = 1. / Q1 * P(XP, -AP) * P(1 - XBJ, BP) / (1 + P(T, PAR[14]));
    DADP[13] = 1. / Q1 * P(XP, -AP) * P(1 - XBJ, BP) * (1 - 1. / (1 + P(T, PAR[14])));
    DADP[14] = -1. / Q1 * P(XP, -AP) * P(1 - XBJ, BP) * (PAR[12] - PAR[13]) /
               ipow<2>(1 + P(T, PAR[14])) * P(T, PAR[14]) * std::log(T);
    DADP[15] = 1. / Q1 * CR * P(1 - XBJ, BR) * P(XR, -AR) * std::log(1. / XR);
    DADP[16] = 1. / Q1 * CR * P(1 - XBJ, BR) * P(XR, -AR) * std::log(1. / XR) * P(T, PAR[17]);
    DADP[17] = 1. / Q1 * CR * P(1 - XBJ, BR) * P(XR, -AR) * std::log(1. / XR) * PAR[16] *
               P(T, PAR[17]) * std::log(T);
    DADP[18] = 1. / Q1 * CR * P(XR, -AR) * P(1 - XBJ, BR) * std::log(1 - XBJ);
    DADP[19] = 1. / Q1 * CR * P(XR, -AR) * P(1 - XBJ, BR) * std::log(1 - XBJ) * P(T, PAR[20]);
    DADP[20] = 1. / Q1 * CR * P(XR, -AR) * P(1 - XBJ, BR) * std::log(1 - XBJ) * PAR[19] *
               P(T, PAR[20]) * std::log(T);
    DADP[21] = 1. / Q1 * P(XR, -AR) * P(1 - XBJ, BR);
    DADP[22] = 1. / Q1 * P(XR, -AR) * P(1 - XBJ, BR) * P(T, PAR[23]);
    DADP[23] = 1. / Q1 * P(XR, -AR) * P(1 - XBJ, BR) * PAR[22] * P(T, PAR[23]) * std::log(T);
    DA = 0.;
    for (int i = 1; i <= 23; ++i)
      for (int j = 1; j <= 23; ++j) DA = DA + COV[i][j] * DADP[i] * DADP[j];
    DA = std::sqrt(DA);
    o.sigma_tot = A * 4 * (ipow<2>(PI)) * ALPHA / QSQR / (1 - XBJ) * (QSQR + 4 * MP * MP * XBJ * XBJ) /
               QSQR * QSQR * HBARC * HBARC / MPBARN;
    o.sigma_tot_error = DA * 4 * (ipow<2>(PI)) * ALPHA / QSQR / (1 - XBJ) * (QSQR + 4 * MP * MP * XBJ * XBJ) /
                QSQR * QSQR * HBARC * HBARC / MPBARN;
    o.F2 = A * QSQR;
    o.F2_error = DA * QSQR;
  } else {
    const double w = WSQR - ipow<2>(MP);
    A = 1. / PAR[1] * (PAR[12] * P(1 + w / PAR[2], -PAR[6]) + PAR[21] * P(1 + w / PAR[3], -PAR[15]));
    DADP[1] = -1. / PAR[1] * A;
    DADP[2] = 1. / PAR[1] * PAR[12] * PAR[6] * P(1 + w / PAR[2], -PAR[6] - 1) * w / P(PAR[2], 2.);
    DADP[3] = 1. / PAR[1] * PAR[21] * PAR[15] * P(1 + w / PAR[3], -PAR[15] - 1) * w / ipow<2>(PAR[3]);
    DADP[6] = -1. / PAR[1] * PAR[12] * P(1 + w / PAR[2], -PAR[6]) * std::log(1 + w / PAR[2]);
    DADP[12] = 1. / PAR[1] * P(1 + w / PAR[2], -PAR[6]);
    DADP[15] = -1. / PAR[1] * PAR[21] * P(1 + w / PAR[3], -PAR[15]) * std::log(1 + w / PAR[3]);
    DADP[21] = 1. / PAR[1] * P(1 + w / PAR[3], -PAR[15]);
    DA = 0.;
    for (int i = 1; i <= 23; ++i)
      for (int j = 1; j <= 23; ++j) DA = DA + COV[i][j] * DADP[i] * DADP[j];
    DA = std::sqrt(DA);
    o.sigma_tot = A * (4 * ipow<2>(PI) * ALPHA) * (ipow<2>(HBARC) / MPBARN);
    o.sigma_tot_error = DA * (4 * ipow<2>(PI) * ALPHA) * (ipow<2>(HBARC) / MPBARN);
    o.F2 = -999.;
    o.F2_error = -999.;
  }
  o.x = XBJ;
  o.W2 = WSQR;
  return o;
}

// ---------------------------------------------------------------------------------
// allm97_F2 [f2allm, 2021 newSFs.f lines 1690-1772]
// ---------------------------------------------------------------------------------
double allm97_F2(double x, double q2) {
  using namespace allm97;
  const double w2 = q2 * (1. / x - 1.) + XMP2;
  double s, z, xp, ap, bp, sp, f2p, xr, ar, br, sr, f2r;
  if (q2 == 0.) {
    s = 0.;
    z = 1.;
    xp = 1. / (1. + (w2 - XMP2) / (q2 + M12));  // Pomeron
    ap = A11;
    bp = B11;
    sp = S11;
    f2p = sp * std::pow(xp, ap);
    xr = 1. / (1. + (w2 - XMP2) / (q2 + M22));  // Reggeon
    ar = A21;
    br = B21;
    sr = S21;
    f2r = sr * std::pow(xr, ar);
  } else {
    s = std::log(std::log((q2 + Q02) / LAM2) / std::log(Q02 / LAM2));
    z = 1. - x;
    xp = 1. / (1. + (w2 - XMP2) / (q2 + M12));  // Pomeron
    ap = A11 + (A11 - A12) * (1. / (1. + std::pow(s, A13)) - 1.);
    bp = B11 + B12 * std::pow(s, B13);
    sp = S11 + (S11 - S12) * (1. / (1. + std::pow(s, S13)) - 1.);
    f2p = sp * std::pow(xp, ap) * std::pow(z, bp);
    xr = 1. / (1. + (w2 - XMP2) / (q2 + M22));  // Reggeon
    ar = A21 + A22 * std::pow(s, A23);
    br = B21 + B22 * std::pow(s, B23);
    sr = S21 + S22 * std::pow(s, S23);
    f2r = sr * std::pow(xr, ar) * std::pow(z, br);
  }
  return q2 / (q2 + M02) * (f2p + f2r);
}

}  // namespace rcslacpol::models
