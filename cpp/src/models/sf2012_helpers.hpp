/*
 * sf2012_helpers.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: newSFs.f (Fortran RCSLACPOL, 2012 and 2021 versions)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file sf2012_helpers.hpp
 * @brief Private (not installed) building blocks of newSFs.f shared by the 2012 and the
 *        2021 model sets (sf2012.cpp, sf2021.cpp).  Moved unchanged out of sf2012.cpp in
 *        version 0.3 so that both model sets use one copy (same order of operations).
 */
#pragma once
#include <cmath>
#include <cstddef>
#include <vector>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/models/sf2012.hpp"

namespace rcslacpol::models::sf_detail {

using constants::nucleon_mass;
/// Column-major index of a Fortran array A(40,203,n), 1-based.
inline std::size_t table_index(int iq2, int iw, int j) {
  return static_cast<std::size_t>((iq2 - 1) + 40 * ((iw - 1) + 203 * (j - 1)));
}
inline bool is_one_of(int v, int a, int b, int c) { return v == a || v == b || v == c; }

// ---- building blocks written out several times in newSFs.f (same order of operations) ----
/// Bilinear interpolation in column @p col of a (Q^2 bin, W bin) table [F1F2new, G1G2new].
inline double interpolate(const std::vector<double>& t, int col, int iQ2, int iW, double w_lo, double w_hi,
                          double q_lo, double q_hi) {
  return w_lo * q_lo * t[table_index(iQ2, iW, col)] + w_hi * q_lo * t[table_index(iQ2, iW + 1, col)] +
         w_lo * q_hi * t[table_index(iQ2 + 1, iW, col)] + w_hi * q_hi * t[table_index(iQ2 + 1, iW + 1, col)];
}
/// The same in the last Q^2 bin of the table, where the upper neighbour is the DIS value @p above.
inline double interpolate_top(const std::vector<double>& t, int col, int iQ2, int iW, double w_lo, double w_hi,
                              double q_lo, double q_hi, double above) {
  return w_lo * q_lo * t[table_index(iQ2, iW, col)] + w_hi * q_lo * t[table_index(iQ2, iW + 1, col)] + q_hi * above;
}
/// Asymmetry of 3He from those of the nucleons: (P_n F1n A_n + 2 P_p F1p A_p)/(F1n + 2 F1p),
/// P_n = 0.87, P_p = -0.027 [G1G2new].
inline double he3_asymmetry(double A_n, double A_p, double F1n, double F1p) {
  return (sf2012::he3_neutron_polarization * A_n * F1n - 2.0 * sf2012::he3_proton_polarization * A_p * F1p) /
         (2.0 * F1p + F1n);
}
/// Asymmetry of the deuteron: 0.925 (F1p A_p + F1n A_n)/(F1p + F1n) [G1G2new].
inline double deuteron_asymmetry(double A_p, double A_n, double F1p, double F1n) {
  return sf2012::deuteron_polarization_factor * (F1p * A_p + F1n * A_n) / (F1p + F1n);
}
/// F1 = (1 + 4 M^2 x^2/Q^2) F2 / (2x (1 + R)) [F1F2new].
inline double F1_from_F2(double x, double Q2, double F2, double R) {
  return (4.0 * nucleon_mass * nucleon_mass * x * x / Q2 + 1.0) * F2 / 2.0 / x / (1 + R);
}
/// SFchoice 13, 16, 19: R moved by its error, away from zero [F1F2new].
inline void shift_R_by_error(int sf_choice, double& R, double dR) {
  if (is_one_of(sf_choice, 13, 16, 19)) R = (R < dR) ? R + dR : R - dR;
}
/// Elastic spin structure functions of one nucleon (or nucleus) from G_E, G_M [ELASnew].
inline double elastic_G1(double GE, double GM, double tau, double M) { return GM * (GE + tau * GM) / (M * (1.0 + tau)); }
inline double elastic_G2(double GE, double GM, double tau, double M) { return GM * (GE - GM) / (2.0 * M * (1.0 + tau)); }
}  // namespace rcslacpol::models::sf_detail
