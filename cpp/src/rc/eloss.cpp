/*
 * eloss.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: eloss_prob.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file eloss.cpp
 * @brief Bremsstrahlung energy-loss probability and depolarization (port of eloss_prob.f).
 *        See eloss.hpp for the physics and the references.
 */
#include "rcslacpol/rc/eloss.hpp"

#include <cmath>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/core/fortran_compat.hpp"

namespace rcslacpol::rc {

double energy_loss_probability(double E_before, double E_after, double thickness, double Z,
                               bool include_ionization, BremsstrahlungConstants& constants) {
  double ionization = 0.0;  // "not yet implemented" in the Fortran
  (void)include_ionization;
  const double bremsstrahlung = bremsstrahlung_probability(E_before, E_after, thickness, Z, constants);
  return ionization + bremsstrahlung;
}

double bremsstrahlung_probability(double E_before, double E_after, double thickness, double Z,
                                  BremsstrahlungConstants& constants) {
  const double k = E_before - E_after;  // energy radiated
  const double y = k / E_before;
  const double spectrum_over_k = bremsstrahlung_spectrum(y, Z, constants.F_Z, constants.b) / k;
  const double bt = constants.b * thickness;
  const double gamma_factor = 1.0;  // 1/Gamma(1+bt): cancels against the normalisation
  double probability = (std::pow(y, bt)) * spectrum_over_k * thickness * constants.b * gamma_factor;
  // analytic integral of y^(bt) phi(y) bt/y over 0 < y < 1 (makes the density integrate to 1)
  const double normalization = gamma_factor * (1.0 - bt / (1.0 + bt) + 3.0 * bt / (4.0 * (2.0 + bt)) +
                                               constants.F_Z * (1.0 - bt / (1.0 + bt)));
  probability = probability / normalization;
  return probability;
}

double bremsstrahlung_spectrum(double y, double Z, double& F_Z, double& b) {
  constexpr double alpha = 7.2973515e-3;  // local value in BREMS (differs from constants::alpha)
  // Radiation logarithms L_rad, L'_rad: Tsai RMP 46 Table B.2 for Z = 1..4, otherwise the
  // Thomas-Fermi-Moliere expressions (Eqs. 3.67, 3.68).  Z is compared exactly: an
  // effective Z of a compound (e.g. 1.0001) uses the formula.
  double L_rad, L_rad_prime;
  if (Z == 1.0) {
    L_rad = 5.31;
    L_rad_prime = 6.144;
  } else if (Z == 2.0) {
    L_rad = 4.79;
    L_rad_prime = 5.62;
  } else if (Z == 3.0) {
    L_rad = 4.74;
    L_rad_prime = 5.805;
  } else if (Z == 4.0) {
    L_rad = 4.71;
    L_rad_prime = 5.924;
  } else {
    L_rad = std::log(184.15) - std::log(Z) / 3.0;
    L_rad_prime = std::log(1194.0) - 2.0 * std::log(Z) / 3.0;
  }
  // Coulomb correction f(Z) (Tsai Eq. 3.3, first terms of the series in (Z alpha)^2)
  const double Z_alpha = Z * alpha;
  const double coulomb_f = 1.202 * fc::ipow<2>(Z_alpha) - 1.0369 * fc::ipow<4>(Z_alpha) +
                           1.008 * fc::ipow<6>(Z_alpha) / (1.0 + fc::ipow<2>(Z_alpha));
  // Tsai Eq. 3.83 divided by its y = 0 value of the first bracket
  F_Z = (Z + 1.0) / (12.0 * (Z * (L_rad - coulomb_f) + L_rad_prime));
  const double spectrum = (1.0 - y + .75 * fc::ipow<2>(y)) + (1.0 - y) * F_Z;
  b = 4.0 / 3.0 * (1.0 + F_Z);
  return spectrum;
}

double gamma_function_polynomial(double x) {
  // Gamma(1+y) ~ 1 + sum_n B_n y^n for 0 <= y <= 1 (Arfken 10.56); B[0] unused (1-based)
  static const double B[9] = {0.0,           -0.577191652, 0.988205891, -0.897056937, 0.918206857,
                              -0.756704078, 0.482199394,  -0.193527818, 0.035868343};
  double y = x, recursion_factor = 1.0;
  while (y > 1.0) {  // Gamma(1+y) = y Gamma(y): bring y into [0, 1]
    recursion_factor = recursion_factor * y;
    y = y - 1.0;
  }
  while (y < 0.0) {
    recursion_factor = recursion_factor / (y + 1.0);
    y = y + 1.0;
  }
  double gamma_1_plus_y = 1.0;
  for (int n = 1; n <= 8; ++n) gamma_1_plus_y = gamma_1_plus_y + B[n] * fc::powi_rt(y, n);  // __powidf2
  gamma_1_plus_y = gamma_1_plus_y * recursion_factor;
  return gamma_1_plus_y / x;  // Gamma(x) = Gamma(1+x)/x
}

double bremsstrahlung_depolarization(double E_before, double E_after, double Z) {
  // Coulomb correction f(Z alpha), Olsen & Maximon Eq. 6.20 (first 20 terms of the series)
  double sum = 0.0;
  const double Z_alpha = Z * constants::alpha;
  for (int i = 1; i <= 20; ++i) sum = sum + 1.0 / (double(i) * (double(i * i) + Z_alpha * Z_alpha));
  const double coulomb_f = Z_alpha * Z_alpha * sum;
  // screening functions psi_1, psi_2 for complete screening, Eqs. 9.11 and 9.13
  const double log_screening = std::log(183.0 / std::pow(Z, 1.0 / 3.0));
  const double psi1 = 4.0 * (log_screening - coulomb_f);
  const double psi2 = psi1 - 2.0 / 3.0;
  const double k = E_before - E_after;
  const double xi = 1.0;  // the Fortran's XI1Z (screening parameter for complete screening)
  return k * k * (psi1 - xi * xi * (psi1 - 2.0 * psi2 / 3.0)) /
         ((E_before * E_before + E_after * E_after) * psi1 - 2.0 * E_before * E_after * psi2 / 3.0);
}

}  // namespace rcslacpol::rc
