/*
 * eloss.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: eloss_prob.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file eloss.hpp
 * @brief Energy loss of the electron by bremsstrahlung in the target materials (external
 *        radiation), and the depolarization it causes.  Port of eloss_prob.f (L. Stuart, 1994).
 *
 * Physics (references as given in the Fortran comments; see the physics manual):
 *  - Tsai, SLAC-PUB-848 (1971), App. B: probability I(E0, E, t) that an electron of energy
 *    E0 has energy E after crossing t radiation lengths, I = I_b (bremsstrahlung)
 *    + I_i (ionisation; never implemented in the original, so I = I_b);
 *  - Tsai, Rev. Mod. Phys. 46, 815 (1974), Eqs. 3.83-3.84: complete-screening
 *    bremsstrahlung spectrum, with radiation logarithms L_rad, L'_rad (Table B.2 for Z <= 4)
 *    and the Coulomb correction f(Z) (Eq. 3.3);
 *  - Olsen & Maximon, Phys. Rev. 114, 887 (1959), Eqs. 6.20, 9.11, 9.13: loss of
 *    longitudinal polarization when the electron radiates.
 *
 * Units: energies in GeV, thicknesses in radiation lengths.
 */
#pragma once

namespace rcslacpol::rc {

/// Constants of eloss_prob.f.
namespace eloss {
inline constexpr double brems_alpha = 7.2973515e-3;  ///< [ALPHA] local fine-structure constant of BREMS (not constants::alpha)
}  // namespace eloss

/// Z-dependent constants of the bremsstrahlung spectrum, left behind by
/// bremsstrahlung_spectrum() for the caller (Fortran COMMON /B_ELOSS/ FZ, BZ).
struct BremsstrahlungConstants {
  double F_Z = 0.0;  ///< [FZ] F(Z) = (Z+1) / (12 (Z (L_rad - f(Z)) + L'_rad)), ~0.012 for Z = 7
  double b = 0.0;    ///< [BZ] b = 4/3 (1 + F(Z)) (Tsai's straggling parameter, ~1.35)
};

/**
 * Bremsstrahlung spectrum k dsigma/dk, normalised to 1 + F(Z) at y = 0
 * (Fortran BREMS; Tsai RMP 46, Eq. 3.83, complete screening):
 *     (1 - y + 3/4 y^2) + (1 - y) F(Z),   y = k / E (fraction of the energy radiated).
 * @param y    photon energy fraction k/E
 * @param Z    atomic number of the material (effective Z for compounds)
 * @param F_Z  out: F(Z);  @param b  out: b(Z)
 * Note: uses its own alpha = 7.2973515e-3 (not constants::alpha), as in the Fortran.
 */
double bremsstrahlung_spectrum(double y, double Z, double& F_Z, double& b);

/**
 * Probability density (per GeV of E_after) that an electron of energy E_before leaves
 * `thickness` radiation lengths of material with energy E_after (Fortran BREMSSTRAHLUNG;
 * Tsai SLAC-PUB-848 Eqs. B.43 and B.3):
 *     I_b = (b t) y^(b t) phi(y) / k / N,   k = E_before - E_after,  y = k/E_before,
 * with phi = bremsstrahlung_spectrum() and N its analytic integral over y (so that the
 * density integrates to 1).  Updates @p constants.
 */
double bremsstrahlung_probability(double E_before, double E_after, double thickness, double Z,
                                  BremsstrahlungConstants& constants);

/**
 * Analytic integral over 0 < y < 1 of y^(bt) phi(y) bt/y without the 1/Gamma(1+bt)
 * factor, with phi = bremsstrahlung_spectrum():
 *     N = 1 - bt/(1+bt) + 3 bt/(4 (2+bt)) + F(Z) (1 - bt/(1+bt)).
 * Divides the energy-loss densities so that they integrate to 1 (BREMSSTRAHLUNG of
 * eloss_prob.f, NORMCOR of the EXTERNI*NEW integrands of externnew.f).
 */
inline double bremsstrahlung_normalization(double bt, double F_Z) {
  return (1.0 - bt / (1.0 + bt) + 3.0 * bt / (4.0 * (2.0 + bt)) + F_Z * (1.0 - bt / (1.0 + bt)));
}

/// Fortran ELOSS_PROB: I(E0, E, t) = I_b (the ionisation term was never implemented and
/// @p include_ionization is ignored, as in the original).
double energy_loss_probability(double E_before, double E_after, double thickness, double Z,
                               bool include_ionization, BremsstrahlungConstants& constants);

/// Gamma function by the 8-term polynomial of Arfken (Eq. 10.56) (Fortran GAMMA of
/// eloss_prob.f).  Not used by the calculation: in extern.f the name GAMMA resolves to the
/// Fortran 2008 intrinsic; kept for the unit test.
double gamma_function_polynomial(double x);

/**
 * Fractional loss of longitudinal polarization of an electron that radiates a photon and
 * goes from E_before to E_after (Fortran DEPOLARIZATION; Olsen & Maximon 1959,
 * Eqs. 6.20, 9.11, 9.13, complete screening).  0 for k = 0, growing like k^2.
 * Used by the external RC when beam_depolarization is on.
 */
double bremsstrahlung_depolarization(double E_before, double E_after, double Z);

}  // namespace rcslacpol::rc
