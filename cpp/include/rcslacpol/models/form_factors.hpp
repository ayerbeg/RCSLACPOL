/*
 * form_factors.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: newSFs.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file form_factors.hpp
 * @brief Elastic form factors used by the 2012 model set (newSFs.f): nucleon, deuteron
 *        and 3He.  They give the elastic radiative tails (coherent nuclear peak) and
 *        the quasi-elastic tail (incoherent sum over nucleons, Pauli-suppressed).
 *
 * Elastic structure functions in terms of the Sachs form factors (Rosenbluth form),
 * tau = Q^2/(4 M^2), as used in StructureFunctions2012::elastic_structure_functions:
 *   W1 = 2 M tau G_M^2,  W2 = 2 M (G_E^2 + tau G_M^2)/(1 + tau)   (delta(W^2 - M^2) removed)
 *   G1 = G_M (G_E + tau G_M)/(M (1 + tau)),  G2 = G_M (G_E - G_M)/(2 M (1 + tau)).
 */
#pragma once

#include "rcslacpol/models/model_constants.hpp"

namespace rcslacpol::models {

/// Constants of the form factors of newSFs.f [Fortran name in brackets].
namespace ff2012 {
inline constexpr double nucleon_mass2 = 0.88172;  ///< [0.88172] M^2 in tau of NewFORM [GeV^2] (= 0.939^2, rounded)
inline constexpr double he3_mass = 2.80833;  ///< [MHE3 in FFHE3new] 3He mass [GeV] (2.80841 in radcon.inc)
inline constexpr double he3_magnetic_moment = -3.2;  ///< [MUHE3] 3He magnetic moment [nuclear magnetons]
inline constexpr double hbarc2_GeV2_fm2 = 0.0389379;  ///< [HBARC2] (hbar c)^2 [GeV^2 fm^2]: Q^2 to fm^-2
}  // namespace ff2012

/// Sachs form factors of proton and neutron (G_M in nuclear magnetons, G_M(0) = mu).
struct NucleonFormFactors {
  double GEp = 0, GEn = 0, GMp = 0, GMn = 0;
};

/// [NewFORM(IG,QQG,GEP,GEN,GMP,GMN)], SEK 3-Oct-2007.  Q2 in GeV^2.
///  - model = 21: "true" proton form factors (used for the spin structure functions),
///    rational fit of the Arrington et al. type; model = 22: "fudged" fit tuned to
///    cross sections (used for W1, W2).  Any other model prints " Wrong Farm Factor
///    Model" and returns all zero (as the Fortran).
///  - GMn: continued-fraction fit (CLAS/Mainz), GEn: Galster-like form (Madey).
/// Descriptions from the Fortran comments.  The fit coefficients are single precision in
/// the Fortran (double here).
NucleonFormFactors nucleon_form_factors(int model, double Q2);

/// [FFDnew(Q2,GE,GM)] deuteron "GE, GM" from fits of the elastic structure functions
/// A(Q2) and B(Q2) (L. Stuart 2/94), assuming the nucleon-like Rosenbluth form
/// (B = 2 tau GM^2, A = (GE^2 + tau GM^2)/(1 + tau), tau = Q2/(4 M_d^2)).  Error branches of the Fortran are dead
/// (local ERROR = .FALSE.) and not ported.
void deuteron_form_factors(double Q2, double& GE, double& GM);

/// [FFHE3new(Q2,GE,GM)] 3He charge/magnetic form factors; McCarthy et al. PRC 15, 1396
/// (1977) below 0.8 GeV^2, Arnold et al. PRL 40, 1429 (1978) above 0.7 GeV^2, linear
/// blending in between.  Returns Z*F_C and Z*mu*F_M (Z=2, mu=-3.2).
void he3_form_factors(double Q2, double& GE, double& GM);

}  // namespace rcslacpol::models
