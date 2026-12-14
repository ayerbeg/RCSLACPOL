/*
 * constants.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: radcon.inc (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file constants.hpp
 * @brief Physical constants used by RCSLACPOL (the PARAMETERs of the Fortran radcon.inc).
 *
 * The values are those of the original code, kept on purpose so that the results do not
 * change: some are slightly dated or rounded (e.g. pi = 3.141592654, alpha = 0.00729735,
 * the "nucleon" mass is the proton mass 0.938272 GeV).  Changing one of them changes the
 * radiative corrections at the level of the change; if a user wants current CODATA/PDG
 * values, that must be a documented, deliberate option (the Translation guide).
 *
 * Units: GeV for masses, GeV^2 microbarn for (hbar c)^2.
 * Fortran name of each constant in [brackets].
 */
#pragma once

namespace rcslacpol::constants {

inline constexpr double electron_mass = 0.000511;     ///< [ME] electron mass [GeV]
inline constexpr double electron_mass2 = 2.61121e-07; ///< [ME2] electron mass squared [GeV^2] (rounded value of ME*ME)
inline constexpr double nucleon_mass = 0.938272;      ///< [MN] nucleon mass = proton mass [GeV]
inline constexpr double nucleon_mass2 = 0.880354345984;  ///< [MN2] nucleon_mass squared [GeV^2]
inline constexpr double muon_mass = 0.105658;         ///< [MMU] muon mass [GeV]
inline constexpr double tau_mass = 1.7841;            ///< [MTAU] tau mass [GeV] (old value; PDG today 1.77686)
inline constexpr double pi = 3.141592654;             ///< [PI] pi, truncated as in the Fortran
inline constexpr double alpha = 0.00729735;           ///< [ALPHA] fine-structure constant
inline constexpr double charge_u = 0.66666667;        ///< [EU] u-quark charge (units of e)
inline constexpr double charge_d = -0.33333333;       ///< [ED] d-quark charge (units of e)
inline constexpr double deuteron_mass = 1.87561339;   ///< [MD] deuteron mass [GeV]
inline constexpr double pi0_mass = 0.1349739;         ///< [MPI] neutral-pion mass [GeV] (pion threshold)
inline constexpr double he3_mass = 2.80841;           ///< [MHE3] 3He nucleus mass [GeV]
inline constexpr double deg_to_rad = 1.745329252e-2;  ///< [RADCON] pi/180
inline constexpr double hbarc2 = 389.379;             ///< [HC2] (hbar c)^2 [GeV^2 microbarn]

}  // namespace rcslacpol::constants
