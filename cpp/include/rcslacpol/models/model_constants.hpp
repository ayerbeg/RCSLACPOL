/*
 * model_constants.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file model_constants.hpp
 * @brief Constants used by more than one file of the models module.
 *
 * Constants used by a single model are in that model's header; program-wide physical
 * constants are in core/constants.hpp.  Values are those of the Fortran, which writes
 * them out in each routine (newSFs.f NewFORM, F1F209.f F1F2QE09).
 */
#pragma once

namespace rcslacpol::models {

inline constexpr double proton_magnetic_moment = 2.792782;    ///< mu_p [nuclear magnetons]
inline constexpr double neutron_magnetic_moment = -1.913148;  ///< mu_n [nuclear magnetons]
inline constexpr double dipole_mass2 = 0.71;  ///< Lambda^2 of the dipole form factor [GeV^2]

}  // namespace rcslacpol::models
