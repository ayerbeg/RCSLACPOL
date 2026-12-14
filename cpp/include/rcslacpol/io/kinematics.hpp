/*
 * kinematics.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (input part) (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file kinematics.hpp
 * @brief Kinematic points of a run: reading (legacy file, named-column table, inline
 *        list, grid) and the derived inclusive variables.
 *
 * The RC engine needs, per point, the beam energy E, the scattered energy E', the
 * scattering angle theta and x_cut (plus the electron azimuth phi for an arbitrarily
 * polarized target).  Points given as (E, x, Q^2) or (E, W, Q^2), or on a grid in x or W,
 * are converted to (E, E', theta) with the nucleon mass M = 0.938272 GeV used by the code:
 *   nu = E - E',  Q^2 = 4 E E' sin^2(theta/2),  x = Q^2 / (2 M nu),  W^2 = M^2 + 2 M nu - Q^2.
 */
#pragma once
#include <string>
#include <vector>

#include "rcslacpol/io/run_config.hpp"

namespace rcslacpol::kinematics {

/// One kinematic point, as given to the RC engine.
struct KinematicPoint {
  double E_GeV = 0.0;       ///< beam energy
  double Eprime_GeV = 0.0;  ///< scattered-electron energy
  double theta_deg = 0.0;   ///< scattering angle
  double x_cut = 0.99;      ///< definition of the radiative dilution f_rc (see run file)
  double phi_deg = 0.0;     ///< azimuth of the scattered electron (arbitrary polarization only)
};

/// Inclusive variables of a point (pure kinematics, nucleon mass M = 0.938272 GeV).
struct DerivedKinematics {
  double nu_GeV, Q2_GeV2, x, W_GeV, y, epsilon;
};
DerivedKinematics derive(const KinematicPoint& p);

/// All points of a run, in input order.  Throws std::runtime_error with the file name
/// and line number on any malformed input.  `arbitrary_polarization` selects whether
/// the legacy file carries the 5th column (phi).
std::vector<KinematicPoint> load(const config::KinematicsSettings& k, double default_x_cut,
                                 bool arbitrary_polarization);

/// E' for given beam energy, angle and Bjorken x (or W); throws if unphysical.
double eprime_from_x(double E, double theta_deg, double x);
double eprime_from_W(double E, double theta_deg, double W);

}  // namespace rcslacpol::kinematics
