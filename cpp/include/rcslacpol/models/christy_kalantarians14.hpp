/*
 * christy_kalantarians14.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: newSFs.f (Fortran RCSLACPOL, 2021 version; S. E. Kuhn, file of
 *                  1/19/2026): RESCSP, DISP, RESCSN, RESMODP, RESMODN
 *                  (fits of M. E. Christy and N. Kalantarians, 2014)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file
 * @brief Proton and neutron sigma_T, sigma_L from the 2014 Christy-Kalantarians fits.
 *
 * What the model is: the same empirical resonance + non-resonant form as the 2009
 * Christy-Bosted proton fit (7 relativistic Breit-Wigners with energy-dependent widths
 * plus a smooth background), refitted in 2014.  The proton uses the 2009 routine
 * RESMOD507 unchanged except for a cut sigma = 0 below W^2 = 1.159 GeV^2 (RESMODP); the
 * neutron (RESMODN) uses the neutron mass, threshold guards and a different
 * longitudinal background, with parameters labelled in the Fortran "AV18 w/ CJ
 * Off-Shell ResNR v0".  Above W^2 = 9 GeV^2 the proton cross sections come from DISP:
 * ALLM97 F2 and Whitlow's R1990.
 *
 * Used by the 2021 F1F2new for SFChoice 20-22 (selected with models.model_set = 2021).
 * The Fortran gives no reference beyond the names; the 2009 form is M. E. Christy and
 * P. E. Bosted, Phys. Rev. C 81, 055213 (2010).
 *
 * Units: sigma in microbarn (the Fortran's "ub/Sr/GeV"), W^2 and Q^2 in GeV^2.
 * The REAL*4 literals of the Fortran have their decimal values here (Translation guide).
 */
#pragma once

#include "rcslacpol/models/christy_bosted09.hpp"

namespace rcslacpol::models {

/// Constants of DISP and RESMODN [Fortran name in brackets]; part of the fits.
namespace ck14 {
inline constexpr double neutron_mass = 0.939565;  ///< [mp] RESMODN
inline constexpr double disp_proton_mass = 0.938272;  ///< [mp2 = 0.938272**2] DISP
inline constexpr double disp_pi = 3.14159;            ///< [pi] DISP
inline constexpr double disp_alpha = 1. / 137.03599;  ///< [alpha] DISP (1/137.03599, REAL*4 there)
inline constexpr double w2_dis = 9.0;  ///< [9.0] RESCSP: above this W^2 the DIS fit DISP is used
inline constexpr double w2_cut_proton = 1.159;  ///< [1.159] RESMODP: sigma = 0 below this W^2
}  // namespace ck14

class ChristyKalantarians14 {
 public:
  ChristyKalantarians14();

  /// [RESCSP(w2,q2,sigtp,siglp)] proton sigma_T, sigma_L (2014 table; DISP above W^2 = 9).
  void rescsp(double w2, double q2, double& sigt, double& sigl) const;

  /// [RESCSN(w2,q2,xvaln,sigtn,sigln)] neutron sigma_T, sigma_L for the 100 parameters
  /// @p xvaln (0-based array of 100 values, Fortran xvaln(1..100)).
  void rescsn(double w2, double q2, const double* xvaln, double& sigt, double& sigl) const;
  /// RESCSN with the xvaln DATA of the 2021 F1F2new (the only call in RCSLACPOL).
  void rescsn(double w2, double q2, double& sigt, double& sigl) const;

  /// [RESMODP(sf,w2,q2,xval,sig)] = RESMOD507 with sigma = 0 for W^2 < 1.159.
  /// @p xval is 1-based (xval[1..50]).
  double resmodp(int sf, double w2, double q2, const double* xval) const;
  /// [RESMODN(sf,w2,q2,xval,sig)] neutron version (see the file comment).  1-based xval.
  static double resmodn(int sf, double w2, double q2, const double* xval);

  /// [DISP(w2,q2,sigt,sigl)] proton DIS sigma_T, sigma_L from ALLM97 F2 and R1990.
  static void disp(double w2, double q2, double& sigt, double& sigl);

  /// The xvaln DATA of the 2021 F1F2new (100 values, 0-based).
  static const double* f1f2new_xvaln();

 private:
  ChristyBosted09 cb_;  // provides RESMOD507
};

}  // namespace rcslacpol::models
