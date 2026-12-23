/*
 * christy21.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: f1f221redux.f (Fortran RCSLACPOL, 2021 version): SF21, RESCSP21,
 *                  RESCSN21, RESMODP21, RESMODN21
 *                  (F1F221 v0.997 of M. E. Christy et al., April 2021, reduced to the
 *                  p, n routines by S. E. Kuhn, June 2021)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file
 * @brief Proton and neutron F1, FL, F2 from the 2021 Christy et al. fits (SF21).
 *
 * What the model is: empirical fits of sigma_T and sigma_L for the proton (RESMODP21)
 * and the neutron (RESMODN21): 7 relativistic Breit-Wigners (the 2-pion threshold of the
 * 2009 form replaced by the eta threshold) plus a non-resonant background in the
 * variable xpr, with the pi and eta thresholds.  According to its header the neutron fit
 * uses inclusive deuteron and BONuS tagged n/d data (M. E. Christy, N. Kalantarians,
 * J. Either, W. Melnitchouk, "to be published"); range W^2 < 32, Q^2 < 32 GeV^2.
 * Unlike the 2014 fit there is no switch to a DIS fit at large W^2 (commented out in
 * the Fortran).
 *
 * Used by the 2021 F1F2new for SFChoice 23-25 (models.model_set = 2021).
 * Units: sigma in microbarn, W^2 and Q^2 in GeV^2.  REAL*4 literals have their decimal
 * values here (Translation guide); the Fortran's alpha = 1/137.03599 is a REAL*4
 * division there.
 */
#pragma once

namespace rcslacpol::models {

/// Constants of f1f221redux.f [Fortran name in brackets]; part of the fits.
namespace christy21 {
inline constexpr double proton_mass = 0.9382727;  ///< [mp] RESMODP21
inline constexpr double neutron_mass = 0.939565;  ///< [mp] RESMODN21
inline constexpr double pion_mass = 0.134977;     ///< [mpi] pi0 mass
inline constexpr double eta_mass = 0.547862;      ///< [meta]
inline constexpr double sf21_mass = 0.938272;     ///< [mp] SF21 (x and the sigma -> F conversion)
inline constexpr double sf21_pi = 3.14159;        ///< [pi] SF21
inline constexpr double sf21_alpha = 1. / 137.03599;  ///< [alpha] SF21
}  // namespace christy21

struct Christy21SF {
  double F1p = 0, FLp = 0, F2p = 0;  ///< proton
  double F1n = 0, FLn = 0, F2n = 0;  ///< neutron
};

/// [SF21(w2,q2,F1p,FLp,F2p,F1n,FLn,F2n)] proton and neutron structure functions.
Christy21SF sf21(double w2, double q2);

/// [RESCSP21(w2,q2,sigtp,siglp)] proton sigma_T, sigma_L [microbarn].
void rescsp21(double w2, double q2, double& sigt, double& sigl);
/// [RESCSN21(w2,q2,sigtn,sigln)] neutron sigma_T, sigma_L [microbarn].
void rescsn21(double w2, double q2, double& sigt, double& sigl);

/// [RESMODP21(sf,w2,q2,xval,sig)] sf = 1 transverse, 2 longitudinal.  1-based xval[1..50].
double resmodp21(int sf, double w2, double q2, const double* xval);
/// [RESMODN21(sf,w2,q2,xval,sig)] neutron version: neutron mass, monopole scale 1.1
/// instead of 1.05, offset 2.51 instead of 2.0 in the transverse background exponents.
double resmodn21(int sf, double w2, double q2, const double* xval);

}  // namespace rcslacpol::models
