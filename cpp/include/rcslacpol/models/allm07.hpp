/*
 * allm07.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: f2allm.f (Fortran RCSLACPOL, 2012 version)
 *                  (D. Gabbert, L. De Nardo)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file allm07.hpp
 * @brief sigma_tot(gamma* p) and F2^p from the ALLM functional form, 2007 refit.
 *
 * What the model is: the ALLM parametrization (Abramowicz, Levin, Levy, Maor) of the
 * total virtual-photon proton cross section, sigma_tot = sigma_T + sigma_L, as a sum of
 * a Pomeron and a Reggeon term, F2 = Q^2/(Q^2 + m0^2) (F2_P + F2_R), refitted in 2007
 * to the world data including HERA.  Used by the 2012 code for the proton F2 in the
 * DIS region (W^2 > 6-9 GeV^2).
 *
 * Port of f2allm.f (SUBROUTINE SIGMATOT_PARAM) by D. Gabbert and L. De Nardo,
 * DESY 07-107, arXiv:0708.3196 (as cited in the Fortran).  Parameters and covariance
 * matrix are read from F2ALLM07.inp1 / F2ALLM07.inp2 (23 parameters).  The local names
 * in allm07.cpp (XP, XR, AP, BP, CP, AR, BR, CR, T, ...) follow the published code and
 * the ALLM notation on purpose.
 *
 * The Fortran PARAMETERs PI=3.14159, MP=0.9382723, ALPHA=0.00729735257,
 * HBARC=1.97327E-16, MPBARN=1.E-28 are single-precision literals assigned to DOUBLE
 * PRECISION names; here they have their decimal values in double precision.
 */
#pragma once
#include <array>
#include <string>

namespace rcslacpol::models {

/// PARAMETERs of f2allm.f [Fortran name in brackets].  They belong to the published fit,
/// so they keep their values (PI with 6 digits, its own proton mass).
namespace allm07 {
inline constexpr double pi = 3.14159;           ///< [PI]
inline constexpr double proton_mass = 0.9382723;  ///< [MP] proton mass [GeV]
inline constexpr double alpha = 0.00729735257;  ///< [ALPHA] fine-structure constant
inline constexpr double hbarc = 1.97327E-16;    ///< [HBARC] hbar c [GeV m]
inline constexpr double m2_per_barn = 1.E-28;   ///< [MPBARN] m^2 per barn
}  // namespace allm07

struct AllmResult {
  double sigma_tot = 0, sigma_tot_error = 0;  ///< sigma_tot(gamma* p) and its error [microbarn]
  double F2 = 0, F2_error = 0;                ///< F2 and its error (-999 for Q2 = 0)
  double x = 0, W2 = 0;  ///< kinematics after the call (the Fortran overwrites one of them)
};

class Allm07 {
 public:
  /// Reads F2ALLM07.inp1/inp2 from @p data_dir.  Throws std::runtime_error on failure.
  explicit Allm07(const std::string& data_dir = ".");

  /// [SIGMATOT_PARAM] sigma_tot and F2 of the proton.  input_mode == 2: (Q2, W2) are the
  /// input and x is recomputed; otherwise (x, Q2) are the input and W2 is recomputed.
  AllmResult evaluate(double x, double Q2, double W2, int input_mode) const;

 private:
  std::array<double, 24> par_{};   // 1-based
  std::array<double, 24> epar_{};  // 1-based (unused, read for completeness)
  std::array<std::array<double, 24>, 24> cov_{};  // 1-based
};

/// Parameters of the ALLM97 fit (Abramowicz and Levy, hep-ph/9712415) as written in the
/// f2allm routine of the 2021 newSFs.f [Fortran PARAMETER names]: Pomeron (S1x, A1x, B1x,
/// M12) and Reggeon (S2x, A2x, B2x, M22) terms.  REAL*4 literals in the Fortran.
namespace allm97 {
inline constexpr double S11 = 0.28067, S12 = 0.22291, S13 = 2.1979;  ///< Pomeron
inline constexpr double A11 = -0.0808, A12 = -0.44812, A13 = 1.1709;
inline constexpr double B11 = 0.60243 * 0.60243, B12 = 1.3754 * 1.3754, B13 = 1.8439;
inline constexpr double M12 = 49.457;
inline constexpr double S21 = 0.80107, S22 = 0.97307, S23 = 3.4942;  ///< Reggeon
inline constexpr double A21 = 0.58400, A22 = 0.37888, A23 = 2.6063;
inline constexpr double B21 = 0.10711 * 0.10711, B22 = 1.9386 * 1.9386, B23 = 0.49338;
inline constexpr double M22 = 0.15052;
inline constexpr double M02 = 0.31985, LAM2 = 0.065270, Q02 = 0.46017 + LAM2;
inline constexpr double XMP2 = 0.8802;  ///< [XMP2] proton mass squared of the fit [GeV^2]
}  // namespace allm97

/// [f2allm(x,q2,f2a), 2021 newSFs.f] F2 of the proton from ALLM97 (no error).  Used by DISP
/// (DIS part of the 2014 Christy-Kalantarians proton fit).  Not the same parametrization
/// as Allm07 (SIGMATOT_PARAM of f2allm.f).
double allm97_F2(double x, double q2);

}  // namespace rcslacpol::models
