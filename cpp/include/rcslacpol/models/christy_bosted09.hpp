/*
 * christy_bosted09.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: F1F209.f, f1f209_dr.f (Fortran RCSLACPOL, 2012 version);
 *                  F1F207.f (F1F2IN07, F1F2QE07; S. Kuhn 2026)
 *                  (M. E. Christy, P. E. Bosted)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file christy_bosted09.hpp
 * @brief Christy-Bosted (2009) fits of inclusive inelastic and quasi-elastic F1, F2
 *        for p, n, d and nuclei.
 *
 * What the model is: empirical fits to the inclusive electron cross sections in the
 * resonance region and above (W < 3 GeV, Q^2 < ~10 GeV^2): for the proton a sum of
 * Breit-Wigner resonances (labelled in the Fortran P33(1232), S11(1535), D13(1520),
 * F15(1680), "S15(1650)", P11(1440) and a 4th-resonance-region state) plus a smooth
 * non-resonant background, separately for sigma_T and sigma_L; deuteron and neutron
 * from Fermi-smeared nucleon fits; quasi-elastic and nuclear (A > 2) contributions by
 * superscaling.  Used by the 2012 code for F1, F2 in the resonance region.
 *
 * Port of F1F209.f (P.E. Bosted, M.E. Christy, V. Mamyan) and of its variant
 * f1f209_dr.f, which RCSLACPOL links side by side:
 *  - proton:   M.E. Christy, P.E. Bosted, Phys. Rev. C 81, 055213 (2010), arXiv:0712.3731
 *  - deuteron/neutron: P.E. Bosted, M.E. Christy, Phys. Rev. C 77, 065206 (2008), arXiv:0711.0159
 *  - nuclei A>2: superscaling (Sick, Donnelly, Maieron, nucl-th/0109032), Bosted-Mamyan
 *    corrections (COMMON /PARCORR/), EMC-effect fit FITEMC.
 *
 * Variant::DR reproduces f1f209_dr.f ("dr" routines), which differs from F1F209.f in:
 *  1. F1F2IN09: R_d corrected by (1+rdcorr(W2)) (E06-009); neutron R derived from it.
 *  2. pind/resd: the fine 200-bin Fermi smearing is used up to W2 = 4 (instead of 1.30).
 *  3. RESMODD: F1 multiplied by (1 + 0.0009 W2^2.5).
 *  4. F1F2QE09: W2 stretched by 10 % around the q.e. peak (fac = 1.10) for the
 *     deuteron PWIA kinematics and F2, F1 scaled by sqrt(fac); new GMn correction and
 *     new GEp, GMp parameterisations (JRA fits "with Hall A data").
 *
 * Internal names (christy507, resmod507, resmodd, pind, resd, mec2009, fitemc, ...)
 * are those of the published Fortran on purpose, so that the two can be compared.
 *
 * Precision: the Fortran's single-precision literals, REAL*4 variables (PM in F1F2IN09,
 * many intermediates in F1F2QE09, FITEMC) and DATA tables are double precision here
 * (the Translation guide).  The side effect of
 * RESMODD writing the files nhd.tbl1/nhd.tbl2 on its first call is NOT reproduced.
 */
#pragma once
#include <array>
#include <vector>

#include "rcslacpol/models/model_constants.hpp"

namespace rcslacpol::models {

/// Constants of the Christy-Bosted code [Fortran name in brackets].  They are part of the
/// fits (the parameters were obtained with these values), so they are kept exactly as in
/// F1F209.f, including the different precision with which the Fortran writes the nucleon
/// mass in different routines.  Masses in GeV.
namespace cb09 {
inline constexpr double proton_mass = 0.9382727;  ///< [mp] christy507, RESMOD507, RESMODD
inline constexpr double proton_mass2 = proton_mass * proton_mass;  ///< [mp2]
inline constexpr double pion_mass = 0.135;  ///< [mpi] pion mass (rounded pi0 mass): pi N channel
inline constexpr double eta_mass = 0.547;   ///< [meta] eta mass: eta N channel
inline constexpr double nucleon_mass_smearing = 0.9383;  ///< [am] pind, resd, mec, MEC2009
inline constexpr double deuteron_mass = 1.8756;          ///< [amd] pind, resd, F1F2QE09
inline constexpr double proton_mass_F1F2 = 0.93828;  ///< [PM, amp] F1F2IN09 (REAL*4 there), F1F2QE09
inline constexpr double pi = 3.141593;               ///< [pi] RESMODD, christy507 (6 digits)
inline constexpr double alpha = 1. / 137.036;        ///< [alpha] fine-structure constant
inline constexpr double hbarc2_microbarn = 0.3894e3;  ///< (hbar c)^2 [GeV^2 microbarn]: sigma -> F1
inline constexpr double height_q2_scale = 0.91;  ///< Q^2 scale of the resonance heights [GeV^2]
inline constexpr double lambda_qcd = 0.330;      ///< scale of the log-log Q^2 variable t [GeV]
inline constexpr double w2_min = 1.155;          ///< smallest W^2 of the nucleon fits [GeV^2]
inline constexpr double w2_min_nuclear = 1.159;  ///< the same in the A > 2 smearing loop [GeV^2]
}  // namespace cb09

class ChristyBosted09 {
 public:
  enum class Variant { Standard, DR };
  explicit ChristyBosted09(Variant v = Variant::Standard);

  /// [F1F2IN09(Z,A,QSQ,Wsq,F1,F2,rc)] inelastic F1, F2 per nucleus at (qsq = Q^2,
  /// wsq = W^2) [GeV^2].  @p rc (= R) is in/out: when no branch sets it (A < 2 and
  /// W^2 <= 1.155) it is left unchanged, as in the Fortran.
  void inelastic_F1F2(double Z, double A, double qsq, double wsq, double& F1, double& F2, double& rc);
  /// [F1F2QE09(Z,A,qsq,wsq,F1,F2)] quasi-elastic F1, F2 per nucleus (zero for A = 1).
  void quasielastic_F1F2(double Z, double A, double qsq, double wsq, double& F1, double& F2);
  /// [F1F2IN07] 2007 version of inelastic_F1F2 (F1F207.f, model code 10; standard
  /// variant only).  Same as F1F2IN09 for A <= 2; for A > 2 different Fermi smearing,
  /// no MEC, no P() corrections.
  void inelastic_F1F2_2007(double Z, double A, double qsq, double wsq, double& F1, double& F2, double& rc);
  /// [F1F2QE07] 2007 version of quasielastic_F1F2 (standard variant only).
  void quasielastic_F1F2_2007(double Z, double A, double qsq, double wsq, double& F1, double& F2);

  // --- building blocks, public for unit validation -------------------------------
  /// christy507: free-proton F1, R, sigma_T, sigma_L.
  void christy507(double w2, double q2, double& F1, double& R, double& sigt, double& sigl) const;
  /// RESMOD507(sf,...): sigma_T (sf=1) or sigma_L (sf=2); xval is 1-based [1..50].
  double resmod507(int sf, double w2, double q2, const double* xval) const;
  /// RESMODD: F1 of the average free nucleon (deuteron fit parameters XVALD0).
  double resmodd(double w2, double q2) const;
  /// pind: Fermi-smeared proton in the deuteron.
  void pind(double w2, double q2, double& F1, double& R, double& sigt, double& sigl) const;
  /// resd: deuteron F1 per nucleon (smeared resmodd + MEC).
  double resd(double q2, double w2) const;
  /// MEC2009: dip-region term for A>2.
  double mec2009(double z, double a, double q2, double w2) const;
  /// mec: deuteron MEC term (f1 only is used).
  double mec_f1(double q2, double w2) const;
  /// FITEMC (REAL*4 function in the Fortran): EMC ratio fit, 1 for A<2.5.
  static double fitemc(double x, double a, bool& in_fit_range);

  Variant variant() const { return v_; }

 private:
  Variant v_;
  std::vector<std::array<double, 8>> sigr_;  ///< RESMODD table sigr(iw,i), iw=0..5000, i=1..7
  double pzmin_ = 0.0;  ///< local of F1F2QE09 kept between calls (-fno-automatic semantics)
  double pzmin07_ = 0.0;  ///< the same for F1F2QE07
  void quasielastic_impl(double Z, double A, double qsq, double wsq, double& F1, double& F2, bool fit2007);
  void init_resmodd_table();

  /// Fermi smearing of the deuteron used by pind and resd: for each bin of the nucleon
  /// momentum distribution (20 bins above W^2 = thr, 200 below) calls
  /// add(w2p, weight, norm) with the smeared W'^2 > cb09::w2_min, the bin weight and its
  /// normalisation (10 or 100); the caller accumulates value * weight / norm.
  template <class Add>
  void smear_deuteron(double w2, double q2, Add&& add) const;
};

namespace cb09 {
/// Kinematics of the decay channels of a resonance of mass m (or of the final state at
/// W = m), as written in RESMODD and RESMOD507: photon energy in the lab and in the c.m.,
/// c.m. momenta of the pion, of the two-pion system and of the eta.
struct ResonanceKinematics {
  double k_lab, k_cm;            ///< [k, kcm] equivalent photon energy, lab and c.m. [GeV]
  double p_pi, p_2pi, p_eta;     ///< [ppicm, ppi2cm, petacm] c.m. momenta [GeV]
};
/// @param m the mass (or W), @param m2 its square as the caller computes it.
ResonanceKinematics resonance_kinematics(double m, double m2);

/// Energy-dependent partial width [pwid]: gamma0 (p/p_r)^power * ((p_r^2+x0^2)/(p^2+x0^2))^damp.
double partial_width(double gamma0, double p, double p_r, double x0, double power, double damp);
/// Photon-width factor [pgam / intwidth]: (k/k_r)^2 (k_r^2+x0^2)/(k^2+x0^2).
double photon_width_factor(double k, double k_r, double x0);
/// Breit-Wigner [width*pgam/((W^2-m^2)^2+(m width)^2)].
double breit_wigner(double w2, double m, double width, double pgam);
/// F1 from the transverse cross section sigma_T [microbarn]: sigma (W^2-M^2)/(8 pi^2 alpha hbarc^2).
double f1_from_sigma_t(double sigma_t, double w2);
/// Energy transfer nu = (W^2 - M^2 + Q^2)/(2M) for nucleon mass M [GeV].
double energy_transfer(double w2, double q2, double M);
/// Fermi momentum kf and separation energy Es [GeV] of nucleus A (the IF chain of
/// F1F2IN09 and F1F2QE09; A = 2 only in F1F2QE09).  Zero for A = 1.
void fermi_parameters(int A, double& kf, double& Es);
/// The same for F1F2IN07 (A >= 3; zero otherwise) and F1F2QE07 (A >= 2).
void fermi_parameters_in2007(int A, double& kf, double& Es);
void fermi_parameters_qe2007(int A, double& kf, double& Es);
}  // namespace cb09

}  // namespace rcslacpol::models
