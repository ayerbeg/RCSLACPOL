/*
 * form_factors.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: newSFs.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Port of NewFORM, FFDnew, FFHE3new (newSFs.f, 2012 version).
#include "rcslacpol/models/form_factors.hpp"

#include <cmath>
#include <cstdio>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/core/fortran_compat.hpp"

namespace rcslacpol::models {

NucleonFormFactors nucleon_form_factors(int model, double Q2) {
  constexpr double nucleon_mass2_fit = ff2012::nucleon_mass2;
  constexpr double mu_p = proton_magnetic_moment, mu_n = neutron_magnetic_moment;
  NucleonFormFactors ff;
  const double tau = Q2 / (4.0 * nucleon_mass2_fit);
  if (model == 21) {
    ff.GEp = (1.0 + tau * (3.439 + tau * (-1.602 + tau * 0.068))) /
            (1.0 + tau * (15.055 + tau * (48.061 + tau * (99.304 + tau * (0.012 + tau * 8.65)))));
    ff.GMp = mu_p * (1.0 + tau * (-1.465 + tau * (1.26 + tau * 0.262))) /
            (1.0 + tau * (9.627 + tau * tau * tau * (11.179 + tau * 13.245)));
  } else if (model == 22) {
    ff.GEp = (1.0 + tau * (-1.651 + tau * (1.287 + tau * (-0.185)))) /
            (1.0 + tau * (9.531 + tau * (0.591 + tau * tau * tau * 4.994)));
    ff.GMp = mu_p * (1.0 + tau * (-2.151 + tau * (4.261 + tau * 0.159))) /
            (1.0 + tau * (8.647 + tau * (0.001 + tau * (5.245 + tau * (82.817 + tau * 14.191)))));
  } else {
    std::printf(" Wrong Farm Factor Model\n");
    return ff;
  }
  ff.GMn = mu_n / (1.0 + 3.26 * Q2 / (1 - 0.272 * Q2 / (1 + 0.0123 * Q2 / (1 - 2.52 * Q2 / (1 + 2.55 * Q2)))));
  const double t = 1.0 + Q2 / dipole_mass2;
  const double G_dipole = 1.0 / (t * t);
  ff.GEn = 0.888 * (-mu_n) * tau * G_dipole / (1.0 + 3.21 * tau);
  return ff;
}

void deuteron_form_factors(double Q2, double& GE, double& GM) {
  constexpr double BQA = 0.0046, BQB = 6.8, BQC = 9.44e-09, BQD = 5.46, BQE = 1.6588;
  constexpr double AQA = 24.4819, AQB = -75.0541, AQC = 162.5866, AQD = 3.1238, AQE = 1.3093;
  const double p = AQA * fc::ipow<4>(Q2) + AQB * fc::ipow<3>(Q2) + AQC * (Q2 * Q2) + AQD * Q2 + AQE;
  const double A_struct = 1.0 / (p * p);
  const double q = std::sqrt(Q2);
  const double d = q - BQE;
  const double B_struct = BQA * std::exp((-BQB) * Q2) + BQC * std::exp((-BQD) * (d * d));
  const double tau = Q2 / (4.0 * constants::deuteron_mass * constants::deuteron_mass);
  if (B_struct > 0.0)
    GM = std::sqrt(B_struct / (2.0 * tau));
  else
    GM = 0.0;
  if ((A_struct * (1.0 + tau)) > (tau * GM * GM))
    GE = std::sqrt(A_struct * (1.0 + tau) - tau * GM * GM);
  else
    GE = 0.0;
}

void he3_form_factors(double Q2, double& GE, double& GM) {
  constexpr double mu_he3 = ff2012::he3_magnetic_moment, he3_mass = ff2012::he3_mass;
  constexpr double hbarc2_GeV_fm = ff2012::hbarc2_GeV2_fm2;
  constexpr double AFC = 0.675, BFC = 0.366, CFC = 0.836, DFC = -0.00678, PFC = 0.9, Q0FC = 3.98;
  constexpr double AFM = 0.654, BFM = 0.456, CFM = 0.821;
  constexpr double AA = 0.034, BA = 2.72;
  // FC is a static local in the Fortran (-fno-automatic); every path below sets it
  // before use, so a plain local is equivalent.
  double F_charge = 0.0;
  const double tau = Q2 / (4.0 * he3_mass * he3_mass);
  const double Q2_fm = Q2 / hbarc2_GeV_fm;
  const double q_fm = std::sqrt(Q2_fm);
  if (Q2 < 0.8) {
    const double t = (q_fm - Q0FC) / PFC;
    F_charge = std::fabs(std::exp((-AFC) * AFC * Q2_fm) - BFC * BFC * Q2_fm * std::exp((-CFC) * CFC * Q2_fm) +
                   DFC * std::exp(-(t * t)));
  }
  const double F_magnetic = std::fabs(std::exp((-AFM) * AFM * Q2_fm) - BFM * BFM * Q2_fm * std::exp((-CFM) * CFM * Q2_fm));
  if (Q2 > 0.7) {
    const double A_struct = AA * std::exp((-BA) * Q2);
    const double F_charge_high = std::sqrt(std::fabs(A_struct * A_struct * (1.0 + tau) - F_magnetic * F_magnetic * mu_he3 * mu_he3 * tau));
    if (Q2 >= 0.8) {
      F_charge = F_charge_high;
    } else {  // continuity over the overlap region
      const double weight_high = (Q2 - 0.7) / 0.1;
      F_charge = weight_high * F_charge_high + (1.0 - weight_high) * F_charge;
    }
  }
  constexpr double Z = 2.0;  // absorb Z from the Mott cross section
  GE = Z * std::fabs(F_charge);
  GM = Z * mu_he3 * std::fabs(F_magnetic);
}

}  // namespace rcslacpol::models
