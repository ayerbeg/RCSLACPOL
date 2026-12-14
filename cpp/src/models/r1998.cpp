/*
 * r1998.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: r1998.f, rdcorr.f (Fortran RCSLACPOL, 2012 version)
 *                  (fit of the E143 Collaboration, Phys. Lett. B 452 (1999) 194)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Port of r1998.f and rdcorr.f.  The single-precision literals of the Fortran are
// double-precision values here (the Translation guide, numerical conventions).
#include "rcslacpol/models/r1998.hpp"

#include <cmath>

#include "rcslacpol/core/fortran_compat.hpp"

namespace rcslacpol::models {

using fc::ipow;

double dr1998(double x, double q2) {
  return .0078 - .013 * x + (.070 - .39 * x + .70 * ipow<2>(x)) / (1.7 + q2);
}

R1998Result r1998(double x, double q2_in) {
  static constexpr double A[6] = {4.8520E-02, 5.4704E-01, 2.0621E+00,
                                  -3.8036E-01, 5.0896E-01, -2.8548E-02};
  static constexpr double B[6] = {4.8051E-02, 6.1130E-01, -3.5081E-01,
                                  -4.6076E-01, 7.1697E-01, -3.1726E-02};
  static constexpr double C[6] = {5.7654E-02, 4.6441E-01, 1.8288E+00,
                                  1.2371E+01, -4.3104E+01, 4.1741E+01};
  const double Q2_LIMIT = .2;  // REAL*8 Q2_LIMIT/.2/  (single-precision DATA value)

  R1998Result out;
  out.in_fit_range = !((x < 0.02) || (q2_in < 0.3));
  double q2 = q2_in;
  if (q2 < Q2_LIMIT) q2 = Q2_LIMIT;

  const double fac = 1.0 + 12.0 * q2 / (q2 + 1.0) * (ipow<2>(.125) / (ipow<2>(.125) + ipow<2>(x)));
  const double rlog = fac / std::log(q2 / .04);
  double qp2 = (A[1] / std::pow(ipow<4>(q2) + ipow<4>(A[2]), .25)) * (1.0 + A[3] * x + A[4] * ipow<2>(x));
  const double r_a = A[0] * rlog + qp2 * std::pow(x, A[5]);
  qp2 = (1.0 + B[3] * x + B[4] * ipow<2>(x)) * (B[1] / q2 + B[2] / (ipow<2>(q2) + .09));
  const double r_b = B[0] * rlog + qp2 * std::pow(x, B[5]);
  const double q2thr = C[3] * (x) + C[4] * ipow<2>(x) + C[5] * ipow<3>(x);
  qp2 = C[1] / std::sqrt(ipow<2>(q2 - q2thr) + ipow<2>(C[2]));
  const double r_c = C[0] * rlog + qp2;
  double R = (r_a + r_b + r_c) / 3.0;
  const double d1 = dr1998(x, q2);
  const double d2 = std::sqrt((ipow<2>(r_a - R) + ipow<2>(r_b - R) + ipow<2>(r_c - R)) / 2.0);
  double d3 = .023 * (1.0 + .5 * R);
  if (q2 < 1.0 || x < 0.1) d3 = 1.5 * d3;
  out.dR = std::sqrt(ipow<2>(d1) + ipow<2>(d2) + ipow<2>(d3));
  // Q2 restored (Q2 = Q2_SAVE)
  if (q2_in < Q2_LIMIT) R = q2_in / Q2_LIMIT * R;
  out.R = R;
  return out;
}

double rdcorr(double w2, double /*q2*/) {
  // REAL*8 a(15) assigned from single-precision literals.
  const double a[16] = {0.0,
                        3.95782e-01, 8.78634e-01, 1.44187e-01, 2.11798e-01, 1.66622e+00,
                        3.34587e-01, 2.00212e-01, 2.16980e+00, -6.63565e-01, 2.09388e-01,
                        2.95009e+00, 6.68717e-01, 3.74751e-01, -3.20000e+00, -3.20000e+00};
  const double x = w2;
  return -0.37 + a[1] * std::exp(-0.5 * ipow<2>((x - a[2]) / a[3])) +
         a[4] * std::exp(-0.5 * ipow<2>((x - a[5]) / a[6])) +
         a[7] * std::exp(-0.5 * ipow<2>((x - a[8]) / a[9])) +
         a[10] * std::exp(-0.5 * ipow<2>((x - a[11]) / a[12])) +
         a[13] / (1. + std::exp(a[14] * (x + a[15])));
}

}  // namespace rcslacpol::models
