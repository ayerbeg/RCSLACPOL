/*
 * r1998.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: r1998.f, rdcorr.f (Fortran RCSLACPOL, 2012 version)
 *                  (fit of the E143 Collaboration, Phys. Lett. B 452 (1999) 194)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file r1998.hpp
 * @brief R = sigma_L/sigma_T, E143 world fit "R1998".
 *
 * What the model is: a fit to the world measurements of R = sigma_L/sigma_T in DIS,
 * made by E143 with three phenomenological forms R_a, R_b, R_c (three parameters each,
 * fitted in the variable log(1 + R/2)); their average is R and their spread the model
 * uncertainty.  Used by the 2012 code for R in the DIS region (and for dR in the
 * resonance region).
 *
 * Port of r1998.f (SUBROUTINE R1998, FUNCTION DR1998); the Fortran says only "see
 * Reference".  Reference: K. Abe et al. (E143), Phys. Lett. B 452, 194 (1999),
 * hep-ex/9808028.
 * The routine returns the average of the three models R_a, R_b, R_c; below
 * Q2 = 0.2 GeV^2 the value at Q2 = 0.2 is scaled linearly to 0 (local modification
 * of 11/2001 documented in the Fortran).
 */
#pragma once

namespace rcslacpol::models {

struct R1998Result {
  double R = 0.0;   ///< sigma_L/sigma_T
  double dR = 0.0;  ///< absolute uncertainty
  bool in_fit_range = true;  ///< [GOODFIT] false outside x >= 0.02, Q2 >= 0.3 GeV^2
};

/// [R1998(X,Q2,R,DR,GOODFIT)] R and its uncertainty at (x, Q2 [GeV^2]).  Unlike the Fortran, Q2 is not modified (the Fortran
/// modifies and restores its argument, which is equivalent).
R1998Result r1998(double x, double q2);

/// DR1998(X,Q2): statistical part of the uncertainty.
double dr1998(double x, double q2);

/// [R1990(X,Q2,R,DR,GOODFIT)] Whitlow's R1990 fit (SLAC-Report-357, 1990): average of three
/// models R_A, R_B, R_C; dR = sqrt(D1^2 + D2^2 + D3^2) with D1 = dr1990 (statistics), D2 the
/// spread of the models, D3 = 0.023 (1 + R/2) (x1.5 for Q2 < 1 or x < 0.1, radiative
/// corrections).  in_fit_range = (Q2 >= 0.3).  Port of the copy in the 2021 newSFs.f
/// (used by DISP, the DIS part of the 2014 Christy-Kalantarians proton fit).
R1998Result r1990(double x, double q2);

/// DR1990(X,Q2): statistical part of the R1990 uncertainty (Q2 frozen at 64 GeV^2 above).
double dr1990(double x, double q2);

/// rdcorr(w2,q2,drd): Christy-Bosted correction factor for R_d (E06-009), used by the
/// "dr" variant of F1F2IN09.  Port of rdcorr.f; q2 is unused (as in the Fortran).
double rdcorr(double w2, double q2);

}  // namespace rcslacpol::models
