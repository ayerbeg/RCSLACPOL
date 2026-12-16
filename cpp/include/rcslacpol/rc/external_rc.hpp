/*
 * external_rc.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: externnew.f, extern.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file external_rc.hpp
 * @brief External radiative correction: energy loss of the electron by bremsstrahlung in
 *        the target materials before and after the scattering.
 *
 * Mo & Tsai, Rev. Mod. Phys. 41, 205 (1969); Tsai, SLAC-PUB-848 (1971).  The measured
 * cross section is the internally radiated one folded with the energy-loss probabilities
 * I(E0, E, t) of eloss.hpp:
 *
 *   sigma_exp(E_s, E_p) = int dE int dE'  I(E_s, E, t_b)  sigma_int(E, E')  I(E', E_p, t_a)
 *
 * E_s = beam energy, E_p = detected energy, t_b / t_a = radiation lengths of material
 * before / after the scattering point (given by the target model, target/), sigma_int =
 * InternalRC::sigmar() (Born + internal RC + tails).  Two implementations:
 *   external_code = 2  externnew.f (nominal): integration variables u = y^(bt)
 *   external_code = 1  extern.f   (older):   direct variables E, E' and (W^2, Q^2),
 *                                            Runge-Kutta integrator
 * Each has a version for t_b = 0 (radiator only after the scattering, e.g. a target in
 * which the electron only crosses the exit window) and one for t_b, t_a > 0.
 *
 * The object keeps the state of the current calculation in public members, as the
 * Fortran COMMON blocks did, because the nested integrands read it.
 */
#pragma once
#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/core/context.hpp"
#include "rcslacpol/numerics/runge_kutta.hpp"
#include "rcslacpol/rc/eloss.hpp"
#include "rcslacpol/rc/internal_rc.hpp"

namespace rcslacpol::rc {

/// Constants of extern.f and externnew.f [Fortran value or name in brackets].
namespace external {
inline constexpr double proton_mass = constants::nucleon_mass;  ///< [DATA MP = 0.938272] elastic kinematics, every target [GeV]
inline constexpr double pi = constants::pi;                     ///< [DATA PI = 3.141592654]
inline constexpr double elastic_margin = 1.0e-5;  ///< [1.E-5] distance kept from the elastic peak [GeV] (E, E') or [GeV^2] (W^2)
inline constexpr double soft_cut_test = 0.05;     ///< [0.05] soft-photon cut Delta with external_cut_test [GeV]
inline constexpr double min_soft_probability = 0.001;  ///< [0.001] I3 is skipped when P_after is below this
}  // namespace external

/// Kinematics of the point being corrected (Fortran COMMON /KINLIST/); filled by the driver.
struct ExternalKinematics {
  double E_beam = 0;     ///< [E0] beam energy E_s [GeV]
  double E_prime = 0;    ///< [EPFINAL] detected scattered energy E_p [GeV]
  double theta_deg = 0;  ///< [THETA] scattering angle [deg]
  double E_vertex = 0;   ///< [E] current incident energy at the vertex (set by the integrands)
  double Z_eff = 0;      ///< [Z] effective atomic number of the radiators (target model)
  double x_cut = 0;      ///< [XCUT] with tails off: integrate only up to Bjorken x = x_cut
  /// Mass of the target nucleus [GeV] (d for ND3/LiD, 3He for HE3, else the proton); used for the
  /// elastic integration limits only with fix B55 (not in the Fortran; set by the driver).
  double nucleus_mass = external::proton_mass;
};

/// Current convolution settings (Fortran COMMON /KINLIST2/).
struct ConvolutionState {
  double soft_cut = 0;  ///< [DELTA] soft-photon cut Delta [GeV] (0.01; 0.05 with external_cut_test)
  double W2 = 0;        ///< [W2] current vertex W^2 of the (W^2, Q^2) integration (old version)
  double t_before = 0;  ///< [TB] radiation lengths before the scattering point
  double t_after = 0;   ///< [TA] radiation lengths after the scattering point
};

/// External radiative correction for one target configuration (see the file header).
class ExternalRC {
 public:
  /// @param ctx shared run state; @param internal  the internal RC providing sigma_int.
  ExternalRC(Context& ctx, InternalRC& internal) : ctx_(ctx), internal_(internal) {}

  ExternalKinematics kin;                   ///< filled by the driver before each call
  ConvolutionState state;                   ///< set by the sigma_external_* functions
  double outer_Ep_vertex = 0.0;             ///< [/KINLIST3/ EP] E' of the outer I4 integration
  BremsstrahlungConstants brems_constants;  ///< [/B_ELOSS/] F(Z), b of the current material

  // --- externnew.f (external_code = 2, nominal) ---
  /// [EXTERN1NEW] radiated cross section with t_b = 0: single convolution over E'.
  double sigma_external_new_after_only(double t_after);
  /// [EXTERN2NEW] radiated cross section with t_b, t_a: double convolution.
  double sigma_external_new(double t_before, double t_after);
  double new_integrand_Ep(double u);        ///< [EXTERNI2NEW] not called (kept for the unit test)
  double new_integrand_E(double u);         ///< [EXTERNI3NEW] integrand of I3
  double new_integrand_Ep_outer(double u);  ///< [EXTERNI4NEW] outer integrand of I4
  double new_integrand_E_inner(double u);   ///< [EXTERNI5NEW] inner integrand of I4

  // --- extern.f (external_code = 1); integrand_Ep() is also used by the new version ---
  /// [EXTERN1] radiated cross section with t_b = 0.
  double sigma_external_old_after_only(double t_after);
  /// [EXTERN2] radiated cross section with t_b, t_a.
  double sigma_external_old(double t_before, double t_after);
  double integrand_Ep(double Ep);           ///< [EXTERNI2] integrand of I2 (direct variable E')
  double old_integrand_E(double E);         ///< [EXTERNI3] integrand of I3 (direct variable E)
  double old_integrand_W2(double W2_value); ///< [EXTERNI4] outer integrand of I4 over W^2
  double old_integrand_Q2(double Q2_value); ///< [EXTERNI5] inner integrand of I4 over Q^2

 private:
  Context& ctx_;
  InternalRC& internal_;
  /// Runge-Kutta integrator of the old version; keeps its store of the last integrand
  /// values for the whole run, as the Fortran (defect B36).
  numerics::RungeKuttaQuadrature runge_kutta_;
  double y_ep_never_set_ = 0.0;   ///< EXTERNI5NEW local YEP: never assigned in the Fortran (B32)
  double y_after_current_ = 0.0;  ///< y of the outer I4 integration (used only with the B32/B33 fix)

  /// Sets the radiators and the soft-photon cut of a convolution (start of every
  /// EXTERN* routine); returns the cut Delta [GeV].
  double begin_convolution(double t_before, double t_after);
  /// @p result x (1 - beam depolarization at the current vertex energy) when polarized
  /// cross sections and beam_depolarization are on, else @p result (EXTERNI3, I5, I3NEW, I5NEW).
  double apply_beam_depolarization(double result) const;
  /// Mass of the elastic kinematics that limit the integrations: the proton mass for every
  /// target (Fortran), or kin.nucleus_mass with fix B55.
  double elastic_limit_mass() const;
};

}  // namespace rcslacpol::rc
