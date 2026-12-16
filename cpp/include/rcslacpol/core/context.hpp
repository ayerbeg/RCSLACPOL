/*
 * context.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: the COMMON blocks of instruct.inc, radcon.inc (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file context.hpp
 * @brief Run-time state shared by the models, the radiative-correction integrators and the
 *        target integrations.
 *
 * The Fortran passes this state through COMMON blocks; here it is one `Context` object,
 * created by the driver (src/driver/engine.cpp) from the run configuration and passed by
 * reference to every component (no global variables):
 *   - Flags         model choices and switches   (Fortran /INSTRUCTL/, /INSTRUCTi/, /INSTRUCTc/)
 *   - RunConstants  target/lepton constants and integration settings (Fortran /RADCONST/)
 *   - Fixes         optional corrections of documented defects (the defect list of the Translation guide)
 *
 * Integer "codes" are the numbers of the original control file (documented in
 * include/rcslacpol/io/run_config.hpp, where the typed, named options of the run file are translated into
 * them).  Fortran names are given in [brackets].
 *
 * Note: a few components also *write* to this state during a calculation, exactly as the
 * Fortran does (e.g. the internal RC sets the target mass for the elastic or quasi-elastic
 * tail).  That is part of the faithful behaviour and is documented where it happens.
 */
#pragma once
#include <string>

namespace rcslacpol {

/// Model choices and switches of the calculation.
struct Flags {
  // --- what to calculate [/INSTRUCTL/] ---
  bool internal_peaking = false;  ///< [INTPEAKING] internal RC in the peaking approximation (else exact)
  bool external_peaking = false;  ///< [EXTPEAKING] external RC in the peaking approximation (else full)
  bool do_polarized = false;      ///< [FL_POL] compute the polarized cross sections
  bool do_unpolarized = false;    ///< [FL_UNPOL] compute the unpolarized cross sections
  bool tails_on = false;          ///< [TAIL_ON] include the elastic and quasi-elastic radiative tails
  bool beam_depolarization = false;  ///< [DEPOL] include the depolarization of the beam by bremsstrahlung
  bool multi_soft_photons = false;   ///< [MULTISOFT] exponentiate the soft-photon correction
  bool suppress_resonances = false;  ///< [NORES] remove the resonances from the unpolarized model

  // --- systematic-study switches (control-file names) ---
  bool radiators_minus_5pct = false;  ///< [TARGNEG] all radiator thicknesses x 0.95
  bool radiators_plus_5pct = false;   ///< [TARGPOS] all radiator thicknesses x 1.05
  bool external_cut_test = false;     ///< [DELTEST] soft cut of the external RC = 0.05 GeV instead of 0.01
  bool external_Z_test = false;       ///< [ZTEST] Z = 1 in the external RC
  // Generalised versions (not in the Fortran; the switches above take precedence and give
  // exactly the Fortran numbers):
  double radiator_scale = 1.0;      ///< factor on t_b and t_a (TARGNEG = 0.95, TARGPOS = 1.05)
  double external_soft_cut = 0.01;  ///< soft-photon cut Delta of the external RC [GeV] (DELTEST = 0.05)

  // --- model codes [/INSTRUCTi/]; meaning of each value: include/rcslacpol/io/run_config.hpp ---
  int unpolarized_model_code = 0;    ///< [IUNPOL] set to 12 by the internal RC (no other value used in 2012)
  int g2_model_code = 0;             ///< [IPOL] g2/A2 in the DIS region: 1 WW ... 7 Soffer limit
  int form_factor_model_code = 0;    ///< [IFFMOD] nucleon form factors (overwritten to 21/22, defect B04)
  int pauli_suppression_code = 0;    ///< [IPAULI] quasi-elastic Pauli suppression: 1 Stein ... 5 none
  int polarized_resonance_code = 0;  ///< [IPOLRES] polarized resonance model (forced to 1 in 2012)
  int dis_A1_model_code = 0;         ///< [IA1] DIS A1 fit: 4 nominal, 5 +1 sigma, 6 -1 sigma
  int external_code = 0;             ///< [IEXTERNAL] external RC code: 1 extern.f, 2 externnew.f
  int resonance_asymmetry_choice = 0;  ///< [AsymChoice] resonance A1/A2 tables: 11 nominal, 12-15 variations
  int unpolarized_sf_choice = 0;       ///< [SFchoice] F1/F2 model: 11-19 (CB09 variants and errors)
  // Control-file settings without effect in the 2012 code (kept for the record, defect B47):
  bool legacy_nmc = false, legacy_bodek1 = false, legacy_error = false;  ///< [NMC, BODEK1, ERROR]

  // --- [/INSTRUCTc/] ---
  std::string experiment;  ///< [EXPER] 4-character experiment name used by the target integration
  std::string target;      ///< [TARG] target of the run: NH3, ND3, LID, HE3 or NEU
};

/// Target and lepton constants, set per kinematic point by the internal RC, and the
/// integration settings set once by the driver.
struct RunConstants {
  double target_mass = 0;         ///< [M] mass of the target for the current tail [GeV]: nucleon, d or 3He
  double target_mass2 = 0;        ///< [M2] target_mass^2 [GeV^2]
  double lepton_mass = 0;         ///< [ML] incident lepton mass [GeV] (electron or muon)
  double lepton_mass2 = 0;        ///< [ML2] lepton_mass^2 [GeV^2]
  double muon_mass2 = 0;          ///< [MMU2] muon mass^2 (vacuum polarization) [GeV^2]
  double tau_mass2 = 0;           ///< [MTAU2] tau mass^2 (vacuum polarization) [GeV^2]
  double alpha_over_pi = 0;       ///< [AOP] alpha/pi
  double charge_u_squared = 0;    ///< [EU2] u-quark charge squared
  double charge_d_squared = 0;    ///< [ED2] d-quark charge squared
  double pi_squared = 0;          ///< [PI2] pi^2
  double pion_threshold_MX2 = 0;  ///< [MPITHR] lowest M_X^2 of the inelastic tail [GeV^2]:
                                  ///<   (m_pi0 + M)^2 for NH3, 1.1 GeV^2 for nuclear targets
  double fermi_momentum = 0;      ///< [PFERMI] Fermi momentum k_F for the Pauli suppression models 2-4 [GeV]
  double integration_tolerance = 0;  ///< [EPS] relative accuracy of the internal-RC integrals (1e-4)
  double ode_first_step = 0;         ///< [H1] read but unused (extern.f has its own fixed first step 0.01)
  double ode_min_step = 0;           ///< [HMIN] read but unused (fixed 1e-30 in extern.f)
};

/// Optional corrections of defects of the 2012 code (each ID is a defect of the Translation guide).
/// All false = the behaviour of the original code.
struct Fixes {
  bool b02_a2n_lowq2_scaling = false;  ///< G1G2new: scale A2p and A2n once each below Q2_0
  bool b03_ipol6_angle = false;        ///< G1G2DIS IPOL=6: use deg_to_rad instead of 25.0
  bool b18_he3_rr_weighting = false;   ///< G1G2new 3He in the resonance region: weight with F1n, F1p
  bool b22_b23_sekme_errors = false;   ///< sek_me: propagate standard deviations, not variances
  bool b25_yoni_f90sum = false;        ///< Yoni: accumulate f90sum (F2 -> F_L kernel)
  bool b26_signp_xeff = false;         ///< F1F2new: use Xeff consistently in sigma_n/sigma_p
  bool b28_sekme_he3_signp = false;    ///< sek_me 3He: use F1n/F1p (SIGNP = 0 in the resonance region)
  bool b32_b33_extern_ep_weight = false;  ///< EXTERNI5NEW: E'-side weight brems(y)/(1-y)
  bool b38_eg1_exit_angle = false;      ///< INTEG1(B): evaluate RLEG1(B) at the scattering angle (not 0)
  // RG-C extension (not in "all", which keeps the legacy regression of every 2012 fix):
  bool b55_external_elastic_mass = false;  ///< external RC: elastic limits with the target nucleus mass, not M_p
};

/// Everything a model or integrator may read (and, as in the Fortran, sometimes write).
struct Context {
  Flags flags;                  ///< model choices and switches
  RunConstants run_constants;   ///< target/lepton constants and integration settings
  Fixes fixes;                  ///< enabled defect corrections
};

}  // namespace rcslacpol
