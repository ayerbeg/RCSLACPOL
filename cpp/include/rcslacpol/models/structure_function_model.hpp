/*
 * structure_function_model.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file structure_function_model.hpp
 * @brief Interface between the radiative-correction integrators and the hadronic
 *        structure-function models.  This is the plug-in point for new models.
 *
 * The internal RC (src/rc/internal_rc.cpp) needs the hadronic tensor at the Born point and
 * inside the radiative-tail integrals: for the inelastic continuum (any W) and for the
 * elastic or quasi-elastic peak.  In the Fortran, sigmarNEW.f calls exactly two model
 * entry points, INELnew and ELASnew, and the main program calls Q_E_VANORDEN_INITnew.
 * Any class that implements this interface can be plugged into the calculation;
 * StructureFunctions2021 (sf2021.hpp, the default) and StructureFunctions2012 (sf2012.hpp)
 * are the 2021 and 2012 model sets.
 *
 * Conventions (Kukhto & Shumeiko, Nucl. Phys. B219 (1983) 412), per nucleus:
 *  - W1 = F1/M, W2 = F2/nu                  [GeV^-1]
 *  - G1 = g1/(M^2 nu), G2 = g2/(M nu^2)     [GeV^-3]
 *  with M the nucleon mass (0.938272 GeV) and nu = E - E' (the 2012 code uses the
 *  nucleon mass also for nuclear targets).
 */
#pragma once
#include <string>

namespace rcslacpol::models {

class StructureFunctionModel {
 public:
  virtual ~StructureFunctionModel() = default;

  /// [INELnew] inelastic (continuum) structure functions W1, W2, G1, G2 per nucleus.
  /// @param E_beam, E_prime  incident and scattered electron energies [GeV]
  /// @param theta_deg        scattering angle [deg]
  /// @param target           'P' proton, 'N' neutron, 'D' deuteron, '3' helium-3
  /// Which of the outputs are needed is signalled by Context::flags.do_polarized /
  /// do_unpolarized (the 2012 model skips the unpolarized part for polarized-only calls).
  virtual void inelastic_structure_functions(double E_beam, double E_prime, double theta_deg, char target,
                                             double& W1, double& W2, double& G1, double& G2) = 0;

  /// [ELASnew] structure functions of the elastic peak (delta function in W2 removed):
  /// tail_type 1 = coherent elastic scattering on the nucleus (d, 3He); tail_type 2 =
  /// elastic proton or quasi-elastic scattering on the nucleons (incoherent sum,
  /// Pauli-suppressed).  W1..G2 are left unchanged for any other tail_type.
  /// @param form_factor_model in/out: the 2012 code overwrites it (defect B04)
  /// @param pauli_model  Pauli-suppression model of the quasi-elastic peak (1..4)
  /// @param Q2           four-momentum transfer squared [GeV^2]
  /// @param E_beam       incident energy [GeV] (used by the Van Orden model)
  /// @param target       2012 target code "NH3", "ND3", "LID", "HE3", "NEU"
  /// @param M            mass of the struck object [GeV] (nucleus or nucleon)
  virtual void elastic_structure_functions(int& form_factor_model, int pauli_model, double Q2, double E_beam,
                                           const std::string& target, int tail_type, double M, double& W1,
                                           double& W2, double& G1, double& G2) = 0;

  /// [Q_E_VANORDEN_INITnew] sets up the Van Orden Fermi-gas Pauli suppression (only
  /// called for pauli_model 4).  @param k_fermi_GeV Fermi momentum [GeV]; option 1 =
  /// fixed scattering angle computed from (Q2, E).
  virtual void van_orden_init(double Z, double A, double k_fermi_GeV, int option) {}
};

}  // namespace rcslacpol::models
