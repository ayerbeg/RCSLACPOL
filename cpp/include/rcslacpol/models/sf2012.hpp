/*
 * sf2012.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: newSFs.f, DSFs.f, Yoni.f, sek_me.f (Fortran RCSLACPOL, 2012 version)
 *                  L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen
 *                  S. E. Kuhn (smearing after W. Melnitchouk and Y. Kahn);
 *                  A1 fit: D. Teama, N. Guler, S. E. Kuhn
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file sf2012.hpp
 * @brief The 2012 RCSLACPOL structure-function model set (S.E. Kuhn et al.).
 *
 * What the model is
 * -----------------
 * A patchwork of fits that covers the whole (x, Q^2) plane needed by the radiative
 * tails, from the elastic peak to deep-inelastic scattering:
 *  - unpolarized F1, F2 (unpolarized_F1F2):
 *      resonance region (W^2 < 9, Q^2 < 10 GeV^2): Christy-Bosted 2009 fits (F1F209);
 *      DIS: F2 from ALLM07 (proton), neutron/deuteron/3He from the sigma_n/sigma_p
 *      parametrization below, and R = sigma_L/sigma_T from R1998;
 *      smooth sin^2/cos^2 blending over 6 < W^2 < 9 GeV^2 and 4 < Q^2 < 10 GeV^2;
 *      in the resonance region an ad-hoc table of R (resaR_fit_final.dat) can replace
 *      the Christy-Bosted R.
 *  - polarized g1, g2 (polarized_g1g2):
 *      resonance region (W < 2.005 GeV): tables of A1, A2 for p and n on a (Q^2, W)
 *      grid (resa{1,2}{p,n}_fit_final.dat, EG1-based "Kuhn" model);
 *      DIS (W > 2.035 GeV): A1 from the Teama/Guler/Kuhn fit (dis_A1_fit, file
 *      sek_me.f) and g2 from the model chosen by g2_model (dis_g1g2);
 *      linear blending in between;
 *      g1 = F1 (A1 + gamma A2)/(1 + gamma^2), g2 = F1 (A2/gamma - A1)/(1 + gamma^2).
 *  - deuteron: convolution of the free p and n with the Melnitchouk/Kahn smearing
 *    functions (deuteron_structure_functions, smeared_nucleon; Yoni.f, DSFs.f);
 *  - 3He: p and n with effective polarizations P_n = 0.87, P_p = -0.027;
 *  - elastic and quasi-elastic peaks: nucleon, deuteron and 3He form factors
 *    (form_factors.hpp) with Pauli suppression (pauli_suppression).
 *
 * Fortran correspondence (routines that the 2012 executable reaches)
 *  - newSFs.f : A1new = dis_A1, ELASnew = elastic_structure_functions, F1F2new =
 *               unpolarized_F1F2, G1G2DIS = dis_g1g2, G1G2new = polarized_g1g2,
 *               G2TW3new = g2_twist3, INELnew = inelastic_structure_functions,
 *               PAULI_SUPPnew = pauli_suppression, Q_E_VANORDENnew =
 *               van_orden_suppression (+ENTRY Q_E_VANORDEN_INITnew = van_orden_init);
 *               NewFORM, FFDnew, FFHE3new are in form_factors.hpp
 *  - DSFs.f = deuteron_structure_functions, Yoni.f = smeared_nucleon
 *  - sek_me.f = dis_A1_fit (Teama/Guler/Kuhn 2007 fit of A1p, A1n with error band)
 * It uses ChristyBosted09 (F1F209.f, f1f209_dr.f), Allm07 (f2allm.f) and r1998.
 * (Old/models.f is linked by the 2012 Makefile but unreachable; it is not ported.)
 *
 * Model choices (Context::flags):
 *  - unpolarized_sf_choice 11..19 (SFchoice): 11 nominal; 12/15/18 F2 + its error
 *    (x1.03 in the resonance region); 13/16/19 R shifted by its error; 14-16 drop the
 *    ad-hoc R table resaR_fit_final.dat; 17-19 use the "dr" variant of Christy-Bosted
 *    (R_d correction, E06-009).  Any other value -> F1 = F2 = 0 silently (defect B05).
 *  - resonance_asymmetry_choice 11..15 (AsymChoice): which of the three model columns
 *    of the resonance tables is used: 11/12/13 -> A1 from column 3/2/1 (A2 column 3);
 *    14/15 -> A2 from column 2/1 (A1 column 3); other values -> A1 = A2 = 0 (B06).
 *    The columns are three model variants (not value +- error); the Fortran does not
 *    document which one is nominal.
 *  - g2_model_code (IPOL, dis_g1g2), from the G1G2DIS comments: 1 A1 fit and
 *    g2 = g2^WW; 2, 3 g2 = g2^WW + twist-3 fit (E155x); 4 g2 = 0; 5 A2 = 0;
 *    6 A_perp = 0 (angle bug B03); 7 A2 at the Soffer limit sqrt(R (1 + A1)/2).
 *  - dis_A1_model_code (IA1, dis_A1): 4 fit nominal, 5 fit + error, 6 fit - error.
 *
 * Extending: unpolarized_F1F2(), dis_A1(), polarized_g1g2() and dis_g1g2() are virtual;
 * derive from this class and override one of them to plug in a new unpolarized model,
 * a new A1 fit, etc., while keeping the rest of the 2012 machinery
 * (see the Developer manual).
 *
 * State: the Fortran SAVE (static) variables are members: data tables read on first
 * use (lazily, exactly when the Fortran reads them), and the few local variables whose
 * previous value leaks into a later call (last_R_, last_A1p_, ...).
 */
#pragma once
#include <array>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "rcslacpol/core/context.hpp"
#include "rcslacpol/models/allm07.hpp"
#include "rcslacpol/models/christy_bosted09.hpp"
#include "rcslacpol/models/structure_function_model.hpp"

namespace rcslacpol::models {

/// Constants of the 2012 model layer (newSFs.f, Yoni.f, DSFs.f, sek_me.f) [Fortran value or
/// name in brackets].  The Fortran writes them out in each routine; they are collected here
/// unchanged.  The masses differ between routines (and from core/constants.hpp): see the
/// defect list (B29, B54) before unifying them.
namespace sf2012 {
// --- masses [GeV]
inline constexpr double nucleon_mass = 0.939;  ///< [0.939] A1new, G1G2DIS, G1G2new, Yoni, DSFs
inline constexpr double sekme_proton_mass = 0.93827;  ///< [0.93827] sek_me (nu, xi, x)
inline constexpr double sekme_two_proton_mass = 1.87654;  ///< [1.87654] 2 x 0.93827 in nu of sek_me
inline constexpr double amu_MeV = 931.5;  ///< [931.5] atomic mass unit in Q_E_VANORDENnew [MeV]
// --- effective nucleon polarizations in 3He and the deuteron D state
inline constexpr double he3_neutron_polarization = 0.87;   ///< [0.87] P_n in A(3He): G1G2new, sek_me
inline constexpr double he3_proton_polarization = 0.027;   ///< [0.027] |P_p| (P_p = -0.027) in A(3He)
inline constexpr double he3_elastic_neutron_polarization = 0.86;   ///< [N = 0.86] ELASnew (B51)
inline constexpr double he3_elastic_proton_polarization = -0.028;  ///< [Z = -0.028] ELASnew (B51, B52)
inline constexpr double deuteron_polarization_factor = 0.925;  ///< [0.925] 1 - 1.5 w_D in G1G2new
inline constexpr double deuteron_D_state_probability = 0.05;  ///< [w_D = 0.05] sek_me (1 - 1.5 w_D computed there)
// --- grids of the resonance tables: Q^2 bin i at Q2_min 10^((i-1)/13), W bin j at W = (j+0.5)/100 GeV
inline constexpr double asym_table_Q2_min = 0.0100786;  ///< [0.0100786] first Q^2 of the A1, A2 tables [GeV^2]
inline constexpr double R_table_Q2_origin = 0.0084427;  ///< [0.0084427] Q^2 origin of the R table index [GeV^2]
inline constexpr double R_table_Q2_first = 0.01008;     ///< [0.01008] first Q^2 of the R table (scaling below) [GeV^2]
inline constexpr double table_bins_per_decade = 13.0;   ///< [13.] Q^2 bins per decade
// --- Van Orden quasi-elastic model (MeV units)
inline constexpr double van_orden_mu_p2 = 7.784;  ///< [MUP2] mu_p^2
inline constexpr double van_orden_mu_n2 = 3.648;  ///< [MUN2] mu_n^2
inline constexpr double van_orden_dipole_MeV = 855.0;  ///< [855.] dipole mass of G_D [MeV]
inline constexpr double stein_hbarc = .197328;  ///< [.197328] hbar c [GeV fm] in the Stein suppression
}  // namespace sf2012

class StructureFunctions2012 : public StructureFunctionModel {
 public:
  /// @param ctx  shared run-time state (flags are read; polarized_g1g2() writes
  ///             polarized_resonance_code = 1 and elastic_structure_functions() writes
  ///             form_factor_model, as in the Fortran)
  /// @param data_dir directory with the data files (resaR_fit_final.dat, resa?? tables,
  ///             f??.ful, yelas.dat, disa1?_fit_*.dat, F2ALLM07.inp?)
  StructureFunctions2012(Context& ctx, std::string data_dir = ".");
  ~StructureFunctions2012() override;

  // --- StructureFunctionModel -----------------------------------------------------
  /// [INELnew] see StructureFunctionModel.  Deuteron through the smearing model; the
  /// proton returns zero below W^2 = 1.15 GeV^2.
  void inelastic_structure_functions(double E_beam, double E_prime, double theta_deg, char target, double& W1,
                                     double& W2, double& G1, double& G2) override;
  /// [ELASnew] see StructureFunctionModel.
  void elastic_structure_functions(int& form_factor_model, int pauli_model, double Q2, double E_beam,
                                   const std::string& target, int tail_type, double M, double& W1, double& W2,
                                   double& G1, double& G2) override;
  /// [Q_E_VANORDEN_INITnew]
  void van_orden_init(double Z, double A, double k_fermi_GeV, int option) override;

  // --- building blocks (newSFs.f) --------------------------------------------------
  /// [F1F2new] unpolarized F1, F2 per nucleus for target 'P', 'N', 'D', '3' at (x, Q2).
  /// sigma_n_over_p (sigma_n/sigma_p of the DIS parametrization) is set only in the DIS
  /// (ALLM) branch, else 0.  suppress = true removes the resonance part.
  virtual void unpolarized_F1F2(double x, double Q2, char target, double& F1, double& F2, double& sigma_n_over_p,
                                bool suppress);
  /// [A1new] DIS A1 from the Teama/Guler/Kuhn fit (dis_A1_fit), nominal or +- its error.
  /// sigma_n_over_p is in/out (the fit sets it for '3').
  virtual void dis_A1(double x, double Q2, char target, double& sigma_n_over_p, double& A1);
  /// [G1G2DIS] g1, g2 in the DIS region from A1 and the g2 model selected by
  /// g2_model_code.  A1 and A2 are in/out: A2 on input = A2 at W = 2 GeV, used as the
  /// boundary condition of the g2^WW integral (E143 tech. note 82, L. Stuart).
  /// g1_over_F1 = g1/F1; integral_at_x = the integral I(x) of the g2^WW equation.
  virtual void dis_g1g2(double x, double Q2, double theta_deg, char target, double& g1, double& g2, double& A1,
                        double& A2, double& g1_over_F1, double& integral_at_x);
  /// [G1G2new] g1, g2, A1, A2 everywhere: resonance tables for W < 2.005 GeV, dis_g1g2
  /// above 2.035 GeV, linear blending in between.
  virtual void polarized_g1g2(double x, double Q2, double theta_deg, char target, double& g1, double& g2,
                              double& A1, double& A2);
  /// [G2TW3new] twist-3 part g2_bar of g2: variant 1, 2 fits to E155x data (2: times
  /// sqrt(3/Q2)); variant 3 alternative form.  g2_bar is unchanged if no branch applies.
  static void g2_twist3(double x, double Q2, char target, int variant, double& g2_bar);

  /// [DSFs] deuteron = smeared proton + smeared neutron (per nucleus).
  /// parts: <= 2 includes the quasi-elastic part, >= 2 the inelastic part (2 = both).
  void deuteron_structure_functions(double x, double Q2, int parts, double& F1, double& F2, double& R,
                                    double& g1, double& g2, double& A1, double& A2, bool suppress);
  /// [Yoni] one nucleon ('P' or 'N') in the deuteron, smeared with the
  /// Melnitchouk/Kahn functions f00 (F2), f90/f99 (F_L), f11/f12 (g1), f21/f22 (g2).
  void smeared_nucleon(double x, double Q2, char nucleon, int parts, double& F1, double& F2, double& R,
                       double& g1, double& g2, double& A1, double& A2, bool suppress);

  /// [sek_me] DIS A1 fit with its 1-sigma uncertainty, from W2 [GeV^2] and Q2:
  /// A1 = xi^(p1 + p2 atan(p3^2 Q2)) (1 + (p4 + p5 atan(p6^2 Q2)) sin(pi xi^p7)),
  /// xi = (Q2 + 0.2715)/(M (nu + sqrt(nu^2 + Q2))); parameters and error matrix from
  /// disa1{p,n}_fit_{param,error}.dat.  Throws std::runtime_error if the files cannot be
  /// read (cf. defect B21).
  void dis_A1_fit(double W2, double Q2, char target, double& sigma_n_over_p, double& A1, double& A1_error);

  /// [PAULI_SUPPnew] suppression factors of the quasi-elastic W1 and W2 for a nucleus of
  /// mass number A: 1 Stein et al., 2 Tsai RMP 46 (1974) Eq. B54, 3 De Forest-Walecka,
  /// 4 Van Orden Fermi gas.
  void pauli_suppression(int pauli_model, int A, double Q2, double E_beam, double& suppression_W1,
                         double& suppression_W2);
  /// [Q_E_VANORDENnew] Van Orden Fermi-gas suppression (slow numerical integration).
  void van_orden_suppression(double Q2_elastic_GeV2, double E_beam_GeV, double& suppression);

  /// Diagnostic messages that the Fortran writes to Yoni.out / fort.66 (default: none).
  void set_smearing_log(std::ostream* os) { smearing_log_ = os; }

  ChristyBosted09& christy_bosted(bool dr) { return dr ? *christy_bosted_dr_ : *christy_bosted_; }
  Context& context() { return ctx_; }

 protected:
  // protected (not private) since version 0.3: derived model sets (StructureFunctions2021,
  // user models) reuse the tables, the sub-models and the Fortran static state.
  Context& ctx_;
  std::string data_dir_;
  std::unique_ptr<ChristyBosted09> christy_bosted_, christy_bosted_dr_;  ///< F1F209.f and f1f209_dr.f
  std::unique_ptr<Allm07> allm07_;
  std::ostream* smearing_log_ = nullptr;

  std::string path(const char* f) const;  ///< data_dir_/f
  void load_resonance_R_table();
  void load_resonance_asymmetry_tables();
  void load_dis_A1_fit(char nucleon);  ///< read the proton ('P') or neutron ('N') fit files
  bool load_smearing_tables();

  // unpolarized_F1F2 state
  bool resonance_R_loaded_ = false;
  std::vector<double> resonance_R_table_;  ///< ResR(40,203,2): (Q2 bin, W bin, {dR, R})
  double last_R_ = 0.0;  ///< static local R of F1F2new (in/out argument of F1F2IN09)
  // polarized_g1g2 state
  bool resonance_asym_loaded_ = false;
  std::vector<double> res_A1p_table_, res_A1n_table_, res_A2p_table_, res_A2n_table_;  ///< (40,203,3)
  double last_A1p_ = 0, last_A2p_ = 0, last_A1n_ = 0, last_A2n_ = 0;  ///< static locals of G1G2new
  // dis_g1g2 state
  std::array<double, 1001> g2_integral_{};  ///< I(1000) of G1G2DIS, 1-based
  // inelastic_structure_functions state (defect B27)
  bool suppress_resonances_ = false;
  // dis_A1_fit state
  bool dis_A1p_fit_loaded_ = false, dis_A1n_fit_loaded_ = false;  ///< each file read once, when first needed
  std::array<double, 8> A1p_fit_params_{}, A1n_fit_params_{};                       ///< p1..p7, 1-based
  std::array<std::array<double, 8>, 8> A1p_fit_error_matrix_{}, A1n_fit_error_matrix_{};  ///< MINUIT error matrix
  // Van Orden model constants (set by van_orden_init) and its static locals.  Units MeV.
  struct VanOrden {
    int option = 0;
    double Z = 0, A = 0, k_fermi = 0, k_fermi3 = 0, alpha_over_pi = 0, target_mass_MeV = 0, factor = 0, N = 0,
           proton_mass2 = 0, target_mass_ZN_MeV = 0, E_fermi = 0, target_mass_over_4pi = 0;
    // locals that keep their value between calls (-fno-automatic)
    double omega_min = 0, omega_max = 0, sin2_half_theta = 0, tan2_half_theta = 0, mott_factor = 0, Q2 = 0,
           R_L = 0, R_T = 0;
  } van_orden_;
  // smearing tables of Yoni.f (sf2012_yoni_tables.hpp)
  struct SmearingTables;
  std::unique_ptr<SmearingTables> smearing_;

  // --- building blocks written out several times in newSFs.f (same order of operations)
  /// g1 = F1 (A1 + gamma A2)/(1 + gamma^2), g2 = F1 (A2/gamma - A1)/(1 + gamma^2) with
  /// F1 of @p target from unpolarized_F1F2 (end of G1G2new).
  void g1g2_from_asymmetries(double x, double Q2, char target, double A1, double A2, double& g1, double& g2);
};

}  // namespace rcslacpol::models
