/*
 * sf2021.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.3 (December 2026)
 *
 * Translated from: newSFs.f (version of 1/19/2026), sek_2021.f (S. E. Kuhn, 2021-2026;
 *                  received 2026-12-22, see docs/KUHN_2026_FILES.md), with the two fixes
 *                  agreed with S. Kuhn on 2026-12-22 (defects B55, B56)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file sf2021.hpp
 * @brief The 2021 RCSLACPOL structure-function model set: the 2012 set with the newer
 *        unpolarized resonance fits and the 2021 proton A1 fit.
 *
 * NOTICE (December 2026): this layer is translated from files that S. Kuhn is still
 * completing.  A 2021 neutron A1 fit does not exist (IA1 = 7..9 give A1 = 0 for
 * everything but the proton), and further files may follow.  Numerical validation
 * against the Fortran of work/fortran_2021 is pending (Translation guide, validation
 * chapter).  The 2012 set (sf2012.hpp) stays the default.
 *
 * What changes with respect to StructureFunctions2012 (newSFs.f 2012 -> 1/19/2026)
 * ---------------------------------------------------------------------------
 *  - unpolarized_F1F2 [F1F2new]: model codes 10..25 (SFchoice):
 *      10      Christy-Bosted 2007 (F1F207.f: F1F2IN07, F1F2QE07);
 *      11..19  as in 2012 (Christy-Bosted 2009, standard and "dr" variants);
 *      20..22  Christy-Kalantarians 2014 (rescsp/rescsn), blended with 2009 at very low Q^2;
 *              proton and neutron only (other targets: F1 = F2 = 0);
 *      23..25  Christy et al. 2021 (SF21 of f1f221redux.f); proton and neutron only;
 *    error variants: +F2 error for 12/15/18/21/24, R shifted for 13/16/19/22/25.
 *    The resonance region is larger than in 2012: blended into DIS over
 *    8 < Q^2 < 12 and 6 < W^2 < 10 GeV^2 (16..32 / 16..32 for codes 23..25), instead of
 *    4..10 / 6..9 GeV^2.  The 2009 dr variant is blended into the standard one over
 *    2.1 < W < 2.414 GeV.
 *  - dis_A1 [A1new]: IA1 = 4..6 Teama/Guler/Kuhn 2007 fit (sek_me, as in 2012);
 *    IA1 = 7..9 the 2021 proton fit (sek_2021: nominal, + error, - error).
 *  - polarized_g1g2 [G1G2new]: defect B02 is fixed in the 2021 file (the constructor sets
 *    Context::fixes::b02_a2n_lowq2_scaling).
 *  - deuteron: the 2021 file removed the 2012 hook (TARG = 'D' -> DSFs/Yoni) and its
 *    direct path does not work (B56).  As agreed with S. Kuhn the 2012 hook is kept,
 *    i.e. inelastic_structure_functions() is inherited unchanged.
 *
 * Above Q^2 = 11 GeV^2 the deuteron resonance fits of 2007/2009 (RESMODD) return 0, which
 * zeroes d, flips the sign of n and cuts 3He in F1F2IN07/09 (B55).  What is done there is
 * selected by Options2021::old_fits_above_Q2_limit (default: the DIS model alone, the fix
 * agreed with S. Kuhn); new behaviours can be added to the enum or by overriding
 * old_resonance_fits_usable().
 */
#pragma once
#include <array>
#include <memory>
#include <string>

#include "rcslacpol/models/christy_kalantarians14.hpp"
#include "rcslacpol/models/sf2012.hpp"

namespace rcslacpol::models {

/// Constants of the 2021 layer [Fortran value in brackets].
namespace sf2021 {
inline constexpr double F1F2new_pi = 3.1415927;  ///< [pival = 3.1415927, REAL*4] F1F2new 2021
inline constexpr double Q2_max = 2.0e4;          ///< [2.0D4] F1F2new 2021 kinematic limit (2012: 1.0D4)
inline constexpr double old_fits_Q2_limit = 11.0;  ///< [11.0] RESMODD, resmodd07: zero above this Q^2
inline constexpr int dis_A1_2021_n_params = 9;    ///< [NUMP] sek_2021 proton fit
/// Behaviour of model codes 10..19 above the Q^2 limit of the 2007/2009 deuteron
/// resonance fits (defect B55).
enum class OldFitsAboveQ2Limit {
  DisOnly,     ///< resonance part switched off from Q^2 = limit: DIS model alone (agreed with
               ///< S. Kuhn 2026-12-22; the work/fortran_2021 code)
  Unprotected  ///< the 2021 file as received: F1F2IN07/09 used up to Q^2 = 12 (wrong for d, n, 3He)
};
struct Options2021 {
  OldFitsAboveQ2Limit old_fits_above_Q2_limit = OldFitsAboveQ2Limit::DisOnly;
  double old_fits_Q2_limit = sf2021::old_fits_Q2_limit;  ///< [GeV^2]
};

}  // namespace sf2021

class StructureFunctions2021 : public StructureFunctions2012 {
 public:
  using OldFitsAboveQ2Limit = sf2021::OldFitsAboveQ2Limit;
  using Options2021 = sf2021::Options2021;

  StructureFunctions2021(Context& ctx, std::string data_dir = ".", Options2021 options = {});
  ~StructureFunctions2021() override;

  /// [F1F2new, 2021] see the file comment.
  void unpolarized_F1F2(double x, double Q2, char target, double& F1, double& F2, double& sigma_n_over_p,
                        bool suppress) override;
  /// [A1new, 2021] IA1 4..6 -> dis_A1_fit (sek_me), 7..9 -> dis_A1_fit_2021 (sek_2021).
  void dis_A1(double x, double Q2, char target, double& sigma_n_over_p, double& A1) override;

  /// [sek_2021] 2021 DIS A1 fit of the proton with its 1-sigma uncertainty:
  /// A1 = xi^(p1 + p2 atan(p3^2 Q2)) (1 + (p4 + p5 atan(p6^2 Q2)) sin(pi xi^(p7^2))
  ///      + p8 (1 - xi)^(p9^2)),  xi = (Q2 + 0.2715)/(M (nu + sqrt(nu^2 + Q2)));
  /// parameters and error matrix from disa1p_2021.dat, disa1p_err_2021.dat.  For any
  /// target other than 'P' it returns at once, leaving A1 and A1_error unchanged ("awaiting
  /// new fit").  Throws std::runtime_error if the files cannot be read.
  void dis_A1_fit_2021(double W2, double Q2, char target, double& A1, double& A1_error);

  /// Whether the 2007/2009 resonance fits may be used at this Q^2 for this model code
  /// (the hook of defect B55; override to change the treatment).
  virtual bool old_resonance_fits_usable(int sf_choice, double Q2) const;

  const Options2021& options() const { return options_; }

 protected:
  Options2021 options_;
  ChristyKalantarians14 christy_kalantarians_;  ///< rescsp/rescsn (2014)
  double last_Rtemp_ = 0.0;  ///< static local Rtemp of F1F2new (in/out R of the second F1F2IN09 call)
  double last_delA1_ = 0.0;  ///< static local delA1 of A1new (left stale by sek_2021 for targets != 'P')
  bool dis_A1p_2021_loaded_ = false;
  std::array<double, 10> A1p_2021_params_{};                          ///< p1..p9, 1-based
  std::array<std::array<double, 10>, 10> A1p_2021_error_matrix_{};    ///< 9x9, 1-based
  void load_dis_A1_fit_2021();
};

}  // namespace rcslacpol::models
