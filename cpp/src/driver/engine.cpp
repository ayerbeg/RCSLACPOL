/*
 * engine.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file engine.cpp
 * @brief Set-up of the RC calculation from a RunConfig and the per-point loop body of
 *        PROGRAM RCSLACPOL (rcslacpol.f), see engine.hpp.
 */
#include "rcslacpol/driver/engine.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <stdexcept>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/io/fortran_format.hpp"
#include "rcslacpol/models/sf2012.hpp"
#include "rcslacpol/rc/external_rc.hpp"
#include "rcslacpol/rc/internal_rc.hpp"
#include "rcslacpol/target/target_integration.hpp"
#include "rcslacpol/target/target_rgc.hpp"

namespace rcslacpol::driver {

bool enable_fix(Fixes& fixes, const std::string& requested_id) {
  std::string id;
  for (char c : requested_id) id += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  const bool all = (id == "ALL");
  bool ok = false;
  auto set = [&](bool& flag, std::initializer_list<const char*> names) {
    for (const char* n : names)
      if (all || id == n) {
        flag = true;
        ok = true;
      }
  };
  set(fixes.b02_a2n_lowq2_scaling, {"B02"});
  set(fixes.b03_ipol6_angle, {"B03"});
  set(fixes.b18_he3_rr_weighting, {"B18"});
  set(fixes.b22_b23_sekme_errors, {"B22", "B23"});
  set(fixes.b25_yoni_f90sum, {"B25"});
  set(fixes.b26_signp_xeff, {"B26"});
  set(fixes.b28_sekme_he3_signp, {"B28"});
  set(fixes.b32_b33_extern_ep_weight, {"B32", "B33"});
  set(fixes.b38_eg1_exit_angle, {"B38"});
  // RG-C extension: only by name ("all" keeps meaning every fix of the 2012 defect list, so that
  // the regression cases run with "all" are unchanged)
  if (id == "B55") {
    fixes.b55_external_elastic_mass = true;
    ok = true;
  }
  return ok;
}

namespace {
/// Geometry RGC: settings of the target integration from the run file.
target::RGCIntegrationSettings rgc_integration_settings(const config::RunConfig& cfg) {
  using namespace config;
  target::RGCIntegrationSettings s;
  s.target = rgc_target_settings(cfg);
  s.layers = cfg.geometry.vertex_sampling == VertexSampling::Layers;
  s.raster_sampling = cfg.geometry.raster_sampling == RasterSampling::UniformDisk
                          ? target::RGCRasterSampling::UniformDisk
                          : target::RGCRasterSampling::MeanWallDistance;
  s.radiator_b = cfg.geometry.radiator_b == RadiatorB::ZEff ? target::RGCRadiatorB::ZEff
                                                             : target::RGCRadiatorB::PerMaterial;
  s.period = cfg.geometry.period;
  return s;
}
}  // namespace

Engine::Engine(const config::RunConfig& cfg, const std::string& data_dir, const ModelFactory& model_factory) {
  using namespace config;
  // ---- state (the Fortran COMMON blocks) and the models, created in the Fortran order ----
  ctx_ = std::make_unique<Context>();
  if (model_factory)
    sf_model_ = model_factory(*ctx_, data_dir);  // user-supplied model (plug-in)
  else
    sf_model_ = std::make_unique<models::StructureFunctions2012>(*ctx_, data_dir);
  if (!sf_model_) throw std::runtime_error("the model factory returned no model");
  internal_ = std::make_unique<rc::InternalRC>(*ctx_, *sf_model_);
  external_ = std::make_unique<rc::ExternalRC>(*ctx_, *internal_);
  for (const auto& id : cfg.fixes)
    if (!enable_fix(ctx_->fixes, id)) throw std::runtime_error("no selectable fix '" + id + "' (see the Translation guide)");
  auto& flags = ctx_->flags;
  auto& point = internal_->point;
  internal_->in_external_rc = true;
  flags.do_polarized = true;
  flags.do_unpolarized = true;

  // ---- model and method codes of the 2012 code: taken verbatim from a legacy control
  //      file, otherwise translated from the typed settings of the TOML run file ----
  const auto& legacy = cfg.legacy;
  const bool codes_from_control_file = legacy.from_control_file;
  target_code_ = codes_from_control_file ? legacy.targ : legacy_target_code(cfg.target.material);
  polarization_type_ = codes_from_control_file ? legacy.poltype : legacy_poltype(cfg.target.polarization);
  experiment_ = codes_from_control_file ? legacy.experiment : legacy_experiment(cfg.geometry);
  flags.internal_peaking = cfg.rc.internal == InternalMethod::Peaking;
  flags.external_peaking = cfg.rc.external == ExternalMethod::Peaking;
  point.target = target_code_;
  ctx_->run_constants.fermi_momentum = cfg.target.fermi_momentum_GeV;
  point.polarization_type = polarization_type_;
  flags.form_factor_model_code = legacy.iffmod;
  flags.g2_model_code = codes_from_control_file ? legacy.ipol : static_cast<int>(cfg.models.g2);
  flags.polarized_resonance_code = legacy.ipolres;
  flags.pauli_suppression_code = codes_from_control_file ? legacy.ipauli : static_cast<int>(cfg.models.quasielastic_suppression);
  flags.dis_A1_model_code = codes_from_control_file ? legacy.ia1 : legacy_ia1(cfg.models);
  flags.external_code = codes_from_control_file ? legacy.iexternal : (cfg.rc.external_code == ExternalCode::Extern ? 1 : 2);
  flags.resonance_asymmetry_choice = codes_from_control_file ? legacy.asym_choice : legacy_asym_choice(cfg.models);
  flags.unpolarized_sf_choice = codes_from_control_file ? legacy.sf_choice : legacy_sf_choice(cfg.models);
  flags.legacy_nmc = legacy.nmc;
  flags.suppress_resonances = cfg.models.suppress_resonances;
  flags.legacy_bodek1 = legacy.bodek1;
  flags.legacy_error = legacy.error;
  flags.radiators_minus_5pct = legacy.targneg;
  flags.radiators_plus_5pct = legacy.targpos;
  flags.external_cut_test = legacy.deltest;
  flags.external_Z_test = legacy.ztest;
  flags.multi_soft_photons = cfg.rc.multi_soft_photons;
  flags.radiator_scale = cfg.systematics.radiator_scale;
  flags.external_soft_cut = cfg.systematics.external_soft_cut_GeV;
  if (polarization_type_ == "ARBI") {
    point.target_spin_theta = cfg.target.spin_polar_deg * constants::deg_to_rad;
    point.target_spin_phi = cfg.target.spin_azimuth_deg * constants::deg_to_rad;
  }

  // ---- settings hard-coded in the Fortran ----
  point.lepton = "ELEC";
  // relative accuracy of the adaptive Simpson and Runge-Kutta integrations (Fortran: 1.0D-4)
  ctx_->run_constants.integration_tolerance = cfg.numerics.integration_tolerance;
  ctx_->run_constants.ode_first_step = cfg.numerics.ode_first_step;  // first Runge-Kutta step (0.01)
  ctx_->run_constants.ode_min_step = cfg.numerics.ode_min_step;      // smallest step (1.0D-30)
  flags.tails_on = true;
  flags.beam_depolarization = cfg.rc.beam_depolarization;  // bremsstrahlung depolarization (.TRUE.)

  flags.experiment = experiment_.substr(0, 4);
  flags.target = target_code_;
  int vertex_mode = 0;
  if (flags.experiment == "E155" || flags.experiment == "E143" || flags.experiment == "EG1A" || flags.experiment == "EG1B") {
    // vertex sampling = 6th character of the experiment string, e.g. "E155_3" -> 3
    vertex_mode = static_cast<int>(io::read_I(experiment_.substr(5, 1)));  // READ(EXPERIMENT(6:6),'(I1)')
    if (vertex_mode < 1 || vertex_mode > 4) vertex_mode = 1;
  }

  // ---- Van Orden Pauli-suppression model for the quasi-elastic tail (IPAULI = 4):
  //      tables for (Z, A, Fermi momentum) ----
  if (flags.pauli_suppression_code == 4) {
    if (point.target == "ND3") sf_model_->van_orden_init(1.0, 2.0, ctx_->run_constants.fermi_momentum, 1);
    if (point.target == "LID") sf_model_->van_orden_init(1.0, 2.0, ctx_->run_constants.fermi_momentum, 1);
    if (point.target == "HE3") sf_model_->van_orden_init(2.0, 3.0, ctx_->run_constants.fermi_momentum, 1);
  }

  // ---- target integration (radiator model + vertex sampling) selected by the geometry ----
  if (!codes_from_control_file && cfg.geometry.model == Geometry::Fixed) {
    // not in the Fortran: user-given radiators, single vertex (INTSIMPLE)
    target_ = std::make_unique<target::FixedRadiators>(*ctx_, *internal_, *external_, cfg.geometry.t_before_X0,
                                               cfg.geometry.t_after_X0);
    Z_eff_ = cfg.geometry.radiator_Z;
  } else if (!codes_from_control_file && cfg.geometry.model == Geometry::RGC) {
    // RG-C extension: layered NH3/ND3 target, vertex nodes weighted by n_P a(vz) (target_rgc.hpp);
    // effective Z of the ammonia targets, as EG1
    target_ = std::make_unique<target::TargetRGC>(*ctx_, *internal_, *external_, rgc_integration_settings(cfg));
    Z_eff_ = flags.external_Z_test ? 1.0 : 7.0;
  } else {
    target_ = target::make_target_integration(*ctx_, *internal_, *external_, flags.experiment, vertex_mode, flags.external_Z_test, Z_eff_);
  }
  if (cfg.systematics.external_Z > 0.0) Z_eff_ = cfg.systematics.external_Z;
  // target nucleus for the elastic limits of the external RC with fix B55 (else unused)
  if (target_code_ == "ND3" || target_code_ == "LID")
    external_->kin.nucleus_mass = constants::deuteron_mass;
  else if (target_code_ == "HE3")
    external_->kin.nucleus_mass = constants::he3_mass;
  else
    external_->kin.nucleus_mass = constants::nucleon_mass;

  // beam and target polarization used in the Born and RC formulas (fixed in the Fortran):
  // the polarized cross sections are for P_beam P_target = -1
  point.lepton_polarization = -1.0;
  point.target_polarization = 1.0;
}

Engine::~Engine() = default;

output::PointResult Engine::compute(const kinematics::KinematicPoint& input) {
  auto& point = internal_->point;
  auto& results = internal_->results;

  // ---- kinematics of the point (rcslacpol.f, loop label 10); scattering_phi is in
  //      degrees from the input and converted to radians here (as the Fortran) ----
  point.E_beam = input.E_GeV;
  point.E_prime = input.Eprime_GeV;
  point.theta_deg = input.theta_deg;
  point.x_cut = input.x_cut;
  if (polarization_type_ == "ARBI") point.scattering_phi = input.phi_deg;
  point.scattering_phi = point.scattering_phi * constants::deg_to_rad;
  external_->kin.E_beam = point.E_beam;
  external_->kin.E_prime = point.E_prime;
  external_->kin.x_cut = point.x_cut;
  external_->kin.theta_deg = point.theta_deg;
  n_points_ = n_points_ + 1;
  if (n_points_ >= rc::PointResults::max_points)
    throw std::runtime_error("more than 499 kinematic points: split the kinematics (PRINPLOT arrays, defect B45)");
  internal_->slot = n_points_;
  external_->kin.Z_eff = Z_eff_;
  // internal RC at the point + external RC averaged over the vertex sampling
  if (target_) target_->integrate(n_points_, Q2_out_);

  // ---- fully radiated asymmetry and corrections (as the Fortran).  In percent:
  //      delta_* = sigma_rad/sigma_Born - 1, asym_difference = A_Born - A_rad;
  //      f_rc = sigma_rad(no tails)/sigma_rad, A_rc = A_Born - A_rad/f_rc (the Fortran ARC; E143
  //      PRD 58, 112003, Eq. 54 uses the additive A_0 - A_R, see asym_difference) ----
  const int n = n_points_;
  results.asym_radiated_external[n] = results.radiated_pol[n] / results.radiated_unpol[n];
  results.ratio_born_over_radiated_external[n] = results.asym_born[n] / results.asym_radiated_external[n];
  if (results.born_pol[n] != 0.0) results.delta_external_pol[n] = (results.radiated_pol[n] / results.born_pol[n] - 1.0) * 100.0;
  results.delta_external_unpol[n] = (results.radiated_unpol[n] / results.born_unpol[n] - 1.0) * 100.0;
  results.asym_difference_external[n] = (results.asym_born[n] - results.asym_radiated_external[n]) * 100.0;
  results.f_rc_external[n] = results.radiated_unpol_no_tails[n] / results.radiated_unpol[n];
  results.A_rc_external[n] = (results.asym_born[n] - results.asym_radiated_external[n] / results.f_rc_external[n]) * 100.0;
  if (point.polarization_type == "TRAN" && ctx_->flags.g2_model_code == 5) results.delta_internal_pol[n] = 0.0;

  // ---- result record: legacy columns (test.out) and the typed PointResult ----
  output::PointResult out;
  out.point = n;
  auto& legacy = out.legacy;
  legacy.x = results.x[n];
  legacy.Q2 = Q2_out_;
  legacy.theta_deg = point.theta_deg;
  legacy.E = input.E_GeV;  // the Fortran keeps ENERGY = E from before the integration (point.E_beam is overwritten by the external RC)
  legacy.A0 = results.asym_born[n];
  legacy.ARAD_I = results.asym_radiated_internal[n];
  legacy.RAT1_I = results.ratio_born_over_radiated_internal[n];
  legacy.ADIFF_I = results.asym_difference_internal[n];
  legacy.DELTA_I = results.delta_internal_unpol[n];
  legacy.DELTP_I = results.delta_internal_pol[n];
  legacy.ARAD_E = results.asym_radiated_external[n];
  legacy.RAT1_E = results.ratio_born_over_radiated_external[n];
  legacy.ADIFF_E = results.asym_difference_external[n];
  legacy.FRC_E = results.f_rc_external[n];
  legacy.ARC_E = results.A_rc_external[n];
  legacy.DELTA_E = results.delta_external_unpol[n];
  legacy.DELTP_E = results.delta_external_pol[n];
  legacy.SIGA = results.born_unpol[n];
  legacy.SIGELTAILA = results.elastic_tail_unpol[n];
  legacy.SIGQTAILA = results.quasielastic_tail_unpol[n];
  legacy.SIGINTAILA = results.inelastic_tail_unpol[n];
  legacy.SIGRADA = results.radiated_unpol[n];
  legacy.SIGRADANOTAIL = results.radiated_unpol_no_tails[n];
  legacy.SIGP = results.born_pol[n];
  legacy.SIGELTAILP = results.elastic_tail_pol[n];
  legacy.SIGQTAILP = results.quasielastic_tail_pol[n];
  legacy.SIGINTAILP = results.inelastic_tail_pol[n];
  legacy.SIGRADP = results.radiated_pol[n];

  const double nan = std::nan("");
  auto ratio = [nan](double a, double b) { return b != 0.0 ? a / b : nan; };
  const auto derived = kinematics::derive(input);
  out.E_GeV = input.E_GeV;
  out.Eprime_GeV = input.Eprime_GeV;
  out.theta_deg = input.theta_deg;
  out.phi_deg = input.phi_deg;
  out.x_cut = input.x_cut;
  out.nu_GeV = derived.nu_GeV;
  out.epsilon = derived.epsilon;
  if (!target_) {  // nothing computed (B43): only the kinematics are meaningful
    out.status |= output::kNoTargetIntegration;
    out.x = derived.x;
    out.Q2_GeV2 = derived.Q2_GeV2;
    out.W_GeV = derived.W_GeV;
    out.y = derived.y;
    for (const auto& c : output::result_columns()) {
      const std::string name = c.name;
      if (name.rfind("sigma", 0) == 0 || name.rfind("tail", 0) == 0 || name.rfind("A_", 0) == 0 ||
          name.rfind("delta", 0) == 0 || name == "f_rc" || name.rfind("t_", 0) == 0)
        out.*c.member = nan;
    }
    return out;
  }
  out.x = results.x[n];
  out.Q2_GeV2 = Q2_out_;
  const double W2 = constants::nucleon_mass * constants::nucleon_mass + Q2_out_ * (1.0 / out.x - 1.0);
  out.W_GeV = W2 > 0.0 ? std::sqrt(W2) : nan;
  out.y = results.y[n];
  const auto& diag = target_->diagnostics();
  out.t_before_X0 = diag.n_vertices ? diag.t_before_sum / diag.n_vertices : nan;
  out.t_after_X0 = diag.n_vertices ? diag.t_after_sum / diag.n_vertices : nan;
  out.sigma_born_unpol = results.born_unpol[n];
  out.sigma_born_pol = results.born_pol[n];
  out.A_born = ratio(results.born_pol[n], results.born_unpol[n]);
  out.delta_vertex_vacuum = results.delta_vr[n];
  out.tail_elastic_unpol = results.elastic_tail_unpol[n];
  out.tail_elastic_pol = results.elastic_tail_pol[n];
  out.tail_quasielastic_unpol = results.quasielastic_tail_unpol[n];
  out.tail_quasielastic_pol = results.quasielastic_tail_pol[n];
  out.tail_inelastic_unpol = results.inelastic_tail_unpol[n];
  out.tail_inelastic_pol = results.inelastic_tail_pol[n];
  out.sigma_int_unpol = diag.sigma_int_unpol;
  out.sigma_int_pol = diag.sigma_int_pol;
  out.A_int = ratio(diag.sigma_int_pol, diag.sigma_int_unpol);
  out.sigma_rad_unpol = results.radiated_unpol[n];
  out.sigma_rad_pol = results.radiated_pol[n];
  out.A_rad = ratio(results.radiated_pol[n], results.radiated_unpol[n]);
  const bool frc_computed = input.x_cut < 1.0;  // fully_radiated() computes it only then (else old value, B15)
  out.sigma_rad_unpol_no_tails = frc_computed ? results.radiated_unpol_no_tails[n] : nan;
  if (!frc_computed) out.status |= output::kFrcNotComputed;
  out.delta_unpol_int = ratio(diag.sigma_int_unpol, results.born_unpol[n]) - 1.0;
  out.delta_pol_int = ratio(diag.sigma_int_pol, results.born_pol[n]) - 1.0;
  out.delta_unpol = ratio(results.radiated_unpol[n], results.born_unpol[n]) - 1.0;
  out.delta_pol = ratio(results.radiated_pol[n], results.born_pol[n]) - 1.0;
  if (results.born_pol[n] == 0.0) out.status |= output::kPolarizedBornZero;
  out.f_rc = frc_computed ? ratio(out.sigma_rad_unpol_no_tails, results.radiated_unpol[n]) : nan;
  out.A_rc_additive = out.A_born - out.A_rad;
  out.A_rc_with_frc = out.A_born - out.A_rad / out.f_rc;
  if (!std::isfinite(out.sigma_born_unpol) || !std::isfinite(out.sigma_rad_unpol) || !std::isfinite(out.A_rad) ||
      !std::isfinite(out.sigma_int_unpol))
    out.status |= output::kNonFinite;
  return out;
}

}  // namespace rcslacpol::driver
