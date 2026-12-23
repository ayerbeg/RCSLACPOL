/*
 * engine.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file engine.hpp
 * @brief The RC calculation for a sequence of kinematic points, set up from a RunConfig.
 *
 * Engine owns the model and RC objects (structure functions, internal RC, external RC,
 * target integration) and reproduces the per-point loop of the Fortran main program
 * (rcslacpol.f lines 230-330): set the kinematics, call the target integration (internal
 * RC at the point + external RC averaged over the vertex sampling), then form the
 * radiated asymmetries and corrections.  The result of each point is a PointResult.
 *
 * Flow of one point (Engine::compute):
 *   KinematicPoint (E, E', theta, x_cut)
 *     -> InternalRC::point            kinematics of the point
 *     -> TargetIntegration::integrate Born, internal RC, external RC (vertex average)
 *     -> InternalRC::results row n    all cross sections of the point
 *     -> f_rc, A_rc, deltas           E143 Eq. (54) style corrections
 *     -> output::PointResult          record for the writers
 *
 * Points must be passed in input order: as in the Fortran, some model state (lazy tables,
 * caches, SAVEd values) carries over from one point to the next.
 */
#pragma once
#include <functional>
#include <memory>
#include <string>

#include "rcslacpol/io/run_config.hpp"
#include "rcslacpol/core/context.hpp"
#include "rcslacpol/io/kinematics.hpp"
#include "rcslacpol/io/point_result.hpp"

namespace rcslacpol {
namespace models {
class StructureFunctionModel;
}
namespace rc {
class InternalRC;
class ExternalRC;
}  // namespace rc
namespace target {
class TargetIntegration;
}
}  // namespace rcslacpol

namespace rcslacpol::driver {

/// Enables the optional bug fix `id` (e.g. "B38", case-insensitive; "all" = every one) in
/// `fixes`; returns false if the id has no selectable fix.  The default run reproduces
/// the Fortran, bugs included; each fix is described in the Translation guide.
bool enable_fix(Fixes& fixes, const std::string& id);

/// Creates the structure-function model of a run.  The model receives the shared Context
/// (flags, run constants, fixes) and the directory of the data tables.  This is the
/// plug-in point for a new model (the Developer manual): an empty factory selects the
/// set of models.model_set: StructureFunctions2021 (default) or StructureFunctions2012.
using ModelFactory =
    std::function<std::unique_ptr<models::StructureFunctionModel>(Context& ctx, const std::string& data_dir)>;

class Engine {
 public:
  /// Sets up models and RC for the run (reads the first data tables from `data_dir`).
  /// `model_factory`: structure-function model to use (empty = the set of models.model_set).
  /// Throws std::runtime_error for an unknown fix id.
  Engine(const config::RunConfig& cfg, const std::string& data_dir, const ModelFactory& model_factory = {});
  ~Engine();
  Engine(const Engine&) = delete;
  Engine& operator=(const Engine&) = delete;

  /// Radiative corrections for the next point (1-based index assigned in call order).
  /// Points must come in input order (model state carries over, see the file header).
  output::PointResult compute(const kinematics::KinematicPoint& input);

  bool has_target_integration() const { return target_ != nullptr; }
  /// 2012 codes actually used: target code ("NH3", "ND3", "LID", "HE3", ...),
  /// polarization type ("LONG", "TRAN", "ARBI") and experiment string (e.g. "E155_3").
  const std::string& target_code() const { return target_code_; }
  const std::string& polarization_type() const { return polarization_type_; }
  const std::string& experiment() const { return experiment_; }

 private:
  std::unique_ptr<Context> ctx_;                              ///< flags, run constants, fixes
  std::unique_ptr<models::StructureFunctionModel> sf_model_;  ///< F1, F2, g1, g2, form factors
  std::unique_ptr<rc::InternalRC> internal_;                  ///< Kukhto-Shumeiko internal RC
  std::unique_ptr<rc::ExternalRC> external_;                  ///< Mo-Tsai/Tsai external RC
  std::unique_ptr<target::TargetIntegration> target_;         ///< radiators + vertex average
  std::string target_code_, polarization_type_, experiment_;  ///< see the accessors
  double Z_eff_ = 0.0;   ///< effective Z of the radiators for the external RC (/KINLIST/ Z)
  double Q2_out_ = 0.0;  ///< Q^2 of the last integrated point (old value if nothing computed)
  int n_points_ = 0;     ///< points computed so far (= row of the results table)
};

}  // namespace rcslacpol::driver
