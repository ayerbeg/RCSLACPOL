/*
 * target_rgc.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * RG-C extension (CLAS12 Run Group C), Phase 1: target profile (December 2026)
 *
 * New code (no Fortran counterpart).
 * Written by:      Darren W. Upton
 *                  with Claude (Anthropic)
 */
/**
 * @file target_rgc.hpp
 * @brief Fully radiated cross section of one kinematic point averaged over the RG-C ammonia
 *        target (geometry.model = "RGC").
 *
 * For one kinematic point, integrate()
 *   1. computes the Born and internally radiated cross sections at the point (as every target);
 *   2. for each vertex node of the bead column (RadiatorRGC::vertex_nodes(), or one node with
 *      vertex_sampling = "center") and each transverse node of the raster (one node at the mean
 *      wall distance R_eff, or a uniform-disk grid of raster points and electron azimuths),
 *      gets t_b, t_a from RadiatorRGC and calls fully_radiated();
 *   3. averages with the weights w = n_P dz a(vz) x (transverse weight), where n_P is the
 *      density of the polarizable nuclei and a(vz) the probability that the vertex is
 *      reconstructed inside the vz window of the run period.
 *
 * Radiators passed to the external RC (which uses one effective Z for the whole target):
 *   radiator_b = "per_material": t = (sum_i b_i t_i) / b(Z_eff), so that b(Z_eff) t equals the
 *                b-weighted thickness of the DF note (Eq. 14) and of the Python chain;
 *   radiator_b = "z_eff":        t = sum_i t_i (the convention of the legacy geometries).
 * The spectrum shape keeps Tsai's F(Z) term at Z_eff in both cases (the Python chain drops it).
 *
 * Results of fully_radiated() are reused within a point when two nodes give the same (t_b, t_a)
 * (tracks through the end window at different raster points).  The output columns
 * t_before_X0, t_after_X0 hold the weighted means of the radiators passed to the external RC.
 */
#pragma once
#include <string>
#include <utility>
#include <vector>

#include "rcslacpol/target/radiator_rgc.hpp"
#include "rcslacpol/target/target_integration.hpp"

namespace rcslacpol::target {

/// Transverse sampling of the raster for the exit path through the side wall.
enum class RGCRasterSampling {
  MeanWallDistance,  ///< one node at R_eff (the Python chain)
  UniformDisk        ///< rgc::raster_rings x rgc::raster_azimuths raster points and azimuths
};
/// Thickness passed to the external RC, which has one effective Z (see the file header).
enum class RGCRadiatorB {
  PerMaterial,  ///< t = sum b_i t_i / b(Z_eff)
  ZEff          ///< t = sum t_i
};

/// Settings of the RG-C target integration.
struct RGCIntegrationSettings {
  RGCTargetSettings target;  ///< geometry, period window, vertex nodes
  bool layers = true;        ///< false: one vertex node for the whole bead column ("center")
  RGCRasterSampling raster_sampling = RGCRasterSampling::MeanWallDistance;
  RGCRadiatorB radiator_b = RGCRadiatorB::PerMaterial;
  std::string period;        ///< run period (for the run log)
};

/// RG-C ammonia target (see the file header).
class TargetRGC : public TargetIntegration {
 public:
  /// Builds the radiator model (throws std::invalid_argument for impossible settings) and
  /// prints its summary.
  TargetRGC(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external, const RGCIntegrationSettings& settings);
  void integrate(int point_index, double& Q2_out) override;

  const RadiatorRGC& radiator() const { return radiator_; }
  const RGCIntegrationSettings& settings() const { return settings_; }
  /// Transverse nodes: (distance to the wall along the electron azimuth [cm], weight); the
  /// weights sum to 1.
  const std::vector<std::pair<double, double>>& transverse_nodes() const { return transverse_; }
  /// Radiators [radiation lengths] passed to the external RC for the per-material thicknesses
  /// before/after a vertex; b_eff = b(Z_eff) of the external RC.
  void effective_radiators(const MaterialThicknesses& before, const MaterialThicknesses& after, double b_eff,
                           double& t_before, double& t_after) const;

 private:
  RGCIntegrationSettings settings_;
  RadiatorRGC radiator_;
  std::vector<std::pair<double, double>> transverse_;
};

}  // namespace rcslacpol::target
