/*
 * target_rgc.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * RG-C extension (CLAS12 Run Group C), Phase 1: target profile (December 2026)
 *
 * New code (no Fortran counterpart).
 * Written by:      Darren W. Upton
 *                  with Claude (Anthropic)
 */
/**
 * @file target_rgc.cpp
 * @brief Average of the fully radiated cross section over the RG-C ammonia target (see the
 *        header).
 */
#include "rcslacpol/target/target_rgc.hpp"

#include <cmath>
#include <cstdio>

#include "rcslacpol/rc/eloss.hpp"

namespace rcslacpol::target {

namespace {
constexpr double kPi = 3.14159265358979323846;

const char* name_of(RGCRasterSampling s) {
  return s == RGCRasterSampling::UniformDisk ? "uniform_disk" : "mean_wall_distance";
}
const char* name_of(RGCRadiatorB b) { return b == RGCRadiatorB::ZEff ? "z_eff" : "per_material"; }
}  // namespace

TargetRGC::TargetRGC(Context& ctx, rc::InternalRC& internal, rc::ExternalRC& external,
                     const RGCIntegrationSettings& settings)
    : TargetIntegration(ctx, internal, external), settings_(settings), radiator_(settings.target) {
  // transverse nodes of the exit path: (distance to the wall along the electron azimuth, weight)
  const double r_max = radiator_.effective_raster_radius();
  if (settings_.raster_sampling == RGCRasterSampling::UniformDisk && r_max > 0.0) {
    const int n_r = rgc::raster_rings, n_psi = rgc::raster_azimuths;
    const double weight = 1.0 / (static_cast<double>(n_r) * static_cast<double>(n_psi));
    for (int i = 0; i < n_r; ++i) {
      const double r = r_max * std::sqrt((i + 0.5) / n_r);  // equal-area rings of the disk
      for (int j = 0; j < n_psi; ++j) {
        const double psi = (j + 0.5) * kPi / n_psi;  // the wall distance is even in psi
        transverse_.emplace_back(RadiatorRGC::wall_distance(rgc::radius, r, psi), weight);
      }
    }
  } else {
    transverse_.emplace_back(radiator_.mean_wall_distance(), 1.0);  // R_eff (= R without raster)
  }
  const std::size_t n_nodes = settings_.layers ? radiator_.vertex_nodes().size() : 1;
  std::printf("%s", radiator_.summary().c_str());
  std::printf("  period %s: vertex sampling %s (%zu node%s), raster sampling %s (%zu transverse node%s),\n"
              "  radiator_b %s (%s)\n",
              settings_.period.c_str(), settings_.layers ? "layers" : "center", n_nodes, n_nodes == 1 ? "" : "s",
              name_of(settings_.raster_sampling), transverse_.size(), transverse_.size() == 1 ? "" : "s",
              name_of(settings_.radiator_b),
              settings_.radiator_b == RGCRadiatorB::ZEff ? "t = sum t_i" : "t = sum b_i t_i / b(Z_eff)");
}

void TargetRGC::effective_radiators(const MaterialThicknesses& before, const MaterialThicknesses& after,
                                    double b_eff, double& t_before, double& t_after) const {
  if (settings_.radiator_b == RGCRadiatorB::ZEff) {
    t_before = total_X0(before);
    t_after = total_X0(after);
  } else {
    t_before = total_bX0(before) / b_eff;
    t_after = total_bX0(after) / b_eff;
  }
}

void TargetRGC::integrate(int point_index, double& Q2_out) {
  internal_at_point(point_index, Q2_out);
  const double theta_rad = internal_.point.theta_rad;
  // b of the effective Z of the external RC (Tsai: b = 4/3 (1 + F(Z)))
  double F_Z = 0.0, b_eff = 0.0;
  (void)rc::bremsstrahlung_spectrum(0.0, external_.kin.Z_eff, F_Z, b_eff);
  const double multiplier = radiator_multiplier();

  // fully_radiated() results of this point, reused for identical radiators
  struct Cached {
    double t_before, t_after, unpol, unpol_no_tails, pol;
  };
  std::vector<Cached> cache;
  double sum_w = 0.0, sum_unpol = 0.0, sum_unpol_no_tails = 0.0, sum_pol = 0.0, sum_tb = 0.0, sum_ta = 0.0;
  int n_vertices = 0;

  auto radiate_node = [&](const RGCVertexNode& node) {
    if (!(node.weight > 0.0)) return;  // outside the vz window
    const MaterialThicknesses before = radiator_.before(node.z);
    for (const auto& transverse : transverse_) {
      double t_b = 0.0, t_a = 0.0;
      effective_radiators(before, radiator_.after(node.z, theta_rad, transverse.first), b_eff, t_b, t_a);
      double unpol = 0.0, unpol_no_tails = 0.0, pol = 0.0;
      const Cached* hit = nullptr;
      for (const auto& c : cache)
        if (c.t_before == t_b && c.t_after == t_a) {
          hit = &c;
          break;
        }
      if (hit) {
        unpol = hit->unpol;
        unpol_no_tails = hit->unpol_no_tails;
        pol = hit->pol;
      } else {
        fully_radiated(t_b, t_a, unpol, unpol_no_tails, pol);
        cache.push_back({t_b, t_a, unpol, unpol_no_tails, pol});
      }
      const double w = node.weight * transverse.second;
      sum_w += w;
      sum_unpol += w * unpol;
      sum_unpol_no_tails += w * unpol_no_tails;
      sum_pol += w * pol;
      sum_tb += w * t_b * multiplier;
      sum_ta += w * t_a * multiplier;
      ++n_vertices;
    }
  };
  if (settings_.layers) {
    for (const auto& node : radiator_.vertex_nodes()) radiate_node(node);
  } else {
    radiate_node(radiator_.center_node());
  }

  if (!(sum_w > 0.0)) {
    std::printf(" rcslacpol: RG-C target: no vertex inside the vz window, point %d not radiated\n", point_index);
    const double nan = std::nan("");
    store_results(point_index, nan, nan, nan);
    return;
  }
  store_results(point_index, sum_unpol / sum_w, sum_unpol_no_tails / sum_w, sum_pol / sum_w);
  // output record: weighted means of the radiators (the engine divides the sums by n_vertices)
  diag_.n_vertices = n_vertices;
  diag_.t_before_sum = sum_tb / sum_w * n_vertices;
  diag_.t_after_sum = sum_ta / sum_w * n_vertices;
}

}  // namespace rcslacpol::target
