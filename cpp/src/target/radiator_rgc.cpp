/*
 * radiator_rgc.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * RG-C extension (CLAS12 Run Group C), Phase 1: target profile (December 2026)
 *
 * New code (no Fortran counterpart).  Port of DF_Calc/RGC_Targets.py and of the layered
 * ammonia model of DF_Calc/AuxTarget_RadModel.py (class AuxTarget).
 * Written by:      Darren W. Upton
 *                  with Claude (Anthropic)
 */
/**
 * @file radiator_rgc.cpp
 * @brief RG-C ammonia target: layers, radiators per material, vertex nodes (see the header).
 *
 * Correspondence with AuxTarget_RadModel.py (same numbers, same order of the layers and nodes):
 *   AuxTarget.__init__ layers / Gauss-Legendre nodes  -> RadiatorRGC::RadiatorRGC
 *   AuxTarget.C(z) (b-weighted)                       -> total_bX0(integral(z))
 *   AuxTarget.bt_before(z)                            -> total_bX0(before(z))
 *   AuxTarget.bt_after(theta, z) with R_eff           -> total_bX0(after(z, theta, R_eff))
 *   RGC_Targets.mean_wall_distance                    -> RadiatorRGC::mean_wall_distance
 *   AuxTarget_RadModel_v2.vz_acceptance               -> RadiatorRGC::acceptance
 */
#include "rcslacpol/target/radiator_rgc.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace rcslacpol::target {

namespace {
/// pi to full double precision, as numpy (constants::pi is the truncated Fortran value).
constexpr double kPi = 3.14159265358979323846;

std::string fmt_line(const char* fmt, double a, double b = 0.0, double c = 0.0, double d = 0.0) {
  char buf[256];
  std::snprintf(buf, sizeof buf, fmt, a, b, c, d);
  return buf;
}
}  // namespace

namespace rgc {
const Period* find_period(const std::string& name) {
  for (const auto& p : periods)
    if (name == p.name) return &p;
  return nullptr;
}
}  // namespace rgc

double total_X0(const MaterialThicknesses& t) {
  double sum = 0.0;
  for (double v : t) sum += v;
  return sum;
}

double total_bX0(const MaterialThicknesses& t) {
  double sum = 0.0;
  for (int i = 0; i < rgc::kNumMaterials; ++i) sum += rgc::material_table[i].b * t[i];
  return sum;
}

double normal_cdf(double u) { return 0.5 * std::erfc(-u / std::sqrt(2.0)); }

void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
  x.assign(static_cast<std::size_t>(n), 0.0);
  w.assign(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < (n + 1) / 2; ++i) {
    // i-th root of P_n from above, refined by Newton's method
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
    double dp = 1.0;
    for (int iter = 0; iter < 100; ++iter) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= n; ++j) {  // recurrence: p1 = P_j(z), p2 = P_{j-1}(z)
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      dp = n * (z * p1 - p2) / (z * z - 1.0);  // P_n'(z)
      const double step = p1 / dp;
      z -= step;
      if (std::fabs(step) <= 1e-15) break;
    }
    x[static_cast<std::size_t>(i)] = -z;  // ascending order, as numpy
    x[static_cast<std::size_t>(n - 1 - i)] = z;
    const double weight = 2.0 / ((1.0 - z * z) * dp * dp);
    w[static_cast<std::size_t>(i)] = weight;
    w[static_cast<std::size_t>(n - 1 - i)] = weight;
  }
}

double RadiatorRGC::wall_distance(double R, double r, double psi) {
  const double r_sin = r * std::sin(psi);
  return -r * std::cos(psi) + std::sqrt(R * R - r_sin * r_sin);
}

double RadiatorRGC::mean_wall_distance(double R, double r_raster, int n) {
  if (r_raster <= 0.0) return R;
  r_raster = std::min(r_raster, R);
  double sum = 0.0;
  for (int i = 0; i < n; ++i) {
    const double r0 = r_raster * std::sqrt((i + 0.5) / n);
    for (int j = 0; j < n; ++j) {
      const double psi = (j + 0.5) / n * 2.0 * kPi;
      sum += wall_distance(R, r0, psi);
    }
  }
  return sum / (static_cast<double>(n) * static_cast<double>(n));
}

RadiatorRGC::RadiatorRGC(const RGCTargetSettings& settings) : s_(settings) {
  if (!(s_.packing_fraction > 0.0)) throw std::invalid_argument("RG-C target: packing_fraction must be > 0");
  if (!(s_.slice_length > 0.0)) throw std::invalid_argument("RG-C target: slice_cm must be > 0");
  if (s_.nodes_per_slice < 1 || s_.nodes_per_slice > 64)
    throw std::invalid_argument("RG-C target: nodes_per_slice must be 1..64");
  if (!(s_.vz_max > s_.vz_min)) throw std::invalid_argument("RG-C target: vz window needs vz_min < vz_max");
  if (!(s_.vz_resolution >= 0.0) || !(s_.side_wall_X0 >= 0.0) || !(s_.extra_before_X0 >= 0.0) ||
      !(s_.extra_after_X0 >= 0.0))
    throw std::invalid_argument("RG-C target: vz resolution and radiator thicknesses must be >= 0");

  // ---- lengths (RGC_Targets.contracted) ----
  const double contraction = s_.shrink ? (1.0 + rgc::alpha_iso) : 1.0;
  L_ = rgc::bath_length_warm * contraction;
  L_cell_ = rgc::cell_length_warm * contraction;
  const double z_center = 0.5 * L_;
  const double d_cell_window = rgc::al_cell_window;
  const double d_bath_window = 0.5 * (rgc::al_total_gcm2 / rgc::al_density - 2.0 * d_cell_window);
  const double cell_z0 = z_center - 0.5 * L_cell_, cell_z1 = z_center + 0.5 * L_cell_;
  beads_z0_ = cell_z0 + d_cell_window;
  beads_z1_ = cell_z1 - d_cell_window;
  // bath packing fraction (l_A = PF L) -> bead volume fraction inside the cell
  f_beads_ = s_.packing_fraction * L_ / (beads_z1_ - beads_z0_);
  if (!(f_beads_ > 0.0 && f_beads_ <= 1.0)) {
    char buf[160];
    std::snprintf(buf, sizeof buf, "RG-C target: PF = %g gives a bead fraction %.3f in the cell (must be <= 1)",
                  s_.packing_fraction, f_beads_);
    throw std::invalid_argument(buf);
  }

  // ---- radiation lengths per cm of each mixture (DF note Eq. 14, RGC_Targets.mix) ----
  const auto& table = rgc::material_table;
  MaterialThicknesses aluminum{}, helium{}, beads{};
  aluminum[rgc::kAluminum] = 1.0 * rgc::al_density / table[rgc::kAluminum].X0_gcm2;
  helium[rgc::kHelium] = 1.0 * rgc::lhe_density / table[rgc::kHelium].X0_gcm2;
  const rgc::MaterialId bead_id = s_.deuterated ? rgc::kND3 : rgc::kNH3;
  const double bead_density = s_.deuterated ? rgc::nd3_density : rgc::nh3_density;
  beads[bead_id] = f_beads_ * bead_density / table[bead_id].X0_gcm2;
  beads[rgc::kHelium] = (1.0 - f_beads_) * rgc::lhe_density / table[rgc::kHelium].X0_gcm2;
  const double polarizable_density =
      rgc::nuclei_per_molecule * (f_beads_ * bead_density / table[bead_id].molar_mass);

  // ---- layers along z (AuxTarget.__init__ for NH3 / ND3) ----
  const char* bead_name = s_.deuterated ? "ND3" : "NH3";
  add_layer(0.0, d_bath_window, "bath window (Al)", aluminum, 0.0);
  add_layer(d_bath_window, cell_z0, "LHe (bath)", helium, 0.0);
  add_layer(cell_z0, beads_z0_, "cell window (Al)", aluminum, 0.0);
  // vertex slices of the bead column (numpy.linspace edges; Python round() = half to even)
  const int n_slices = std::max(1, static_cast<int>(std::nearbyint((beads_z1_ - beads_z0_) / s_.slice_length)));
  const double step = (beads_z1_ - beads_z0_) / n_slices;
  for (int k = 0; k < n_slices; ++k) {
    const double z0 = k * step + beads_z0_;
    const double z1 = (k + 1 == n_slices) ? beads_z1_ : (k + 1) * step + beads_z0_;
    add_layer(z0, z1, std::string(bead_name) + " beads + LHe [" + std::to_string(k) + "]", beads,
              polarizable_density);
  }
  add_layer(beads_z1_, cell_z1, "cell window (Al)", aluminum, 0.0);
  add_layer(cell_z1, L_ - d_bath_window, "LHe (bath)", helium, 0.0);
  add_layer(L_ - d_bath_window, L_, "bath window (Al)", aluminum, 0.0);

  // ---- raster ----
  r_raster_ = std::min(std::max(s_.raster_radius, 0.0), rgc::radius);
  R_eff_ = mean_wall_distance(rgc::radius, s_.raster_radius, rgc::wall_distance_grid);

  // ---- vertex nodes: Gauss-Legendre per layer that holds polarizable nuclei ----
  std::vector<double> gx, gw;
  for (std::size_t i = 0; i < layers_.size(); ++i) {
    const auto& layer = layers_[i];
    if (!(layer.polarizable_density > 0.0)) continue;
    const int nz = (layer.z1 - layer.z0 < rgc::thin_layer) ? 1 : s_.nodes_per_slice;
    gauss_legendre(nz, gx, gw);
    for (int k = 0; k < nz; ++k) {
      const double z = 0.5 * (layer.z0 + layer.z1) + 0.5 * (layer.z1 - layer.z0) * gx[static_cast<std::size_t>(k)];
      const double dz = 0.5 * (layer.z1 - layer.z0) * gw[static_cast<std::size_t>(k)];
      nodes_.push_back(make_node(z, dz, static_cast<int>(i)));
    }
  }
  // one node for the whole bead column (vertex_sampling = "center")
  const double z_mid = 0.5 * (beads_z0_ + beads_z1_);
  int mid_layer = 0;
  for (std::size_t i = 0; i < layers_.size(); ++i)
    if (layers_[i].polarizable_density > 0.0 && layers_[i].z0 <= z_mid && z_mid <= layers_[i].z1) {
      mid_layer = static_cast<int>(i);
      break;
    }
  center_ = make_node(z_mid, beads_z1_ - beads_z0_, mid_layer);
}

void RadiatorRGC::add_layer(double z0, double z1, const std::string& label, const MaterialThicknesses& per_cm,
                            double polarizable_density) {
  if (!(z1 > z0 + 1e-12)) return;  // empty layer (AuxTarget.add)
  RGCLayer layer;
  layer.z0 = z0;
  layer.z1 = z1;
  layer.label = label;
  layer.X0_per_cm = per_cm;
  layer.polarizable_density = polarizable_density;
  layers_.push_back(layer);
}

RGCVertexNode RadiatorRGC::make_node(double z, double dz, int layer) const {
  RGCVertexNode node;
  node.z = z;
  node.dz = dz;
  node.layer = layer;
  node.vz_lab = vz_lab(z);
  node.acceptance = acceptance(node.vz_lab);
  node.weight = layers_[static_cast<std::size_t>(layer)].polarizable_density * dz * node.acceptance;
  return node;
}

double RadiatorRGC::acceptance(double vz) const {
  if (s_.vz_resolution <= 0.0) return (vz >= s_.vz_min && vz <= s_.vz_max) ? 1.0 : 0.0;
  return normal_cdf((s_.vz_max - vz) / s_.vz_resolution) - normal_cdf((s_.vz_min - vz) / s_.vz_resolution);
}

double RadiatorRGC::polarizable_areal_density() const {
  double sum = 0.0;
  for (const auto& layer : layers_) sum += layer.polarizable_density * (layer.z1 - layer.z0);
  return sum;
}

MaterialThicknesses RadiatorRGC::integral(double z) const {
  MaterialThicknesses t{};
  for (const auto& layer : layers_) {
    if (z <= layer.z0) break;
    const double length = std::min(z, layer.z1) - layer.z0;
    for (int m = 0; m < rgc::kNumMaterials; ++m) t[static_cast<std::size_t>(m)] += length * layer.X0_per_cm[static_cast<std::size_t>(m)];
  }
  return t;
}

MaterialThicknesses RadiatorRGC::before(double z) const {
  MaterialThicknesses t = integral(z);
  t[rgc::kOutside] += s_.extra_before_X0;
  return t;
}

MaterialThicknesses RadiatorRGC::after(double z, double theta_rad, double d_wall) const {
  MaterialThicknesses t{};
  const double cos_theta = std::cos(theta_rad), sin_theta = std::sin(theta_rad);
  // where the track reaches the wall radius along z (AuxTarget.bt_after); valid for 0 < theta < pi/2
  double z_out = std::numeric_limits<double>::infinity();  // theta <= 0: along the beam, through the end window
  if (theta_rad > 0.0 && cos_theta > 0.0) z_out = z + d_wall / std::tan(theta_rad);
  if (cos_theta <= 0.0) z_out = z;  // theta >= 90 deg: not a geometry of this target; side wall only
  const bool through_end = z_out >= L_;
  if (cos_theta > 0.0) {
    const MaterialThicknesses t_out = integral(std::min(z_out, L_)), t_vertex = integral(z);
    for (int m = 0; m < rgc::kNumMaterials; ++m) {
      const auto i = static_cast<std::size_t>(m);
      t[i] = (t_out[i] - t_vertex[i]) / cos_theta;
    }
  }
  if (!through_end && sin_theta > 0.0) t[rgc::kOutside] += s_.side_wall_X0 / sin_theta;
  t[rgc::kOutside] += s_.extra_after_X0;
  return t;
}

std::string RadiatorRGC::summary() const {
  std::string s = std::string("RG-C target ") + (s_.deuterated ? "ND3" : "NH3") + (s_.shrink ? " (cold)" : " (warm)") + ":\n";
  s += fmt_line("  bath L = %.5f cm, cell %.5f cm, bead column %.5f - %.5f cm\n", L_, L_cell_, beads_z0_, beads_z1_);
  s += fmt_line("  PF (bath) = %.4f -> bead fraction in the cell f = %.5f\n", s_.packing_fraction, f_beads_);
  s += fmt_line("  raster %.3f cm -> mean wall distance R_eff = %.5f cm (R = %.3f cm)\n", r_raster_, R_eff_, rgc::radius);
  s += fmt_line("  vz window [%.2f, %.2f] cm, sigma_vz = %.3f cm, bath center at vz = %.3f cm\n", s_.vz_min, s_.vz_max,
              s_.vz_resolution, s_.vz_center);
  s += "  layers: z0 [cm]   z1 [cm]   X0/cm      b X0/cm    label\n";
  for (const auto& layer : layers_) {
    char buf[200];
    std::snprintf(buf, sizeof buf, "    %9.5f %9.5f %10.6f %10.6f  %s\n", layer.z0, layer.z1, total_X0(layer.X0_per_cm),
                  total_bX0(layer.X0_per_cm), layer.label.c_str());
    s += buf;
  }
  const MaterialThicknesses whole = integral(L_);
  s += fmt_line("  whole bath: t = %.6f X0, sum b t = %.6f (outside: before %.5f, after %.5f X0", total_X0(whole),
              total_bX0(whole), s_.extra_before_X0, s_.extra_after_X0);
  s += fmt_line(", side wall %.6f X0)\n", s_.side_wall_X0);
  double weight_sum = 0.0;
  for (const auto& node : nodes_) weight_sum += node.weight;
  s += fmt_line("  vertex nodes: %.0f in the bead column, sum of weights %.6e mol/cm^2 (areal %.6e mol/cm^2)\n",
              static_cast<double>(nodes_.size()), weight_sum, polarizable_areal_density());
  return s;
}

}  // namespace rcslacpol::target
