/*
 * test_rgc_radiator.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * RG-C extension (CLAS12 Run Group C), Phase 1: target profile (December 2026)
 *
 * New code (no Fortran counterpart).
 * Written by:      Darren W. Upton
 *                  with Claude (Anthropic)
 */
// Validation of the RG-C radiator model (include/rcslacpol/target/radiator_rgc.hpp).
//
//  1. Self-checks (always): Gauss-Legendre rule, wall distances, contiguous layers, node weights
//     = areal density of the polarizable nuclei, radiators at the ends of the bath, end-window
//     and side-wall exits, vz acceptance.
//  2. Comparison with the Python chain (DF_Calc/AuxTarget_RadModel.py, the reference of the RG-C
//     analysis) at the same vertex nodes, if the table written by make_rgc_reference.py exists
//     (argument 1): node positions, lengths, lab vz and acceptance, R_eff, and the b-weighted
//     radiators b t_before, b t_after to 1e-6.
//
// Usage: test_rgc_radiator [reference table]
// Return code: 0 all passed; 1 a check failed; 77 self-checks passed but no reference table
// (CTest reports the test as skipped).
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "rcslacpol/target/radiator_rgc.hpp"

using namespace rcslacpol::target;

namespace {

int n_checks = 0, n_failed = 0;

void check(bool ok, const std::string& what) {
  ++n_checks;
  if (!ok) {
    ++n_failed;
    if (n_failed <= 50) std::printf("  FAIL: %s\n", what.c_str());
  }
}

std::string fmt(const char* f, double a, double b = 0.0, double c = 0.0) {
  char buf[256];
  std::snprintf(buf, sizeof buf, f, a, b, c);
  return buf;
}

RGCTargetSettings settings_for(bool deuterated, double pf, const rgc::Period& p) {
  RGCTargetSettings s;
  s.deuterated = deuterated;
  s.packing_fraction = pf;
  s.raster_radius = p.raster_radius;
  s.vz_center = 0.5 * (p.vz_min + p.vz_max);
  s.vz_min = p.vz_min;
  s.vz_max = p.vz_max;
  return s;
}

void self_checks() {
  std::printf("self-checks\n");
  // Gauss-Legendre: weights sum to 2, x^2 and x^4 integrated exactly, nodes ascending
  for (int n = 1; n <= 8; ++n) {
    std::vector<double> x, w;
    gauss_legendre(n, x, w);
    double s0 = 0, s2 = 0, s4 = 0;
    for (int i = 0; i < n; ++i) {
      s0 += w[i];
      s2 += w[i] * x[i] * x[i];
      s4 += w[i] * std::pow(x[i], 4);
      if (i > 0) check(x[i] > x[i - 1], fmt("Gauss-Legendre n=%g: nodes ascending", n));
    }
    check(std::fabs(s0 - 2.0) < 1e-14, fmt("Gauss-Legendre n=%g: sum of weights = 2 (%.17g)", n, s0));
    if (n >= 2) check(std::fabs(s2 - 2.0 / 3.0) < 1e-14, fmt("Gauss-Legendre n=%g: int x^2 (%.17g)", n, s2));
    if (n >= 3) check(std::fabs(s4 - 2.0 / 5.0) < 1e-14, fmt("Gauss-Legendre n=%g: int x^4 (%.17g)", n, s4));
  }
  // wall distances
  const double R = rgc::radius;
  check(RadiatorRGC::wall_distance(R, 0.0, 1.3) == R, "wall distance from the axis = R");
  check(std::fabs(RadiatorRGC::wall_distance(R, 0.5, 0.0) - 0.5) < 1e-15, "wall distance toward psi = 0");
  check(std::fabs(RadiatorRGC::wall_distance(R, 0.5, 3.14159265358979323846) - 1.5) < 1e-15,
        "wall distance toward psi = pi");
  check(RadiatorRGC::mean_wall_distance(R, 0.0) == R, "R_eff without raster = R");
  for (double r : {0.3, 0.6, 0.85}) {
    const double R_eff = RadiatorRGC::mean_wall_distance(R, r);
    check(R_eff < R && R_eff > R - r, fmt("R_eff(raster %g) = %g in (R - r, R)", r, R_eff));
  }

  for (bool deuterated : {false, true})
    for (double pf : {0.45, 0.55, 0.65})
      for (const auto& period : rgc::periods) {
        const std::string tag = std::string(deuterated ? "ND3" : "NH3") + fmt(" PF %g ", pf) + period.name;
        const RadiatorRGC rad(settings_for(deuterated, pf, period));
        const auto& layers = rad.layers();
        const double L = rad.bath_length();
        check(!layers.empty() && layers.front().z0 == 0.0 && layers.back().z1 == L, tag + ": layers span [0, L]");
        for (std::size_t i = 1; i < layers.size(); ++i)
          check(layers[i].z0 == layers[i - 1].z1, tag + ": layers contiguous");
        // node lengths sum to the bead column; weights (a ~ 1) to the areal density
        double sum_dz = 0, sum_w = 0;
        for (const auto& node : rad.vertex_nodes()) {
          sum_dz += node.dz;
          sum_w += node.weight;
          check(node.acceptance >= 0.0 && node.acceptance <= 1.0, tag + ": 0 <= a(vz) <= 1");
          check(node.acceptance > 0.999, tag + fmt(": a(vz) ~ 1 inside the DIS window (vz %g: %g)", node.vz_lab,
                                                    node.acceptance));
          check(node.z > rad.beads_begin() && node.z < rad.beads_end(), tag + ": node inside the bead column");
        }
        const double column = rad.beads_end() - rad.beads_begin();
        check(std::fabs(sum_dz - column) < 1e-12, tag + fmt(": sum dz = bead column (%.15g, %.15g)", sum_dz, column));
        check(std::fabs(sum_w / rad.polarizable_areal_density() - 1.0) < 1e-3,
              tag + fmt(": sum of weights = areal density x a (%.8g / %.8g)", sum_w, rad.polarizable_areal_density()));
        check(std::fabs(rad.center_node().dz - column) < 1e-15, tag + ": center node stands for the column");
        // radiators: nothing before z = 0; end-window exit at small angle: before + after cos = whole bath
        const MaterialThicknesses t0 = rad.before(0.0);
        check(total_X0(t0) == rgc::extra_before_X0, tag + ": t_b(0) = material outside");
        const double whole = total_X0(rad.before(L));
        double previous = -1.0;
        for (const auto& node : rad.vertex_nodes()) {
          const double tb = total_X0(rad.before(node.z));
          check(tb > previous, tag + ": t_b increases along z");
          previous = tb;
          const double theta = 1.0e-3;
          const double ta = total_X0(rad.after(node.z, theta, rad.mean_wall_distance()));
          check(std::fabs(tb + ta * std::cos(theta) - whole) < 1e-12,
                tag + fmt(": end-window exit, t_b + t_a cos = whole (z %g: %.15g)", node.z, tb + ta * std::cos(theta)));
          // 40 deg: the first node leaves through the side wall
          const double theta40 = 40.0 * 3.14159265358979323846 / 180.0;
          const MaterialThicknesses a40 = rad.after(node.z, theta40, rad.mean_wall_distance());
          const bool side = node.z + rad.mean_wall_distance() / std::tan(theta40) < L;
          if (side)
            check(std::fabs(a40[rgc::kOutside] - rad.settings().side_wall_X0 / std::sin(theta40)) < 1e-15,
                  tag + ": side-wall exit adds side_wall / sin(theta)");
          else
            check(a40[rgc::kOutside] == 0.0, tag + ": end-window exit has no side wall");
        }
        // b-weighted thickness: between the smallest and the largest b of the materials
        const MaterialThicknesses tL = rad.before(L);
        const double ratio = total_bX0(tL) / total_X0(tL);
        check(ratio > 1.3598 - 1e-12 && ratio < 1.3667 + 1e-12, tag + fmt(": b(average) = %g in Table III range", ratio));
      }
  // informational: half the bath (foils excluded) at PF 0.5 against the DF note's Table IV
  for (bool deuterated : {false, true}) {
    const RadiatorRGC rad(settings_for(deuterated, 0.5, rgc::periods[0]));
    MaterialThicknesses t = rad.before(rad.bath_length());
    t[rgc::kAluminum] = 0.0;
    std::printf("  %s, PF 0.5: b t / 2 without the foils = %.7f (DF note Table IV: %s)\n", deuterated ? "ND3" : "NH3",
                0.5 * total_bX0(t), deuterated ? "0.0449240" : "0.0454598");
  }
}

struct RefKey {
  std::string target, period;
  double pf;
  bool operator<(const RefKey& o) const {
    if (target != o.target) return target < o.target;
    if (period != o.period) return period < o.period;
    return pf < o.pf;
  }
};

/// Compares with the table of make_rgc_reference.py; returns false if the file is missing.
bool compare_reference(const std::string& path) {
  std::ifstream in(path);
  if (!in) return false;
  std::printf("comparison with %s\n", path.c_str());
  std::map<RefKey, std::unique_ptr<RadiatorRGC>> radiators;
  std::string line;
  int n_rows = 0;
  double max_db = 0, max_da = 0, max_dz = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line);
    std::string target, period;
    double pf, theta_deg, z, dz, vz, acc, bt_before, bt_after, R_eff;
    int k;
    if (!(is >> target >> pf >> period >> theta_deg >> k >> z >> dz >> vz >> acc >> bt_before >> bt_after >> R_eff)) {
      check(false, "unreadable reference line: " + line);
      continue;
    }
    const rgc::Period* p = rgc::find_period(period);
    if (!p) {
      check(false, "unknown period in the reference: " + period);
      continue;
    }
    auto& rad = radiators[{target, period, pf}];
    if (!rad) rad = std::make_unique<RadiatorRGC>(settings_for(target == "ND3", pf, *p));
    ++n_rows;
    const std::string tag = target + fmt(" PF %g ", pf) + period + fmt(" theta %g node %g", theta_deg, k);
    const auto& nodes = rad->vertex_nodes();
    if (k < 0 || k >= static_cast<int>(nodes.size())) {
      check(false, tag + ": node index outside the C++ nodes");
      continue;
    }
    const auto& node = nodes[static_cast<std::size_t>(k)];
    max_dz = std::fmax(max_dz, std::fabs(node.z - z));
    check(std::fabs(node.z - z) < 1e-9, tag + fmt(": z %.12g vs %.12g", node.z, z));
    check(std::fabs(node.dz - dz) < 1e-12, tag + fmt(": dz %.15g vs %.15g", node.dz, dz));
    check(std::fabs(node.vz_lab - vz) < 1e-9, tag + fmt(": vz %.12g vs %.12g", node.vz_lab, vz));
    check(std::fabs(node.acceptance - acc) < 1e-9, tag + fmt(": a(vz) %.12g vs %.12g", node.acceptance, acc));
    check(std::fabs(rad->mean_wall_distance() - R_eff) < 1e-12,
          tag + fmt(": R_eff %.15g vs %.15g", rad->mean_wall_distance(), R_eff));
    const double theta = theta_deg * (3.14159265358979323846 / 180.0);  // as numpy.deg2rad
    const double b_before = total_bX0(rad->before(z));
    const double b_after = total_bX0(rad->after(z, theta, R_eff));
    max_db = std::fmax(max_db, std::fabs(b_before - bt_before));
    max_da = std::fmax(max_da, std::fabs(b_after - bt_after));
    check(std::fabs(b_before - bt_before) < 1e-6, tag + fmt(": b t_before %.10g vs %.10g", b_before, bt_before));
    check(std::fabs(b_after - bt_after) < 1e-6, tag + fmt(": b t_after %.10g vs %.10g", b_after, bt_after));
  }
  check(n_rows > 0, "the reference table has rows");
  std::printf("  %d rows; max |dz| = %.3g cm, max |b t_b diff| = %.3g, max |b t_a diff| = %.3g\n", n_rows, max_dz,
              max_db, max_da);
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  self_checks();
  const bool compared = argc > 1 && compare_reference(argv[1]);
  std::printf("%d checks, %d failed\n", n_checks, n_failed);
  if (n_failed > 0) return 1;
  if (!compared) {
    std::printf("reference table %s not found: comparison with the Python chain skipped\n"
                "(make it with tests/rgc/make_rgc_reference.py)\n",
                argc > 1 ? argv[1] : "(none given)");
    return 77;
  }
  return 0;
}
