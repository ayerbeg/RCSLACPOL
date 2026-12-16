/*
 * run_file.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file run_file.cpp
 * @brief TOML run files: option table, reader, overrides, writer and template.
 *
 * The option table below is the single definition of every run-file setting: its
 * section, key, description, legacy name, whether it appears active in the template,
 * and how it is read from / written to a RunConfig.  Everything else (unknown-key
 * detection, the template, to_toml) is derived from it.
 *
 * This is the only translation unit that includes toml++ (third_party/tomlplusplus).
 */
#include "rcslacpol/io/run_file.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <sstream>

#define TOML_EXCEPTIONS 1
#include "toml.hpp"

namespace rcslacpol::config {

namespace {

// ------------------------------------------------------------------------------------
// Formatting helpers (TOML literals)
// ------------------------------------------------------------------------------------

/// Shortest decimal representation that reads back to the same double, always with a
/// decimal point or an exponent (so TOML sees a float).
std::string fmt_double(double x) {
  if (std::isnan(x)) return "nan";
  if (std::isinf(x)) return x > 0 ? "inf" : "-inf";
  char buf[40];
  for (int prec = 1; prec <= 17; ++prec) {
    std::snprintf(buf, sizeof buf, "%.*g", prec, x);
    if (std::strtod(buf, nullptr) == x) break;
  }
  std::string s = buf;
  if (s.find_first_of(".eEn") == std::string::npos) s += ".0";
  return s;
}

std::string quote(const std::string& s) {
  std::string r = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') r += '\\';
    r += c;
  }
  return r + "\"";
}

std::string fmt_bool(bool b) { return b ? "true" : "false"; }

std::string fmt_string_list(const std::vector<std::string>& v) {
  std::string s = "[";
  for (std::size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + quote(v[i]);
  return s + "]";
}

std::string fmt_double_list(const std::vector<double>& v) {
  std::string s = "[";
  for (std::size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + fmt_double(v[i]);
  return s + "]";
}

std::string line_of(const toml::node& n) {
  const auto& src = n.source();
  return src.begin.line ? " (line " + std::to_string(src.begin.line) + ")" : std::string();
}

// ------------------------------------------------------------------------------------
// Typed readers of a TOML node ("" = ok, otherwise an error message)
// ------------------------------------------------------------------------------------

std::string get_double(const toml::node& n, double& out) {
  if (const auto* f = n.as_floating_point()) {
    out = f->get();
    return "";
  }
  if (const auto* i = n.as_integer()) {
    out = static_cast<double>(i->get());
    return "";
  }
  return "expected a number";
}

std::string get_string(const toml::node& n, std::string& out) {
  if (const auto* s = n.as_string()) {
    out = s->get();
    return "";
  }
  return "expected a string in \"quotes\"";
}

std::string get_bool(const toml::node& n, bool& out) {
  if (const auto* b = n.as_boolean()) {
    out = b->get();
    return "";
  }
  return "expected true or false";
}

std::string get_int(const toml::node& n, int& out) {
  if (const auto* i = n.as_integer()) {
    out = static_cast<int>(i->get());
    return "";
  }
  if (const auto* f = n.as_floating_point()) {  // 3.0 is accepted as 3
    const double v = f->get();
    if (v == std::floor(v) && std::fabs(v) < 1.0e9) {
      out = static_cast<int>(v);
      return "";
    }
  }
  return "expected an integer";
}

std::string get_string_list(const toml::node& n, std::vector<std::string>& out) {
  const auto* a = n.as_array();
  if (!a) return "expected a list of strings, e.g. [\"a\", \"b\"]";
  out.clear();
  for (const auto& el : *a) {
    std::string s;
    if (!get_string(el, s).empty()) return "expected a list of strings";
    out.push_back(s);
  }
  return "";
}

/// A list of numbers given as [v1, v2, ...] or as {from = a, to = b, step = c}.
std::string get_value_list(const toml::node& n, ValueList& out) {
  out.values.clear();
  if (const auto* a = n.as_array()) {
    for (const auto& el : *a) {
      double v;
      if (!get_double(el, v).empty()) return "expected a list of numbers";
      out.values.push_back(v);
    }
    return out.values.empty() ? "empty list" : "";
  }
  if (const auto* t = n.as_table()) {
    double from = 0, to = 0, step = 0;
    const toml::node* nf = t->get("from");
    const toml::node* nt = t->get("to");
    const toml::node* ns = t->get("step");
    if (!nf || !nt || !ns || t->size() != 3) return "expected {from = ..., to = ..., step = ...}";
    if (!get_double(*nf, from).empty() || !get_double(*nt, to).empty() ||
        !get_double(*ns, step).empty())
      return "from, to, step must be numbers";
    if (!(step > 0.0) || to < from) return "need step > 0 and to >= from";
    const long n_steps = static_cast<long>(std::floor((to - from) / step + 1e-9));
    if (n_steps > 100000) return "too many grid values";
    for (long i = 0; i <= n_steps; ++i) out.values.push_back(from + static_cast<double>(i) * step);
    return "";
  }
  return "expected a list [..] or {from = .., to = .., step = ..}";
}

// ------------------------------------------------------------------------------------
// The option table
// ------------------------------------------------------------------------------------

struct Option {
  std::string section;  ///< "run", "target", ..., "kinematics.grid"
  std::string key;
  std::string help;     ///< description (shown in the template)
  std::string allowed;  ///< "a | b | c" for choices ("" otherwise)
  std::string legacy;   ///< corresponding Fortran control-file setting
  bool active;          ///< uncommented in the template
  std::function<std::string(const RunConfig&)> get;                ///< TOML literal of the value
  std::function<std::string(RunConfig&, const toml::node&)> set;  ///< "" = ok, else error
  std::function<bool(const RunConfig&)> present = nullptr;        ///< write in to_toml? (null = always)
  std::string name() const { return section + "." + key; }
};

template <class Acc>
Option opt_string(std::string sec, std::string key, std::string help, std::string legacy, bool active,
                  Acc acc) {
  Option o{std::move(sec), std::move(key), std::move(help), "", std::move(legacy), active, nullptr, nullptr};
  o.get = [acc](const RunConfig& c) { return quote(acc(c)); };
  o.set = [acc](RunConfig& c, const toml::node& n) { return get_string(n, acc(c)); };
  return o;
}

template <class Acc>
Option opt_bool(std::string sec, std::string key, std::string help, std::string legacy, bool active,
                Acc acc) {
  Option o{std::move(sec), std::move(key), std::move(help), "true | false", std::move(legacy), active, nullptr,
           nullptr};
  o.get = [acc](const RunConfig& c) { return fmt_bool(acc(c)); };
  o.set = [acc](RunConfig& c, const toml::node& n) { return get_bool(n, acc(c)); };
  return o;
}

template <class Acc>
Option opt_double(std::string sec, std::string key, std::string help, std::string legacy, bool active,
                  Acc acc) {
  Option o{std::move(sec), std::move(key), std::move(help), "", std::move(legacy), active, nullptr, nullptr};
  o.get = [acc](const RunConfig& c) { return fmt_double(acc(c)); };
  o.set = [acc](RunConfig& c, const toml::node& n) { return get_double(n, acc(c)); };
  return o;
}

template <class Acc>
Option opt_int(std::string sec, std::string key, std::string help, std::string legacy, bool active, Acc acc) {
  Option o{std::move(sec), std::move(key), std::move(help), "", std::move(legacy), active, nullptr, nullptr};
  o.get = [acc](const RunConfig& c) { return std::to_string(acc(c)); };
  o.set = [acc](RunConfig& c, const toml::node& n) { return get_int(n, acc(c)); };
  return o;
}

template <class E, class Acc>
Option opt_enum(std::string sec, std::string key, std::string help, std::string legacy, bool active,
                std::vector<E> values, Acc acc) {
  std::string allowed;
  for (std::size_t i = 0; i < values.size(); ++i) allowed += (i ? " | " : "") + std::string(to_string(values[i]));
  Option o{std::move(sec), std::move(key), std::move(help), allowed, std::move(legacy), active, nullptr, nullptr};
  o.get = [acc](const RunConfig& c) { return quote(to_string(acc(c))); };
  o.set = [acc, allowed](RunConfig& c, const toml::node& n) -> std::string {
    std::string s;
    if (!get_string(n, s).empty()) return "expected one of: " + allowed;
    E v{};
    if (!parse(s, v)) return "unknown value \"" + s + "\" (allowed: " + allowed + ")";
    acc(c) = v;
    return "";
  };
  return o;
}

template <class Acc>
Option opt_values(std::string sec, std::string key, std::string help, Acc acc) {
  Option o{std::move(sec), std::move(key), std::move(help), "", "", false, nullptr, nullptr};
  o.get = [acc](const RunConfig& c) { return fmt_double_list(acc(c).values); };
  o.set = [acc](RunConfig& c, const toml::node& n) { return get_value_list(n, acc(c)); };
  o.present = [acc](const RunConfig& c) { return !acc(c).empty(); };
  return o;
}

const std::vector<Option>& options() {
  static const std::vector<Option> table = [] {
    std::vector<Option> t;
    // ---- [run] ----
    t.push_back(opt_string("run", "title", "free text written into every output file", "", true,
                           [](auto& c) -> auto& { return c.run.title; }));
    t.push_back(opt_string("run", "output_dir", "directory for all output files (created if needed)", "", true,
                           [](auto& c) -> auto& { return c.run.output_dir; }));
    {
      Option o{"run", "output_formats",
               "files to write: table = results.txt (aligned columns), csv = results.csv,\n"
               "root = results.root (tree + plots), pdf = rc_plots.pdf (needs ROOT),\n"
               "legacy = test.out/test.top as the Fortran, legacy_high = <legacy_out_file>.high.\n"
               "Every run also writes run_info.toml (configuration + provenance).",
               "table | csv | root | pdf | legacy | legacy_high", "", true, nullptr, nullptr};
      o.get = [](const RunConfig& c) {
        return fmt_string_list(c.run.output_formats.empty() ? default_output_formats() : c.run.output_formats);
      };
      o.set = [](RunConfig& c, const toml::node& n) { return get_string_list(n, c.run.output_formats); };
      t.push_back(o);
    }
    t.push_back(opt_string("run", "data_dir",
                           "directory with the model tables (*.dat, *.ful, F2ALLM07.inp*);\n"
                           "\"\" = environment variable RCSLACPOL_DATA, else the current directory if it holds\n"
                           "the tables, else the data/ folder of the source tree or of the installation",
                           "", false, [](auto& c) -> auto& { return c.run.data_dir; }));
    t.push_back(opt_bool("run", "overwrite", "replace existing output files (otherwise the run stops)", "", false,
                         [](auto& c) -> auto& { return c.run.overwrite; }));
    t.push_back(opt_string("run", "legacy_out_file", "file name of the legacy main table", "FILENAME2", false,
                           [](auto& c) -> auto& { return c.run.legacy_out_file; }));
    t.push_back(opt_string("run", "legacy_top_file", "file name of the legacy cross-section table", "FILENAME3",
                           false, [](auto& c) -> auto& { return c.run.legacy_top_file; }));
    {
      Option o = opt_string("run", "plot_x_axis",
                            "abscissa of the plots in results.root / rc_plots.pdf;\n"
                            "auto = W if most points have W < 2 GeV (resonance region), else x",
                            "", false, [](auto& c) -> auto& { return c.run.plot_x_axis; });
      o.allowed = "auto | x | W";
      t.push_back(o);
    }
    // ---- [target] ----
    t.push_back(opt_enum<TargetMaterial>(
        "target", "material", "polarized target (NH3 = proton, ND3/LiD = deuteron, 3He, neutron)", "TARG", true,
        {TargetMaterial::NH3, TargetMaterial::ND3, TargetMaterial::LiD, TargetMaterial::He3,
         TargetMaterial::Neutron},
        [](auto& c) -> auto& { return c.target.material; }));
    t.push_back(opt_enum<Polarization>("target", "polarization", "direction of the target polarization",
                                       "POLTYPE", true,
                                       {Polarization::Longitudinal, Polarization::Transverse,
                                        Polarization::Arbitrary},
                                       [](auto& c) -> auto& { return c.target.polarization; }));
    t.push_back(opt_double("target", "spin_polar_deg", "polarization 'arbitrary': angle of the spin to the beam [deg]",
                           "TS_ALPHA", false, [](auto& c) -> auto& { return c.target.spin_polar_deg; }));
    t.push_back(opt_double("target", "spin_azimuth_deg", "polarization 'arbitrary': azimuth of the spin [deg]",
                           "TS_BETA", false, [](auto& c) -> auto& { return c.target.spin_azimuth_deg; }));
    t.push_back(opt_double("target", "fermi_momentum_GeV",
                           "Fermi momentum k_F of the nucleus, used by quasielastic_suppression = tsai, deforest and\n"
                           "van_orden (ND3, LiD, 3He); with k_F = 0, tsai and deforest suppress nothing.\n"
                           "The Fortran control file suggests 0.050 for ND3 and 0.170 for 3He (\"guesses\")", "PFERMI", false,
                           [](auto& c) -> auto& { return c.target.fermi_momentum_GeV; }));
    // ---- [geometry] ----
    t.push_back(opt_enum<Geometry>(
        "geometry", "model",
        "target + spectrometer material model giving the radiator thicknesses t_b, t_a;\n"
        "fixed = use t_before_X0, t_after_X0 below; none = no calculation at all (B43);\n"
        "RGC = CLAS12 RG-C NH3/ND3 target (RG-C extension, C++ only: keys period ... radiator_b below)",
        "EXPERIMENT", true,
        {Geometry::E80, Geometry::E130, Geometry::E142, Geometry::E143, Geometry::E154, Geometry::E155,
         Geometry::EG1a, Geometry::EG1b, Geometry::Fixed, Geometry::None, Geometry::RGC},
        [](auto& c) -> auto& { return c.geometry.model; }));
    t.push_back(opt_enum<VertexSampling>(
        "geometry", "vertex_sampling",
        "E143, E155, EG1a, EG1b: vertex at the target centre, 10 steps along z, raster disc,\n"
        "or z steps x raster (the radiated cross sections are averaged over the vertices);\n"
        "RGC: center (one vertex) or layers (Gauss-Legendre nodes per vertex slice, weighted)",
        "EXPERIMENT(6:6)", true,
        {VertexSampling::Center, VertexSampling::ZScan, VertexSampling::Raster, VertexSampling::ZScanRaster,
         VertexSampling::Layers},
        [](auto& c) -> auto& { return c.geometry.vertex_sampling; }));
    t.push_back(opt_double("geometry", "t_before_X0", "model 'fixed': radiator before the vertex [radiation lengths]",
                           "", false, [](auto& c) -> auto& { return c.geometry.t_before_X0; }));
    t.push_back(opt_double("geometry", "t_after_X0", "model 'fixed': radiator after the vertex [radiation lengths]",
                           "", false, [](auto& c) -> auto& { return c.geometry.t_after_X0; }));
    t.push_back(opt_double("geometry", "radiator_Z", "model 'fixed': Z of the radiator used in the external RC", "",
                           false, [](auto& c) -> auto& { return c.geometry.radiator_Z; }));
    // geometry RGC (include/rcslacpol/target/radiator_rgc.hpp): written to run_info.toml only for
    // RGC runs, so that the records of the legacy geometries are unchanged
    {
      auto rgc_only = [](Option o) {
        o.present = [](const RunConfig& c) { return c.geometry.model == Geometry::RGC; };
        return o;
      };
      Option period = opt_string("geometry", "period",
                                 "model 'RGC': run period (vz window of the DIS analysis, raster radius, bath\n"
                                 "position in vz)",
                                 "", false, [](auto& c) -> auto& { return c.geometry.period; });
      period.allowed = "summer22 | fall22 | spring23";
      t.push_back(rgc_only(period));
      t.push_back(rgc_only(opt_double("geometry", "packing_fraction",
                                      "model 'RGC': bath packing fraction PF of the DF note (l_A = PF L); required",
                                      "", false, [](auto& c) -> auto& { return c.geometry.packing_fraction; })));
      t.push_back(rgc_only(opt_bool("geometry", "shrink", "model 'RGC': cold (contracted) bath and cell lengths", "",
                                    false, [](auto& c) -> auto& { return c.geometry.shrink; })));
      t.push_back(rgc_only(opt_enum<RasterSampling>(
          "geometry", "raster_sampling",
          "model 'RGC': exit through the side wall for the mean distance R_eff of a uniform raster\n"
          "disk to the wall (as the Python chain), or for raster points x electron azimuths",
          "", false, {RasterSampling::MeanWallDistance, RasterSampling::UniformDisk},
          [](auto& c) -> auto& { return c.geometry.raster_sampling; })));
      t.push_back(rgc_only(opt_double("geometry", "raster_radius_cm",
                                      "model 'RGC': raster radius [cm]; < 0 = the period's (0.60 FTon, 0.85 FTout)", "",
                                      false, [](auto& c) -> auto& { return c.geometry.raster_radius_cm; })));
      {
        Option o{"geometry", "vz_window_cm",
                 "model 'RGC': window [vz_min, vz_max] of the reconstructed vertex [cm] for the\n"
                 "acceptance a(vz); [] = the period's DIS window",
                 "", "", false, nullptr, nullptr};
        o.get = [](const RunConfig& c) { return fmt_double_list(c.geometry.vz_window_cm); };
        o.set = [](RunConfig& c, const toml::node& n) -> std::string {
          const auto* a = n.as_array();
          if (!a) return "expected [vz_min, vz_max] or []";
          std::vector<double> v;
          for (const auto& el : *a) {
            double x = 0.0;
            if (!get_double(el, x).empty()) return "expected numbers [vz_min, vz_max]";
            v.push_back(x);
          }
          if (!v.empty() && v.size() != 2) return "expected two numbers [vz_min, vz_max]";
          c.geometry.vz_window_cm = v;
          return "";
        };
        t.push_back(rgc_only(o));
      }
      t.push_back(rgc_only(opt_double("geometry", "vz_resolution_cm",
                                      "model 'RGC': vertex resolution sigma_vz [cm] of a(vz); 0 = sharp window", "",
                                      false, [](auto& c) -> auto& { return c.geometry.vz_resolution_cm; })));
      t.push_back(rgc_only(opt_double("geometry", "slice_cm",
                                      "model 'RGC', vertex_sampling 'layers': the bead column is split into vertex\n"
                                      "slices of about this length [cm]",
                                      "", false, [](auto& c) -> auto& { return c.geometry.slice_cm; })));
      t.push_back(rgc_only(opt_int("geometry", "nodes_per_slice",
                                   "model 'RGC', vertex_sampling 'layers': Gauss-Legendre vertex nodes per slice", "",
                                   false, [](auto& c) -> auto& { return c.geometry.nodes_per_slice; })));
      t.push_back(rgc_only(opt_double("geometry", "side_wall_X0",
                                      "model 'RGC': side wall of the bath [radiation lengths] (placeholder: 0.2 mm PEEK)",
                                      "", false, [](auto& c) -> auto& { return c.geometry.side_wall_X0; })));
      t.push_back(rgc_only(opt_double("geometry", "extra_before_X0",
                                      "model 'RGC': material outside the bath, before the vertex [radiation lengths]",
                                      "", false, [](auto& c) -> auto& { return c.geometry.extra_before_X0; })));
      t.push_back(rgc_only(opt_double("geometry", "extra_after_X0",
                                      "model 'RGC': material outside the bath up to the tracking [radiation lengths]",
                                      "", false, [](auto& c) -> auto& { return c.geometry.extra_after_X0; })));
      t.push_back(rgc_only(opt_enum<RadiatorB>(
          "geometry", "radiator_b",
          "model 'RGC': thickness given to the external RC (one effective Z):\n"
          "per_material = sum b_i t_i / b(Z_eff) (DF note Eq. 14, the Python chain), z_eff = sum t_i",
          "", false, {RadiatorB::PerMaterial, RadiatorB::ZEff},
          [](auto& c) -> auto& { return c.geometry.radiator_b; })));
    }
    // ---- [radiative_correction] ----
    t.push_back(opt_enum<InternalMethod>(
        "radiative_correction", "internal",
        "internal RC: peaking approximation (Kukhto-Shumeiko Eq. 27) or exact (Eq. 14)", "INTPEAKING", true,
        {InternalMethod::Peaking, InternalMethod::Exact}, [](auto& c) -> auto& { return c.rc.internal; }));
    t.push_back(opt_enum<ExternalMethod>(
        "radiative_correction", "external",
        "external RC: peaking approximation or full integration (full is ~100x slower)", "EXTPEAKING", true,
        {ExternalMethod::Peaking, ExternalMethod::Full}, [](auto& c) -> auto& { return c.rc.external; }));
    t.push_back(opt_enum<ExternalCode>("radiative_correction", "external_code",
                                       "external-RC code: externnew.f (nominal) or the older extern.f",
                                       "IEXTERNAL", false, {ExternalCode::ExternNew, ExternalCode::Extern},
                                       [](auto& c) -> auto& { return c.rc.external_code; }));
    t.push_back(opt_bool("radiative_correction", "multi_soft_photons", "exponentiate multiple soft-photon emission",
                         "MULTISOFT", false, [](auto& c) -> auto& { return c.rc.multi_soft_photons; }));
    t.push_back(opt_bool("radiative_correction", "beam_depolarization",
                         "include the beam depolarization by bremsstrahlung in the external RC", "DEPOL (fixed)",
                         false, [](auto& c) -> auto& { return c.rc.beam_depolarization; }));
    t.push_back(opt_double("radiative_correction", "x_cut",
                           "radiative dilution f_rc: radiation from x' > x_cut counts as tail;\n"
                           "x_cut >= 1 skips f_rc (per-point value possible in the kinematics table)",
                           "XCUT (kinematics file)", false, [](auto& c) -> auto& { return c.rc.x_cut; }));
    // ---- [models] ----
    t.push_back(opt_enum<UnpolarizedModel>(
        "models", "unpolarized",
        "F1, F2: Christy-Bosted 2009 with the resonance R table, without it, or the 'dr' version", "SFchoice",
        true, {UnpolarizedModel::CB09, UnpolarizedModel::CB09_NoRTable, UnpolarizedModel::CB09_DR},
        [](auto& c) -> auto& { return c.models.unpolarized; }));
    t.push_back(opt_enum<UnpolarizedVariation>(
        "models", "unpolarized_variation", "systematic variation of F1/F2: F2 + its error, or R - its error",
        "SFchoice", false,
        {UnpolarizedVariation::Nominal, UnpolarizedVariation::F2Error, UnpolarizedVariation::RError},
        [](auto& c) -> auto& { return c.models.unpolarized_variation; }));
    t.push_back(opt_bool("models", "suppress_resonances", "suppress the resonance region in F1/F2", "NORES", false,
                         [](auto& c) -> auto& { return c.models.suppress_resonances; }));
    t.push_back(opt_enum<ResonanceAsymmetry>(
        "models", "resonance_asymmetry",
        "resonance A1/A2 from column 3 (nominal) or the alternative columns 1, 2 of resa*_fit_final.dat",
        "AsymChoice", false,
        {ResonanceAsymmetry::Nominal, ResonanceAsymmetry::A1Column2, ResonanceAsymmetry::A1Column1,
         ResonanceAsymmetry::A2Column2, ResonanceAsymmetry::A2Column1},
        [](auto& c) -> auto& { return c.models.resonance_asymmetry; }));
    {
      Option o = opt_string("models", "dis_A1", "DIS A1 fit (sek_me: Teama/Guler/Kuhn)", "IA1", true,
                            [](auto& c) -> auto& { return c.models.dis_A1; });
      o.allowed = "sek_me";
      t.push_back(o);
    }
    t.push_back(opt_enum<DisA1Variation>("models", "dis_A1_variation", "one-sigma variation of the DIS A1 fit",
                                         "IA1", false,
                                         {DisA1Variation::Nominal, DisA1Variation::PlusOneSigma,
                                          DisA1Variation::MinusOneSigma},
                                         [](auto& c) -> auto& { return c.models.dis_A1_variation; }));
    t.push_back(opt_enum<G2Model>(
        "models", "g2", "g2 (A2) in the DIS region", "IPOL", true,
        {G2Model::WandzuraWilczek, G2Model::WWPlusTwist3, G2Model::WWPlusTwist3Q2, G2Model::Zero,
         G2Model::A2Zero, G2Model::APerpZero, G2Model::SofferLimit},
        [](auto& c) -> auto& { return c.models.g2; }));
    t.push_back(opt_enum<QuasielasticSuppression>(
        "models", "quasielastic_suppression", "Pauli suppression of the quasi-elastic peak", "IPAULI", true,
        {QuasielasticSuppression::Stein, QuasielasticSuppression::Tsai, QuasielasticSuppression::DeForest,
         QuasielasticSuppression::VanOrden, QuasielasticSuppression::None},
        [](auto& c) -> auto& { return c.models.quasielastic_suppression; }));
    // ---- [systematics] ----
    t.push_back(opt_double("systematics", "radiator_scale", "factor on t_b and t_a (TARGNEG = 0.95, TARGPOS = 1.05)",
                           "TARGNEG/TARGPOS", false, [](auto& c) -> auto& { return c.systematics.radiator_scale; }));
    t.push_back(opt_double("systematics", "external_soft_cut_GeV", "soft cut Delta of the external RC [GeV]",
                           "DELTEST (0.05)", false,
                           [](auto& c) -> auto& { return c.systematics.external_soft_cut_GeV; }));
    t.push_back(opt_double("systematics", "external_Z", "> 0: Z used in the external RC instead of the geometry's",
                           "ZTEST (1)", false, [](auto& c) -> auto& { return c.systematics.external_Z; }));
    // ---- [numerics] ----
    t.push_back(opt_double("numerics", "integration_tolerance",
                           "relative accuracy of the internal-RC integrals (adaptive Simpson: inelastic and\n"
                           "elastic tails).  Original value 1e-4 (\"DO NOT CHANGE\").  Smaller values are slower\n"
                           "but more accurate.  The external-RC integrals have fixed tolerances",
                           "EPS", false, [](auto& c) -> auto& { return c.numerics.integration_tolerance; }));
    t.push_back(opt_double("numerics", "ode_first_step", "not used: kept for the legacy control-file format (the older external code\n"
                           "has a fixed first Runge-Kutta step of 0.01)", "H1", false,
                           [](auto& c) -> auto& { return c.numerics.ode_first_step; }));
    t.push_back(opt_double("numerics", "ode_min_step", "not used: kept for the legacy control-file format (fixed 1e-30)", "HMIN", false,
                           [](auto& c) -> auto& { return c.numerics.ode_min_step; }));
    // ---- [fixes] ----
    {
      Option o{"fixes", "enable",
               "corrections of defects of the original code to switch on (defect ids of the Translation guide:\n"
               "B02 B03 B18 B22 B23 B25 B26 B28 B32 B33 B38, or \"all\"); [] = original behaviour.\n"
               "RG-C extension (C++ only, not included in \"all\"): B55 = elastic limits of the external RC\n"
               "with the target nucleus mass.  On the command line: --fix=ID",
               "", "", false, nullptr, nullptr};
      o.get = [](const RunConfig& c) { return fmt_string_list(c.fixes); };
      o.set = [](RunConfig& c, const toml::node& n) { return get_string_list(n, c.fixes); };
      t.push_back(o);
    }
    // ---- [kinematics] ----
    {
      Option o = opt_string("kinematics", "file",
                            "kinematics table: columns named in the first '#' line, e.g.\n"
                            "  # E_GeV  Eprime_GeV  theta_deg  [x_cut]  [phi_deg]\n"
                            "or (E_GeV, x, Q2_GeV2), (E_GeV, W_GeV, Q2_GeV2), (E_GeV, theta_deg, x or W_GeV);\n"
                            "or a legacy fixed-column kine.dat",
                            "FILENAME1", true, [](auto& c) -> auto& { return c.kinematics.file; });
      o.present = [](const RunConfig& c) { return !c.kinematics.file.empty(); };
      t.push_back(o);
    }
    t.push_back(opt_enum<KinematicsFormat>("kinematics", "format",
                                           "auto = table if the file starts with '#', else legacy", "", false,
                                           {KinematicsFormat::Auto, KinematicsFormat::Table, KinematicsFormat::Legacy},
                                           [](auto& c) -> auto& { return c.kinematics.format; }));
    {
      Option o{"kinematics", "points",
               "instead of a file: list of [E_GeV, Eprime_GeV, theta_deg] or [E, E', theta, x_cut]", "", "", false,
               nullptr, nullptr};
      o.get = [](const RunConfig& c) {
        std::string s = "[";
        for (std::size_t i = 0; i < c.kinematics.points.size(); ++i) {
          const auto& p = c.kinematics.points[i];
          s += (i ? ", " : "") + std::string("[") + fmt_double(p.E_GeV) + ", " + fmt_double(p.Eprime_GeV) + ", " +
               fmt_double(p.theta_deg) + (p.x_cut >= 0 ? ", " + fmt_double(p.x_cut) : std::string()) + "]";
        }
        return s + "]";
      };
      o.set = [](RunConfig& c, const toml::node& n) -> std::string {
        const auto* a = n.as_array();
        if (!a) return "expected a list of [E, Eprime, theta] lists";
        c.kinematics.points.clear();
        for (const auto& el : *a) {
          const auto* p = el.as_array();
          if (!p || (p->size() != 3 && p->size() != 4)) return "each point must be [E, Eprime, theta(, x_cut)]";
          double v[4] = {0, 0, 0, -1};
          for (std::size_t i = 0; i < p->size(); ++i)
            if (!get_double((*p)[i], v[i]).empty()) return "point values must be numbers";
          c.kinematics.points.push_back({v[0], v[1], v[2], v[3]});
        }
        return "";
      };
      o.present = [](const RunConfig& c) { return !c.kinematics.points.empty(); };
      t.push_back(o);
    }
    t.push_back(opt_values("kinematics.grid", "beam_energy_GeV",
                           "instead of a file: grid of all combinations, e.g.\n"
                           "beam_energy_GeV = [5.7], theta_deg = [15.0, 20.0],\n"
                           "x = {from = 0.1, to = 0.9, step = 0.05}   (or Eprime_GeV, or W_GeV)",
                           [](auto& c) -> auto& { return c.kinematics.grid_beam_energy_GeV; }));
    t.push_back(opt_values("kinematics.grid", "theta_deg", "scattering angles [deg]",
                           [](auto& c) -> auto& { return c.kinematics.grid_theta_deg; }));
    t.push_back(opt_values("kinematics.grid", "Eprime_GeV", "scattered energies [GeV]",
                           [](auto& c) -> auto& { return c.kinematics.grid_Eprime_GeV; }));
    t.push_back(opt_values("kinematics.grid", "x", "Bjorken x values",
                           [](auto& c) -> auto& { return c.kinematics.grid_x; }));
    t.push_back(opt_values("kinematics.grid", "W_GeV", "invariant masses W [GeV]",
                           [](auto& c) -> auto& { return c.kinematics.grid_W_GeV; }));
    return t;
  }();
  return table;
}

const std::vector<std::string>& section_order() {
  static const std::vector<std::string> s = {"run",         "target",   "geometry", "radiative_correction",
                                             "models",      "systematics", "numerics", "fixes",
                                             "kinematics",  "kinematics.grid"};
  return s;
}

const Option* find_option(const std::string& section, const std::string& key) {
  for (const auto& o : options())
    if (o.section == section && o.key == key) return &o;
  return nullptr;
}

/// Edit distance, for "did you mean" suggestions.
std::size_t distance(const std::string& a, const std::string& b) {
  std::vector<std::size_t> prev(b.size() + 1), cur(b.size() + 1);
  for (std::size_t j = 0; j <= b.size(); ++j) prev[j] = j;
  for (std::size_t i = 1; i <= a.size(); ++i) {
    cur[0] = i;
    for (std::size_t j = 1; j <= b.size(); ++j)
      cur[j] = std::min({prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] == b[j - 1] ? 0u : 1u)});
    std::swap(prev, cur);
  }
  return prev[b.size()];
}

std::string suggestion(const std::string& name) {
  std::string best;
  std::size_t bd = 1000;
  for (const auto& o : options()) {
    const std::size_t d = distance(name, o.name());
    if (d < bd) {
      bd = d;
      best = o.name();
    }
  }
  return bd <= 4 ? " (did you mean '" + best + "'?)" : std::string();
}

/// Keys that were renamed after run files had been written: "section.old_key" -> new key.
/// They are still accepted, with a warning.
const Option* find_renamed(const std::string& section, const std::string& key, std::string& note) {
  static const std::vector<std::pair<std::string, std::string>> renamed = {
      {"numerics.ode_tolerance", "integration_tolerance"},  // 2026-12-11: it is also the QUADMO tolerance
  };
  for (const auto& [old_name, new_key] : renamed)
    if (old_name == section + "." + key) {
      note = "'" + old_name + "' is now called '" + section + "." + new_key + "' (old name accepted)";
      return find_option(section, new_key);
    }
  return nullptr;
}

/// Reads all keys of one section table into cfg; collects errors and warnings.
void read_section(const std::string& section, const toml::table& tbl, RunConfig& cfg,
                  std::vector<std::string>& errors, std::vector<std::string>& warnings) {
  for (const auto& [k, node] : tbl) {
    const std::string key(k.str());
    if (section == "kinematics" && key == "grid") {
      if (const auto* sub = node.as_table())
        read_section("kinematics.grid", *sub, cfg, errors, warnings);
      else
        errors.push_back("kinematics.grid must be a table" + line_of(node));
      continue;
    }
    const Option* o = find_option(section, key);
    std::string note;
    if (!o && (o = find_renamed(section, key, note))) warnings.push_back(note + line_of(node));
    if (!o) {
      errors.push_back("unknown key '" + section + "." + key + "'" + line_of(node) +
                       suggestion(section + "." + key));
      continue;
    }
    const std::string e = o->set(cfg, node);
    if (!e.empty()) errors.push_back(o->name() + ": " + e + line_of(node));
  }
}

void read_document(const toml::table& doc, RunConfig& cfg, std::vector<std::string>& errors,
                   std::vector<std::string>& warnings) {
  for (const auto& [k, node] : doc) {
    const std::string section(k.str());
    const auto& order = section_order();
    if (std::find(order.begin(), order.end(), section) == order.end() || section == "kinematics.grid") {
      std::string best;
      std::size_t bd = 1000;
      for (const auto& sname : order)
        if (distance(section, sname) < bd) bd = distance(section, sname), best = sname;
      errors.push_back("unknown section '" + section + "'" + line_of(node) +
                       (bd <= 3 ? " (did you mean '" + best + "'?)" : std::string()));
      continue;
    }
    const auto* tbl = node.as_table();
    if (!tbl) {
      errors.push_back("'" + section + "' must be a section [" + section + "]" + line_of(node));
      continue;
    }
    read_section(section, *tbl, cfg, errors, warnings);
  }
}

[[noreturn]] void fail(const std::string& what, const std::vector<std::string>& errors) {
  std::string msg = what;
  for (const auto& e : errors) msg += "\n  - " + e;
  throw ConfigError(msg);
}

}  // namespace

std::vector<std::string> default_output_formats() {
#ifdef RCSLACPOL_HAS_ROOT
  return {"table", "root"};
#else
  return {"table"};
#endif
}

void apply_overrides(RunConfig& cfg, const std::vector<std::string>& overrides) {
  std::vector<std::string> errors;
  for (const auto& ov : overrides) {
    const auto eq = ov.find('=');
    const auto dot = ov.rfind('.', eq);
    if (eq == std::string::npos || dot == std::string::npos || dot == 0) {
      errors.push_back("override '" + ov + "' is not of the form section.key=value");
      continue;
    }
    const std::string section = ov.substr(0, dot), key = ov.substr(dot + 1, eq - dot - 1);
    const std::string value = ov.substr(eq + 1);
    const Option* o = find_option(section, key);
    std::string note;
    if (!o) o = find_renamed(section, key, note);  // old names also accepted on the command line
    if (!o) {
      errors.push_back("override: unknown key '" + section + "." + key + "'" + suggestion(section + "." + key));
      continue;
    }
    // The value in TOML syntax; a bare word that is not valid TOML is taken as a string.
    toml::table doc;
    try {
      doc = toml::parse("v = " + value);
    } catch (const toml::parse_error&) {
      doc = toml::parse("v = " + quote(value));
    }
    const std::string e = o->set(cfg, *doc.get("v"));
    if (!e.empty()) errors.push_back("override " + o->name() + ": " + e);
  }
  if (!errors.empty()) fail("invalid override(s):", errors);
}

RunConfig read_run_file(const std::string& path, const std::vector<std::string>& overrides,
                        std::vector<std::string>& warnings) {
  RunConfig cfg;
  toml::table doc;
  try {
    doc = toml::parse_file(path);
  } catch (const toml::parse_error& e) {
    std::ostringstream m;
    m << path << ":" << e.source().begin.line << ":" << e.source().begin.column << ": " << e.description();
    throw ConfigError(m.str());
  }
  std::vector<std::string> errors;
  read_document(doc, cfg, errors, warnings);
  if (!errors.empty()) fail(path + ": invalid run file:", errors);
  apply_overrides(cfg, overrides);
  const auto verr = validate(cfg, warnings);
  if (!verr.empty()) fail(path + ": inconsistent settings:", verr);
  return cfg;
}

std::string to_toml(const RunConfig& cfg) {
  std::string s;
  for (const auto& sec : section_order()) {
    std::string body;
    for (const auto& o : options()) {
      if (o.section != sec) continue;
      if (o.present && !o.present(cfg)) continue;
      body += o.key + " = " + o.get(cfg) + "\n";
    }
    if (body.empty()) continue;
    s += "\n[" + sec + "]\n" + body;
  }
  return s;
}

std::string make_template() {
  RunConfig def;  // all defaults
  def.kinematics.file = "kinematics.dat";
  std::string s =
      "# RCSLACPOL run file (TOML format).\n"
      "#   [section]         starts a group of settings\n"
      "#   key = value       text in \"quotes\", numbers like 0.99 or 1e-4, true/false,\n"
      "#                     lists in [ ... ];  everything after '#' is a comment.\n"
      "# Active lines are the settings most runs need.  Lines '# key = value' show the\n"
      "# other settings at their default value: remove the '#' to change one.\n"
      "# Each setting is described above it; [legacy: X] = name in the old control file.\n"
      "# Run with:  rcslacpol_cpp this_file.toml   (--set section.key=value overrides a setting)\n";
  for (const auto& sec : section_order()) {
    s += "\n[" + sec + "]\n";
    bool first = true;
    for (const auto& o : options()) {
      if (o.section != sec) continue;
      if (!first) s += "\n";
      first = false;
      std::istringstream help(o.help);
      std::string line;
      while (std::getline(help, line)) s += "# " + line + "\n";
      if (!o.allowed.empty() && o.allowed != "true | false") s += "#   allowed: " + o.allowed + "\n";
      if (!o.legacy.empty()) s += "#   [legacy: " + o.legacy + "]\n";
      std::string value = o.get(def);
      if (sec == "kinematics.grid") value = "[]";
      if (o.section == "kinematics" && o.key == "points") value = "[[5.7, 2.0, 15.0], [5.7, 2.5, 15.0]]";
      if (o.section == "geometry" && o.key == "model") value = "\"EG1b\"";
      s += (o.active ? "" : "# ") + o.key + " = " + value + "\n";
    }
  }
  return s;
}

}  // namespace rcslacpol::config
