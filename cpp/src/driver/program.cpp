/*
 * program.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file program.cpp
 * @brief PROGRAM RCSLACPOL (rcslacpol.f) reorganised: configuration -> engine -> writers.
 *
 * Deliberate deviations from the Fortran (I/O only, documented in the defect list of the Translation guide):
 *  - B24: for deuteron targets the Fortran result lines end up in a stray fort.10
 *    (Yoni.f closes unit 10); here everything goes to the requested output file.
 *  - B14: in high-precision mode the Fortran writes its date header to an unopened
 *    unit 10 (fort.10, with the date truncated by A8); not reproduced.
 *  - More than 499 kinematic points would overwrite the PRINPLOT scratch slot 500 and
 *    then memory beyond the arrays (B45); here the run stops with an error instead.
 *  - The model tables are checked before the first point (the Fortran stops when it
 *    first needs a missing table, possibly after a long time).
 * Every run also writes run_info.toml (resolved configuration + provenance).
 */
#include "rcslacpol/driver/program.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include "rcslacpol/io/legacy_control_file.hpp"
#include "rcslacpol/io/run_file.hpp"
#include "rcslacpol/driver/engine.hpp"
#include "rcslacpol/io/run_config.hpp"
#include "rcslacpol/io/fortran_format.hpp"
#include "rcslacpol/io/kinematics.hpp"

namespace rcslacpol::driver {

namespace {

void usage() {
  std::printf(
      "Usage:\n"
      "  rcslacpol_cpp RUN.toml [--set section.key=value ...] [--fix=ID ...] [--force]\n"
      "      run the radiative corrections described by a TOML run file\n"
      "  rcslacpol_cpp CONTROL.file [high] [--fix=ID ...] [--model-set=2021] [--force]\n"
      "      run with a legacy Fortran control file (test.out/test.top as the Fortran)\n"
      "  rcslacpol_cpp --template [FILE]\n"
      "      write a commented run-file template with every option (default: stdout)\n"
      "  rcslacpol_cpp --convert CONTROL.file [FILE]\n"
      "      translate a legacy control file into a TOML run file (default: stdout)\n"
      "  rcslacpol_cpp --print-config RUN.toml [--set ...]\n"
      "      print the complete configuration, defaults included\n"
      "  rcslacpol_cpp --version | --help\n"
      "Options:\n"
      "  --set section.key=value  override one setting, e.g. --set models.g2=zero\n"
      "  --fix=ID                 enable the correction of defect ID (Translation guide; \"all\" = every one)\n"
      "  --force                  replace existing output files\n"
      "  --model-set=2012|2021    structure-function model set (default 2012; also models.model_set)\n"
      "Model tables are read from run.data_dir, else $RCSLACPOL_DATA, else the current directory if it\n"
      "holds them, else the data/ folder of the source tree, else the installed data/ folder.\n");
}

/// Writes text to FILE, or stdout if FILE is empty; refuses to replace an existing file.
int emit(const std::string& text, const std::string& file) {
  if (file.empty()) {
    std::fputs(text.c_str(), stdout);
    return 0;
  }
  if (std::ifstream(file).good()) {
    std::fprintf(stderr, "rcslacpol_cpp: %s exists, not replaced\n", file.c_str());
    return 1;
  }
  std::ofstream(file) << text;
  std::fprintf(stderr, "rcslacpol_cpp: wrote %s\n", file.c_str());
  return 0;
}


std::string now_string() {
  const std::time_t t = std::time(nullptr);
  char buffer[64];
  std::strftime(buffer, sizeof buffer, "%Y-%m-%d %H:%M:%S", std::localtime(&t));
  return buffer;
}

/// Directory of the model tables when neither run.data_dir nor $RCSLACPOL_DATA is set: the
/// working directory if it holds the tables (as the original program), else the data/ folder
/// of the source tree, else the installed copy (both paths compiled in by CMake).  A
/// directory "holds the tables" if it contains F2ALLM07.inp1.
std::string default_data_dir() {
  if (std::ifstream("F2ALLM07.inp1").good()) return ".";
#ifdef RCSLACPOL_SOURCE_DATA_DIR
  if (std::ifstream(output::join_path(RCSLACPOL_SOURCE_DATA_DIR, "F2ALLM07.inp1")).good()) return RCSLACPOL_SOURCE_DATA_DIR;
#endif
#ifdef RCSLACPOL_INSTALL_DATA_DIR
  if (std::ifstream(output::join_path(RCSLACPOL_INSTALL_DATA_DIR, "F2ALLM07.inp1")).good()) return RCSLACPOL_INSTALL_DATA_DIR;
#endif
  return ".";
}

/// Model tables needed by the 2012 structure-function layer for this target.
std::vector<std::string> required_tables(const std::string& targ) {
  std::vector<std::string> t = {"F2ALLM07.inp1",        "F2ALLM07.inp2",        "resaR_fit_final.dat",
                                "resa1p_fit_final.dat", "resa1n_fit_final.dat", "resa2p_fit_final.dat",
                                "resa2n_fit_final.dat", "disa1p_fit_param.dat", "disa1p_fit_error.dat",
                                "disa1n_fit_param.dat", "disa1n_fit_error.dat"};
  if (targ == "ND3" || targ == "LID")  // deuteron: smearing tables of Yoni.f
    for (const char* f : {"f00.ful", "f11.ful", "f12.ful", "f21.ful", "f22.ful", "f90.ful", "f99.ful", "yelas.dat"})
      t.push_back(f);
  return t;
}

void check_tables(const std::string& dir, const std::string& targ) {
  std::string missing;
  for (const auto& f : required_tables(targ))
    if (!std::ifstream(output::join_path(dir, f)).good()) missing += " " + f;
  if (!missing.empty())
    throw std::runtime_error("model tables not found in data_dir '" + dir + "':" + missing +
                             "\n  (set run.data_dir in the run file or the environment variable RCSLACPOL_DATA)");
}

/// run_info.toml: provenance as comments + the complete configuration (re-runnable).
void write_run_info(const std::string& path, const output::RunInfo& info, const std::vector<std::string>& warnings,
                    const std::string& extra) {
  std::ofstream o(path, std::ios::trunc);
  if (!o) throw std::runtime_error("could not write " + path);
  o << "# RCSLACPOL run record.  The settings below reproduce this run:\n"
    << "#   rcslacpol_cpp run_info.toml     (set run.output_dir or run.overwrite first)\n"
    << "# program : " << info.version << "\n"
    << "# started : " << info.started << "\n"
    << "# tables  : " << info.data_dir_used << "\n"
    << extra;
  for (const auto& w : warnings) o << "# warning : " << w << "\n";
  o << info.config_toml;
}

}  // namespace

std::string version_string() {
  std::string v = "rcslacpol_cpp 0.2 (C++ translation of RCSLACPOL, 2012 configuration)";
#ifdef __VERSION__
  v += ", compiler " + std::string(__VERSION__);
#endif
  v += ", built " + std::string(__DATE__);
  return v;
}

int run(const Options& opt) {
  // ---- configuration ----
  std::vector<std::string> warnings;
  config::RunConfig cfg;
  const bool toml_input = config::is_toml_file(opt.input_file);
  try {
    if (toml_input) {
      std::vector<std::string> overrides = opt.overrides;
      if (!opt.model_set.empty()) overrides.push_back("models.model_set=" + opt.model_set);
      cfg = config::read_run_file(opt.input_file, overrides, warnings);
    } else {
      if (!opt.overrides.empty())
        throw std::runtime_error("--set needs a TOML run file (convert with --convert " + opt.input_file + ")");
      cfg = config::read_legacy_control_file(opt.input_file, opt.high_precision, warnings);
      if (!opt.model_set.empty()) {  // the control file has no such field: codes are used verbatim
        if (!config::parse(opt.model_set, cfg.models.model_set))
          throw std::runtime_error("--model-set: allowed 2012 or 2021");
        if (cfg.models.model_set == config::ModelSet::Y2021)
          warnings.push_back("--model-set=2021: the 2021 model set (newSFs.f 1/19/2026, S. Kuhn); "
                             "validation pending");
      }
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "\n  = = = = =   E R R O R   = = = =\n\n  %s\n\n", e.what());
    return 1;
  }
  for (const auto& f : opt.fixes) cfg.fixes.push_back(f);
  if (opt.overwrite) cfg.run.overwrite = true;
  if (cfg.run.output_formats.empty()) cfg.run.output_formats = config::default_output_formats();

  std::printf(" --- RCSLACPOL: input %s (%s) ---\n", opt.input_file.c_str(),
              toml_input ? "TOML run file" : "legacy control file");
  for (const auto& w : warnings) std::printf(" WARNING: %s\n", w.c_str());

  std::string data_dir = cfg.run.data_dir;
  if (data_dir.empty()) {
    const char* env = std::getenv("RCSLACPOL_DATA");
    data_dir = env ? env : default_data_dir();
  }

  // ---- kinematics, tables, output directory: all checked before the first point ----
  std::vector<kinematics::KinematicPoint> points;
  std::vector<std::unique_ptr<output::ResultWriter>> writers;
  output::RunInfo info;
  try {
    const bool arbitrary_spin = cfg.legacy.from_control_file ? cfg.legacy.poltype == "ARBI"
                                                   : cfg.target.polarization == config::Polarization::Arbitrary;
    points = kinematics::load(cfg.kinematics, cfg.rc.x_cut, arbitrary_spin);
    if (points.size() >= 500) throw std::runtime_error("at most 499 kinematic points per run (B45)");
    const std::string targ = cfg.legacy.from_control_file ? cfg.legacy.targ
                                                          : config::legacy_target_code(cfg.target.material);
    check_tables(data_dir, targ);
    if (!cfg.run.output_dir.empty() && cfg.run.output_dir != ".")
      std::filesystem::create_directories(cfg.run.output_dir);

    info.title = cfg.run.title;
    info.output_dir = cfg.run.output_dir;
    info.overwrite = cfg.run.overwrite;
    info.config_toml = config::to_toml(cfg);
    info.version = version_string();
    info.started = now_string();
    info.data_dir_used = data_dir;
    info.internal_peaking = cfg.rc.internal == config::InternalMethod::Peaking;
    info.external_peaking = cfg.rc.external == config::ExternalMethod::Peaking;
    info.legacy_target = targ;
    info.legacy_poltype = cfg.legacy.from_control_file ? cfg.legacy.poltype
                                                       : config::legacy_poltype(cfg.target.polarization);
    info.legacy_out_file = cfg.run.legacy_out_file;
    info.legacy_top_file = cfg.run.legacy_top_file;
    info.plot_x_axis = cfg.run.plot_x_axis;

    bool want_tree = false, want_pdf = false;
    for (const auto& f : cfg.run.output_formats) {
      if (f == "legacy") writers.push_back(output::make_legacy_writer(false));
      if (f == "legacy_high") writers.push_back(output::make_legacy_writer(true));
      if (f == "table") writers.push_back(output::make_table_writer());
      if (f == "csv") writers.push_back(output::make_csv_writer());
      if (f == "root") want_tree = true;
      if (f == "pdf") want_pdf = true;
    }
    if (want_tree || want_pdf) {
      if (!opt.root_writer_factory)
        throw std::runtime_error("output formats root/pdf need ROOT, but this executable was built without it");
      writers.push_back(opt.root_writer_factory(want_tree, want_pdf));
    }
    for (auto& w : writers) w->begin(info);
    write_run_info(output::join_path(cfg.run.output_dir, "run_info.toml"), info, warnings, "");
  } catch (const std::exception& e) {
    std::fprintf(stderr, "\n  = = = = =   E R R O R   = = = =\n\n  %s\n\n", e.what());
    return 1;
  }

  // ---- the calculation ----
  Engine engine(cfg, data_dir, opt.model_factory);
  if (!engine.has_target_integration())
    std::printf(" WARNING: EXPERIMENT '%s' has no target integration: no RC is computed"
                " (Fortran behaviour reproduced, results are 0/NaN)\n",
                engine.experiment().c_str());
  const auto t_start = std::chrono::steady_clock::now();
  const bool legacy_console = cfg.legacy.from_control_file;
  if (!legacy_console)
    std::printf(" %5s %8s %8s %8s %8s %10s %10s %8s %10s %8s\n", "point", "E", "theta", "x", "Q2", "delta_u",
                "delta_p", "f_rc", "A_rc_add", "time[s]");
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto t_point = std::chrono::steady_clock::now();
    const output::PointResult result = engine.compute(points[i]);
    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_point).count();
    if (legacy_console) {  // FORMAT 11 on the console, as the Fortran
      const auto& legacy = result.legacy;
      using io::fmt_F;
      std::printf("%s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s\n", fmt_F(legacy.x, 6, 3).c_str(),
                  fmt_F(legacy.Q2, 6, 2).c_str(), fmt_F(legacy.theta_deg, 7, 3).c_str(), fmt_F(legacy.A0, 7, 4).c_str(),
                  fmt_F(legacy.ARAD_I, 8, 4).c_str(), fmt_F(legacy.RAT1_I, 8, 3).c_str(), fmt_F(legacy.ADIFF_I, 7, 3).c_str(),
                  fmt_F(legacy.DELTA_I, 8, 2).c_str(), fmt_F(legacy.DELTP_I, 9, 2).c_str(), fmt_F(legacy.ARAD_E, 8, 4).c_str(),
                  fmt_F(legacy.RAT1_E, 8, 3).c_str(), fmt_F(legacy.ADIFF_E, 8, 3).c_str(), fmt_F(legacy.FRC_E, 7, 3).c_str(),
                  fmt_F(legacy.ARC_E, 9, 3).c_str(), fmt_F(legacy.DELTA_E, 8, 2).c_str(), fmt_F(legacy.DELTP_E, 9, 2).c_str());
    } else {
      std::printf(" %5d %8.3f %8.3f %8.4f %8.4f %10.5f %10.5f %8.5f %10.6f %8.2f   (%zu/%zu)\n", result.point, result.E_GeV,
                  result.theta_deg, result.x, result.Q2_GeV2, result.delta_unpol, result.delta_pol, result.f_rc, result.A_rc_additive, dt, i + 1,
                  points.size());
    }
    std::fflush(stdout);
    for (auto& w : writers) w->write(result);
  }
  for (auto& w : writers) w->end();
  const double total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
  char extra[160];
  std::snprintf(extra, sizeof extra, "# finished: %s, %zu points, %.1f s\n", now_string().c_str(), points.size(),
                total);
  write_run_info(output::join_path(cfg.run.output_dir, "run_info.toml"), info, warnings, extra);
  std::printf(" --- done: %zu points in %.1f s; files:", points.size(), total);
  for (auto& w : writers)
    for (const auto& f : w->files()) std::printf(" %s", f.c_str());
  std::printf(" %s\n", output::join_path(cfg.run.output_dir, "run_info.toml").c_str());
  return 0;
}


// ---------------------------------------------------------------------------------------
// Command line (formerly main.cpp)
// ---------------------------------------------------------------------------------------

int command_line(int argc, char** argv, Options opt) {
  std::vector<std::string> pos;
  std::string mode = "run";
  for (int k = 1; k < argc; ++k) {
    const std::string a = argv[k];
    if (a == "--help" || a == "-h") {
      usage();
      return 0;
    } else if (a == "--version") {
      std::printf("%s\n", version_string().c_str());
      return 0;
    } else if (a == "--template" || a == "--convert" || a == "--print-config") {
      mode = a.substr(2);
    } else if (a == "--force") {
      opt.overwrite = true;
    } else if (a.rfind("--fix=", 0) == 0) {
      opt.fixes.push_back(a.substr(6));
    } else if (a.rfind("--model-set=", 0) == 0) {
      opt.model_set = a.substr(12);
    } else if (a == "--set" && k + 1 < argc) {
      opt.overrides.push_back(argv[++k]);
    } else if (a.rfind("--set=", 0) == 0) {
      opt.overrides.push_back(a.substr(6));
    } else if (a.rfind("--", 0) == 0) {
      std::fprintf(stderr, "rcslacpol_cpp: unknown option %s (see --help)\n", a.c_str());
      return 2;
    } else {
      pos.push_back(a);
    }
  }
  try {
    if (mode == "template") return emit(config::make_template(), pos.empty() ? "" : pos[0]);
    if (mode == "convert") {
      if (pos.empty()) {
        usage();
        return 2;
      }
      std::vector<std::string> warnings;
      config::RunConfig cfg = config::read_legacy_control_file(pos[0], false, warnings);
      std::string text = "# Converted from the legacy control file " + pos[0] + " by rcslacpol_cpp --convert\n";
      for (const auto& w : warnings) {
        text += "# WARNING: " + w + "\n";
        std::fprintf(stderr, "WARNING: %s\n", w.c_str());
      }
      text += "# The kinematics file keeps its legacy fixed-column format (format = \"legacy\").\n";
      return emit(text + config::to_toml(cfg), pos.size() > 1 ? pos[1] : "");
    }
    if (mode == "print-config") {
      if (pos.empty()) {
        usage();
        return 2;
      }
      std::vector<std::string> warnings;
      const config::RunConfig cfg = config::read_run_file(pos[0], opt.overrides, warnings);
      for (const auto& w : warnings) std::fprintf(stderr, "WARNING: %s\n", w.c_str());
      std::fputs(config::to_toml(cfg).c_str(), stdout);
      return 0;
    }
    // run
    if (!pos.empty() && pos[0].find_first_not_of(' ') != std::string::npos) opt.input_file = pos[0];
    if (pos.size() > 1) opt.high_precision = (pos[1] == "high");
    return run(opt);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "rcslacpol_cpp: %s\n", e.what());
    return 2;
  }
}

}  // namespace rcslacpol::driver
