/*
 * writers.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (output part) (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file writers.hpp
 * @brief Output writers: legacy (test.out/test.top, byte-compatible with the Fortran),
 *        aligned text table, CSV, and the run record run_info.toml.  The ROOT writer
 *        (tree + plots, optional PDF) is in include/rcslacpol/io/root_writer.hpp (built only with ROOT).
 *
 * Every writer receives the same PointResult records; adding a format means adding a
 * ResultWriter subclass.
 */
#pragma once
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "rcslacpol/io/point_result.hpp"

namespace rcslacpol::output {

/// Information about the run available to every writer.
struct RunInfo {
  std::string title;
  std::string output_dir;
  bool overwrite = false;
  std::string config_toml;  ///< resolved configuration (TOML text)
  std::string version;      ///< program version + build information
  std::string started;      ///< date/time of the start of the run
  std::string data_dir_used; ///< directory the model tables were read from (after the search)
  // for the legacy footer
  bool internal_peaking = true, external_peaking = true;
  std::string legacy_target, legacy_poltype;  ///< "NH3"..., "LONG"...
  std::string legacy_out_file = "test.out", legacy_top_file = "test.top";
  std::string plot_x_axis = "auto";
};

class ResultWriter {
 public:
  virtual ~ResultWriter() = default;
  virtual void begin(const RunInfo& info) = 0;
  virtual void write(const PointResult& r) = 0;
  virtual void end() = 0;
  /// Files produced (for the summary printed at the end).
  virtual std::vector<std::string> files() const = 0;
};

/// test.out + test.top (Fortran FORMAT 4/5/11/12 and footer), or with `high` the brief
/// <legacy_out_file>.high (FORMAT 15).
std::unique_ptr<ResultWriter> make_legacy_writer(bool high);
/// results.txt: aligned columns, '#' header with the column descriptions and units.
std::unique_ptr<ResultWriter> make_table_writer();
/// results.csv: one header row of column names, no comments.
std::unique_ptr<ResultWriter> make_csv_writer();

/// Opens `path` for writing; refuses an existing file unless `overwrite` (throws).
std::unique_ptr<std::ofstream> open_output(const std::string& path, bool overwrite);
/// Joins directory and file name.
std::string join_path(const std::string& dir, const std::string& file);

}  // namespace rcslacpol::output
