/**
 * @file program.hpp
 * @brief The RCSLACPOL program: read the run description, compute every kinematic point,
 *        write the requested outputs.
 *
 * Input: a TOML run file (*.toml, see io/run_file.hpp and `rcslacpol_cpp --template`)
 * or a legacy Fortran control file (io/legacy_control_file.hpp).  With a legacy
 * control file the outputs test.out/test.top are byte-identical to the 2012 Fortran.
 */
#pragma once
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "driver/engine.hpp"
#include "io/writers.hpp"

namespace rcslacpol::driver {

/// Creates the ROOT writer (results.root and/or rc_plots.pdf); supplied by the executable
/// when it is built with ROOT, empty otherwise.
using RootWriterFactory = std::function<std::unique_ptr<output::ResultWriter>(bool tree, bool pdf)>;

struct Options {
  std::string input_file = "rcslacpol.file";
  bool high_precision = false;            ///< legacy: second argument "high"
  bool overwrite = false;                 ///< --force: replace existing output files
  std::vector<std::string> fixes;         ///< --fix=ID (added to the run file's list)
  std::vector<std::string> overrides;     ///< --set section.key=value (TOML run files only)
  RootWriterFactory root_writer_factory;  ///< null = built without ROOT
  ModelFactory model_factory;             ///< structure-function model; null = the 2012 model set
};

/// Runs the program; returns 0 on success, 1 for an input/output error (message printed).
int run(const Options& opt);

/// The command line of rcslacpol_cpp (see --help): parses argv into a copy of `opt`
/// (whose factories the caller has set) and runs, converts, prints the template or the
/// configuration.  Returns the exit code (0 success, 1 input/output error, 2 usage error).
int command_line(int argc, char** argv, Options opt);

/// Program version and build information (one line).
std::string version_string();

}  // namespace rcslacpol::driver
