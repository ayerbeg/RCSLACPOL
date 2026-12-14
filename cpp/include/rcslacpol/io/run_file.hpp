/*
 * run_file.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file run_file.hpp
 * @brief TOML run files: reading (with validation), writing, overrides and the template.
 *
 * A run file is a TOML document (https://toml.io): `[section]` headers, `key = value`
 * lines, `#` comments.  The sections and keys are defined once, in the option table of
 * run_file.cpp; `rcslacpol_cpp --template` prints all of them with their defaults,
 * allowed values and legacy (Fortran control-file) names.
 *
 * Unknown sections or keys are errors (with a "did you mean" suggestion), so a typo can
 * never be silently ignored.  Relative paths are relative to the current directory.
 */
#pragma once
#include <stdexcept>
#include <string>
#include <vector>

#include "rcslacpol/io/run_config.hpp"

namespace rcslacpol::config {

/// Error in a run file or an override; what() lists every problem found.
class ConfigError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

/// Reads and validates a TOML run file; `overrides` ("section.key=value") are applied
/// after the file.  Throws ConfigError.  Warnings are appended to `warnings`.
RunConfig read_run_file(const std::string& path, const std::vector<std::string>& overrides,
                        std::vector<std::string>& warnings);

/// Applies "section.key=value" overrides (value in TOML syntax; a bare word is taken as
/// a string, e.g. models.g2=zero).  Throws ConfigError.
void apply_overrides(RunConfig& cfg, const std::vector<std::string>& overrides);

/// The configuration as a complete TOML run file (every key with its current value).
/// Reading the result back gives the same configuration.
std::string to_toml(const RunConfig& cfg);

/// A commented template listing every option (default value, allowed values, legacy name).
/// The essential keys are active; the others are commented out at their default.
std::string make_template();

/// Output formats used when run.output_formats is empty (table, plus root if available).
std::vector<std::string> default_output_formats();

}  // namespace rcslacpol::config
