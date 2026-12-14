/*
 * legacy_control_file.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (input part) (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file legacy_control_file.hpp
 * @brief Reader of the Fortran RCSLACPOL control file (rcslacpol.file).
 *
 * Reproduces the Fortran READ statements of rcslacpol.f exactly (fixed record positions,
 * A3/A4/A6/I2/D5.3 edit descriptors, list-directed logicals, records skipped by count):
 *
 *   1-2   INTPEAKING, EXTPEAKING (list-directed LOGICAL)
 *   3     TARG (1X,A3)        4  PFERMI (1X,D5.3)      5  POLTYPE (1X,A4)
 *   6     EXPERIMENT (1X,A6)  7-12 IFFMOD, IPOL, IPOLRES, IPAULI, IA1, IEXTERNAL (1X,I2)
 *   13    AsymChoice (1X,I2) + 9 comment records;  23  SFchoice (1X,I2) + 6 comment records
 *   30-32 kinematics, output and top-output file names (A40, first column skipped)
 *   33    comment;  34-42 NMC, NORES, BODEK1, ERROR, TARGNEG, TARGPOS, DELTEST, ZTEST,
 *         MULTISOFT (list-directed LOGICAL);  43-44 (ARBI only) TS_ALPHA, TS_BETA [deg]
 *
 * The result is a RunConfig with `legacy.from_control_file = true`: the engine then uses
 * the raw codes, so the Fortran is reproduced even for invalid codes.  Settings that have
 * no valid modern equivalent, or no effect, are reported in `warnings` (defect B47).
 */
#pragma once
#include <string>
#include <vector>

#include "rcslacpol/io/run_config.hpp"

namespace rcslacpol::config {

/// Reads a legacy control file.  `high_precision` selects the "high" output (legacy_high)
/// instead of test.out/test.top, as the second command-line argument of the Fortran.
/// Throws std::runtime_error if the file cannot be read.
RunConfig read_legacy_control_file(const std::string& path, bool high_precision,
                                   std::vector<std::string>& warnings);

/// True if the file looks like a TOML run file (extension .toml).
bool is_toml_file(const std::string& path);

}  // namespace rcslacpol::config
