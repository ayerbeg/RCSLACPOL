/*
 * main.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file main.cpp
 * @brief Command-line entry point of the C++ RCSLACPOL (rcslacpol_cpp --help).
 *
 * The command line itself is handled by driver::command_line() (src/driver/program.cpp).
 * This file only supplies what the library cannot know: the ROOT writer, when the
 * executable is built with ROOT.  A custom executable with its own structure-function
 * model looks the same, with opt.model_factory set (the Developer manual).
 */
#include "rcslacpol/driver/program.hpp"
#ifdef RCSLACPOL_HAS_ROOT
#include "rcslacpol/io/root_writer.hpp"
#endif

int main(int argc, char** argv) {
  using namespace rcslacpol;
  driver::Options opt;
#ifdef RCSLACPOL_HAS_ROOT
  opt.root_writer_factory = [](bool tree, bool pdf) { return output::make_root_writer(tree, pdf); };
#endif
  return driver::command_line(argc, argv, opt);
}
