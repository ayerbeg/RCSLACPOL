/*
 * custom_A1_model.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file custom_A1_model.cpp
 * @brief Example 7 (Developer manual, "Adding a model"): rcslacpol_cpp with a
 *        different DIS A1 for the proton, everything else from the 2021 model set (the default).
 *
 * The A1 used here, A1p = x^0.7, is an illustration of the mechanism, not a fit.
 * Build: see CMakeLists.txt in this directory.  Run exactly like rcslacpol_cpp.
 */
#include <cmath>
#include <memory>
#include <string>

#include "rcslacpol/driver/program.hpp"
#include "rcslacpol/models/sf2021.hpp"
#ifdef RCSLACPOL_HAS_ROOT
#include "rcslacpol/io/root_writer.hpp"
#endif

namespace {

using rcslacpol::models::StructureFunctions2021;

/// The 2021 model set with a user-defined DIS A1 of the proton.
class MyA1Model : public StructureFunctions2021 {
 public:
  using StructureFunctions2021::StructureFunctions2021;  // same constructor (Context&, data_dir)

  /// Called wherever the code needs the DIS A1 (W > 2 GeV, or Q2 > 10 GeV^2).
  void dis_A1(double x, double Q2, char target, double& sigma_n_over_p, double& A1) override {
    // the fit of the model set first: it also sets sigma_n/sigma_p and handles n, d, 3He
    StructureFunctions2021::dis_A1(x, Q2, target, sigma_n_over_p, A1);
    if (target == 'P') A1 = std::pow(x, 0.7);  // the new proton A1
  }
};

}  // namespace

int main(int argc, char** argv) {
  using namespace rcslacpol;
  driver::Options opt;
#ifdef RCSLACPOL_HAS_ROOT
  opt.root_writer_factory = [](bool tree, bool pdf) { return output::make_root_writer(tree, pdf); };
#endif
  opt.model_factory = [](Context& ctx, const std::string& data_dir) -> std::unique_ptr<models::StructureFunctionModel> {
    return std::make_unique<MyA1Model>(ctx, data_dir);
  };
  return driver::command_line(argc, argv, opt);  // same command line as rcslacpol_cpp
}
