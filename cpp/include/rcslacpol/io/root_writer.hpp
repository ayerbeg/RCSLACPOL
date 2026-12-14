/*
 * root_writer.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file root_writer.hpp
 * @brief ROOT output (built only when ROOT is found; library rcslacpol_root).
 *
 * results.root contains
 *   rc            TTree, one entry per kinematic point; branches = the columns of
 *                 output::result_columns() (+ point, status); branch titles give the
 *                 description and unit.  Example:  rc->Draw("100*delta_unpol:x")
 *   run_config    TObjString: the resolved run configuration (TOML text)
 *   program       TObjString: program version, start time
 *   plots/        overview canvases and graphs, and one sub-directory per series of
 *                 points (same beam energy and same angle, or same Q2) with graphs vs x
 *                 (or W, run.plot_x_axis) and a summary canvas:
 *                   g_delta_unpol_int, g_delta_unpol    unpolarized correction [%]
 *                   g_delta_pol_int, g_delta_pol        polarized correction [%]
 *                   g_tail_elastic, g_tail_quasielastic, g_tail_inelastic
 *                                                       internal tails / sigma_int_unpol [%]
 *                   g_A_born, g_A_int, g_A_rad          asymmetries
 *                   g_A_rc_additive, g_A_rc_with_frc    asymmetry corrections
 *                   g_f_rc                              radiative dilution
 *                   g_t_before, g_t_after               radiator thicknesses [X0]
 *                   c_summary                           6-panel canvas of the above
 * rc_plots.pdf (format "pdf") has the overview page and one summary page per series.
 */
#pragma once
#include <memory>

#include "rcslacpol/io/writers.hpp"

namespace rcslacpol::output {

/// `tree`: write results.root; `pdf`: write rc_plots.pdf.
std::unique_ptr<ResultWriter> make_root_writer(bool tree, bool pdf);

}  // namespace rcslacpol::output
