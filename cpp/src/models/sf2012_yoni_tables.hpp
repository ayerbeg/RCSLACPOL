/*
 * sf2012_yoni_tables.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: Yoni.f (Fortran RCSLACPOL, 2012 version)
 *                  (S. E. Kuhn (smearing after W. Melnitchouk and Y. Kahn))
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Internal: smearing tables of the deuteron model (Yoni.f SAVEd arrays), shared by
// sf2012.cpp and sf2012_deuteron.cpp.  File name kept from the Fortran routine Yoni.
#pragma once
#include <vector>

#include "rcslacpol/models/sf2012.hpp"

namespace rcslacpol::models {

/// Melnitchouk/Kahn smearing functions f_ij(gamma, y) and derived bins (Yoni.f).  The
/// Fortran names f??in, f??sum, pol??sum are kept (they follow the files f??.ful);
/// arrays are stored 1-based like the Fortran ones.
///  f00: F2, f90/f99: F_L, f11/f12: g1 (from g1, g2 of the nucleon), f21/f22: g2.
struct StructureFunctions2012::SmearingTables {
  static constexpr int NG = 21, NY = 1000, NB = 19;  ///< gamma bins, y bins (dy = 0.002), integration bins
  bool first_call = true;  ///< tables not yet read
  /// [sum, censum] cumulative f00 probability at the upper edge / centre of the 19 bins
  double bin_edge_cdf[NB + 1]{}, bin_center_cdf[NB + 1]{};
  // f??in: tables as read; f??sum: running integrals over y.  [i][j], i = 1..21 (gamma
  // bin), j = 1..1000 (y bin)
  std::vector<double> f00in, f11in, f12in, f21in, f22in, f90in, f99in;
  std::vector<double> f00sum, f11sum, f12sum, f21sum, f22sum, f90sum, f99sum;
  double norm_f00[NG + 1]{}, norm_f11[NG + 1]{};  ///< [tot, totpol11] integrals of f00, f11
  /// [centroid, upedge] y at the centre and upper edge of each of the 19 bins
  double bin_centroid_y[NG + 1][NB + 1]{}, bin_upper_y[NG + 1][NB + 1]{};
  // [pol??sum] running integrals of f90, f99, f11, f12, f21, f22 at the bin edges
  double pol90sum[NG + 1][NB + 1]{}, pol99sum[NG + 1][NB + 1]{}, pol11sum[NG + 1][NB + 1]{},
      pol12sum[NG + 1][NB + 1]{}, pol21sum[NG + 1][NB + 1]{}, pol22sum[NG + 1][NB + 1]{};
  /// [yelvsx, xforyel] y of the quasi-elastic peak vs (Q2 bin, x bin), from yelas.dat
  double y_elastic_table[41][32]{}, x_grid_y_elastic[32]{};
  SmearingTables() {
    for (auto* v : {&f00in, &f11in, &f12in, &f21in, &f22in, &f90in, &f99in, &f00sum, &f11sum, &f12sum, &f21sum,
                    &f22sum, &f90sum, &f99sum})
      v->assign((NG + 1) * (NY + 1), 0.0);
    // DATA sum /0.02, 0.04, ..., 1.0/ : single-precision literals in a REAL*8 array
    static const double s[NB] = {0.02, 0.04, 0.07, 0.1,  0.15, 0.2,  0.27, 0.35, 0.45, 0.55,
                                0.65, 0.73, 0.8,  0.85, 0.9,  0.93, 0.96, 0.98, 1.0};
    for (int i = 1; i <= NB; ++i) bin_edge_cdf[i] = s[i - 1];
  }
  /// position of (gamma bin i, y bin j) in the f?? vectors
  static std::size_t index(int i, int j) { return static_cast<std::size_t>(i) * (NY + 1) + j; }
};

}  // namespace rcslacpol::models
