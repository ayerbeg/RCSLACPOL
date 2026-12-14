/*
 * compare.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
// Minimal comparison framework for C++ vs Fortran-oracle unit tests.
#pragma once
#include <dirent.h>
#include <sys/stat.h>
#include <unistd.h>

#include <ctime>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

namespace cmp {

/// Phase 2: the C++ evaluates in double precision where the Fortran used REAL*4 constants
/// and variables, so it is no longer bit-identical to the oracle (Translation guide,
/// chapter "Numerical conventions").  A quantity passes if max|C - F| <= scale_tolerance * max|F| over its grid.
/// 1e-4 is the accuracy to which the RC integrals are computed (EPS = 1e-4 in QUADMO);
/// model functions differ by at most 6.3e-5 of their scale (FITEMC, evaluated in REAL*4).
inline double scale_tolerance(const std::string& name) {
  // Test points exactly at W2 = 1.30 GeV2, on the step of the Christy-Bosted deuteron
  // smearing (defect B49): the Fortran threshold is 1.30 in REAL*4 = 1.2999999523, so
  // the two codes evaluate opposite sides of the step there.
  if (name.rfind("std d IN09", 0) == 0) return 2.5e-2;
  if (name.rfind("SIGMAR[ND3]", 0) == 0 || name.rfind("SIGMAR[LID]", 0) == 0) return 5e-4;
  return 1e-4;
}

/// Accumulates differences between C++ and Fortran values for one quantity.
struct Stat {
  std::string name;
  double tol;  ///< max allowed relative difference
  long n = 0, n_exact = 0, n_nonzero = 0;  // n_nonzero: reference values != 0 (guards against trivial passes)
  double max_rel = 0, max_abs = 0;
  double max_ref = 0;            ///< largest |reference| of the quantity (its scale)
  long n_gt6 = 0, n_gt4 = 0;     ///< points with relative difference > 1e-6 and > 1e-4
  double at_ref = 0, at_cpp = 0;
  std::string at_where;
  /// Hash of the exact bits of every C++ value, in order (FNV-1a).  Printed when the
  /// environment variable RCSLACPOL_FINGERPRINT is set: two builds whose fingerprints agree
  /// compute bit-identical values (used to check refactorings that must not change numbers).
  std::uint64_t fingerprint = 1469598103934665603ULL;

  Stat(std::string nm, double t) : name(std::move(nm)), tol(t) {}

  void add(double ref, double cpp, const std::string& where = "") {
    std::uint64_t bits;
    std::memcpy(&bits, &cpp, sizeof bits);
    for (int b = 0; b < 8; ++b) { fingerprint ^= (bits >> (8 * b)) & 0xffU; fingerprint *= 1099511628211ULL; }
    ++n;
    if (ref != 0.0) ++n_nonzero;
    if (std::isfinite(ref)) max_ref = std::max(max_ref, std::fabs(ref));
    if (ref == cpp || (std::isnan(ref) && std::isnan(cpp))) { ++n_exact; return; }
    const double a = std::fabs(ref - cpp);
    const double s = std::max(std::fabs(ref), std::fabs(cpp));
    const double r = s > 0 ? a / s : a;
    if (r > 1e-6) ++n_gt6;
    if (r > 1e-4) ++n_gt4;
    if (r > max_rel || std::isnan(r)) {
      max_rel = std::isnan(r) ? INFINITY : r; at_ref = ref; at_cpp = cpp; at_where = where;
    }
    max_abs = std::max(max_abs, a);
  }
  bool ok() const { return max_rel <= tol || max_abs <= scale_tolerance(name) * max_ref; }
  void print() const {
    std::printf("  %-28s n=%7ld  nonzero=%7ld  bit-identical=%7ld  max|rel|=%9.2e  scale tol=%7.1e  %s\n",
                name.c_str(), n, n_nonzero, n_exact, max_rel, scale_tolerance(name), ok() ? "OK" : "FAIL");
    if (max_rel > 0)
      std::printf("      max|diff|/max|F| = %.2e   points with rel. diff > 1e-6: %ld, > 1e-4: %ld\n",
                  max_ref > 0 ? max_abs / max_ref : max_abs, n_gt6, n_gt4);
    if (!ok() || max_rel > 0)
      std::printf("      worst: F=%.17g C=%.17g  %s\n", at_ref, at_cpp, at_where.c_str());
    if (std::getenv("RCSLACPOL_FINGERPRINT"))
      std::printf("FINGERPRINT %-28s n=%ld %016llx\n", name.c_str(), n,
                  static_cast<unsigned long long>(fingerprint));
  }
};

/// Change to the data directory given as argv[1] (Fortran routines open files in cwd).
inline std::string enter_data_dir(int argc, char** argv) {
  std::string d = argc > 1 ? argv[1] : ".";
  if (chdir(d.c_str()) != 0) { std::perror(("chdir " + d).c_str()); std::exit(2); }
  return ".";
}

/// Creates base/run_<time>_<pid> filled with symlinks to every regular file (or link) of
/// @p base, then to every file of @p overlay (replacing same names), and chdirs there.
/// Needed for Fortran routines that create files with STATUS='NEW' (Yoni.out).
inline std::string enter_fresh_run_dir(const std::string& base, const std::string& overlay = "") {
  char name[64];
  std::snprintf(name, sizeof name, "run_%ld_%d", static_cast<long>(std::time(nullptr)), static_cast<int>(getpid()));
  const std::string dir = base + "/" + name;
  if (mkdir(dir.c_str(), 0755) != 0) { std::perror(("mkdir " + dir).c_str()); std::exit(2); }
  auto names = [](const std::string& src) {
    std::vector<std::string> v;
    DIR* d = opendir(src.c_str());
    if (!d) { std::perror(("opendir " + src).c_str()); std::exit(2); }
    while (dirent* e = readdir(d))
      if (e->d_type == DT_REG || e->d_type == DT_LNK) v.push_back(e->d_name);
    closedir(d);
    return v;
  };
  auto link = [&](const std::string& src, const std::string& f) {
    char abs[4096];
    if (!realpath(src.c_str(), abs)) { std::perror("realpath"); std::exit(2); }
    const std::string tgt = std::string(abs) + "/" + f, lnk = dir + "/" + f;
    if (symlink(tgt.c_str(), lnk.c_str()) != 0) { std::perror(("symlink " + lnk).c_str()); std::exit(2); }
  };
  const std::vector<std::string> ov = overlay.empty() ? std::vector<std::string>{} : names(overlay);
  for (const auto& f : names(base))
    if (std::find(ov.begin(), ov.end(), f) == ov.end()) link(base, f);
  for (const auto& f : ov) link(overlay, f);
  if (chdir(dir.c_str()) != 0) { std::perror(("chdir " + dir).c_str()); std::exit(2); }
  std::printf("run directory: %s\n", dir.c_str());
  return ".";
}

inline int summary(std::initializer_list<const Stat*> stats) {
  int bad = 0;
  for (auto* s : stats) { s->print(); if (!s->ok()) ++bad; }
  std::printf("%s\n", bad ? "RESULT: FAIL" : "RESULT: PASS");
  return bad ? 1 : 0;
}

}  // namespace cmp
