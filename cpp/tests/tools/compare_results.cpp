/*
 * compare_results.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file compare_results.cpp
 * @brief Compare two result tables of rcslacpol_cpp (results.txt) number by number.
 *
 *   compare_results REFERENCE.txt NEW.txt [relative_tolerance]
 *
 * Lines starting with '#' (header: title, program version, date, column descriptions) are
 * ignored.  The remaining lines must have the same number of whitespace-separated fields.
 * Two numbers a, b agree if |a - b| <= tol * max(|a|, |b|) + 1e-300; non-numeric fields
 * (e.g. "nan", "inf") must be identical.  The default tolerance, 1e-6, is far below the
 * accuracy of the integrations (1e-4) and far above rounding differences between compilers.
 * Exit code 0 if the tables agree, 1 otherwise; the largest deviation of each column is
 * printed.
 */
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

/// Data rows of a results table (comment lines dropped), each split into fields.
std::vector<std::vector<std::string>> read_table(const char* path) {
  std::ifstream in(path);
  if (!in) {
    std::fprintf(stderr, "compare_results: cannot open %s\n", path);
    std::exit(2);
  }
  std::vector<std::vector<std::string>> rows;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream fields(line);
    std::vector<std::string> row;
    for (std::string f; fields >> f;) row.push_back(f);
    if (!row.empty()) rows.push_back(row);
  }
  return rows;
}

/// True if `text` is a complete finite number; its value in `value`.
bool parse_number(const std::string& text, double& value) {
  char* end = nullptr;
  value = std::strtod(text.c_str(), &end);
  return end && *end == '\0' && std::isfinite(value);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: compare_results REFERENCE.txt NEW.txt [relative_tolerance]\n");
    return 2;
  }
  const double tolerance = argc > 3 ? std::atof(argv[3]) : 1.0e-6;
  const auto reference = read_table(argv[1]);
  const auto result = read_table(argv[2]);
  if (reference.size() != result.size()) {
    std::printf("FAILED: %zu rows in the reference, %zu in the new table\n", reference.size(), result.size());
    return 1;
  }
  std::vector<double> worst;  // largest relative deviation per column
  bool ok = true;
  for (size_t r = 0; r < reference.size(); ++r) {
    if (reference[r].size() != result[r].size()) {
      std::printf("FAILED: row %zu has %zu fields in the reference, %zu in the new table\n", r + 1,
                  reference[r].size(), result[r].size());
      return 1;
    }
    worst.resize(std::max(worst.size(), reference[r].size()), 0.0);
    for (size_t c = 0; c < reference[r].size(); ++c) {
      double a, b;
      const bool num_a = parse_number(reference[r][c], a), num_b = parse_number(result[r][c], b);
      if (!num_a || !num_b) {
        if (reference[r][c] != result[r][c]) {
          std::printf("row %zu column %zu: '%s' vs '%s'\n", r + 1, c + 1, reference[r][c].c_str(),
                      result[r][c].c_str());
          ok = false;
        }
        continue;
      }
      const double scale = std::max(std::fabs(a), std::fabs(b));
      const double deviation = scale > 0.0 ? std::fabs(a - b) / scale : 0.0;
      worst[c] = std::max(worst[c], deviation);
      if (std::fabs(a - b) > tolerance * scale + 1.0e-300) {
        std::printf("row %zu column %zu: %s vs %s (relative %.2e)\n", r + 1, c + 1, reference[r][c].c_str(),
                    result[r][c].c_str(), deviation);
        ok = false;
      }
    }
  }
  double overall = 0.0;
  for (double w : worst) overall = std::max(overall, w);
  std::printf("%s: %zu rows, largest relative deviation %.2e (tolerance %.1e)\n", ok ? "OK" : "FAILED",
              reference.size(), overall, tolerance);
  return ok ? 0 : 1;
}
