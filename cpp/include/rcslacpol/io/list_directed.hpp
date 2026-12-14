/*
 * list_directed.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file list_directed.hpp
 * @brief Minimal emulation of Fortran list-directed input, READ(unit,*) v1,...,vn.
 *
 * Semantics reproduced: values are separated by blanks, tabs or commas; a READ starts
 * at the next record and continues over as many records as needed; whatever is left in
 * the last record used is skipped; D/d exponents are accepted.  Not supported (not
 * used by the RCSLACPOL data files): repeat counts r*c, null values, '/' terminator,
 * quoted strings.
 */
#pragma once
#include <cstddef>
#include <fstream>
#include <string>
#include <vector>

namespace rcslacpol::io {

class ListDirectedReader {
 public:
  /// Opens @p path; throws std::runtime_error if it cannot be opened (STATUS='OLD').
  explicit ListDirectedReader(const std::string& path);

  /// READ(u,*) out[0..n-1].  Returns false if the end of file is reached before n
  /// values were read (the Fortran END= condition).  Throws on unparsable tokens.
  bool read(double* out, std::size_t n);
  bool read(std::vector<double>& out, std::size_t n) {
    out.resize(n);
    return read(out.data(), n);
  }

  const std::string& path() const { return path_; }

 private:
  std::ifstream in_;
  std::string path_;
};

/// Parses one Fortran numeric token (accepts D exponents).  Throws on failure.
double parse_fortran_real(const std::string& tok, const std::string& where);

}  // namespace rcslacpol::io
