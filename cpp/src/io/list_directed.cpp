/*
 * list_directed.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
#include "rcslacpol/io/list_directed.hpp"

#include <cstdlib>
#include <stdexcept>

namespace rcslacpol::io {

ListDirectedReader::ListDirectedReader(const std::string& path) : in_(path), path_(path) {
  if (!in_) throw std::runtime_error("cannot open data file '" + path + "'");
}

double parse_fortran_real(const std::string& tok, const std::string& where) {
  std::string t = tok;
  for (char& c : t)
    if (c == 'D' || c == 'd') c = 'E';
  char* end = nullptr;
  const double v = std::strtod(t.c_str(), &end);
  if (end == t.c_str() || *end != '\0')
    throw std::runtime_error("bad numeric token '" + tok + "' in " + where);
  return v;
}

bool ListDirectedReader::read(double* out, std::size_t n) {
  std::size_t got = 0;
  std::string line;
  while (got < n) {
    if (!std::getline(in_, line)) return false;  // END= condition
    std::size_t i = 0;
    const std::size_t L = line.size();
    while (got < n && i < L) {
      while (i < L && (line[i] == ' ' || line[i] == '\t' || line[i] == ',' || line[i] == '\r')) ++i;
      if (i >= L) break;
      std::size_t j = i;
      while (j < L && line[j] != ' ' && line[j] != '\t' && line[j] != ',' && line[j] != '\r') ++j;
      out[got++] = parse_fortran_real(line.substr(i, j - i), path_);
      i = j;
    }
  }
  return true;  // rest of the current record is skipped by the next getline
}

}  // namespace rcslacpol::io
