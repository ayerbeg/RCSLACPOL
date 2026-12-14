/*
 * fortran_format.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file fortran_format.cpp
 * @brief Fortran edit descriptors with gfortran conventions (see fortran_format.hpp).
 */
#include "rcslacpol/io/fortran_format.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace rcslacpol::io {

namespace {

std::string stars(int w) { return std::string(static_cast<std::size_t>(w), '*'); }

std::string right(const std::string& s, int w) {
  if (static_cast<int>(s.size()) > w) return stars(w);
  return std::string(static_cast<std::size_t>(w) - s.size(), ' ') + s;
}

/// NaN / Inf representation of libgfortran (write_float.def, build_infnan_string).
bool nonfinite(double x, int w, std::string& out) {
  if (std::isnan(x)) {
    out = w < 3 ? stars(w) : right("NaN", w);
    return true;
  }
  if (std::isinf(x)) {
    if (x < 0) {
      if (w >= 9) out = right("-Infinity", w);
      else if (w >= 4) out = right("-Inf", w);
      else out = stars(w);
    } else {
      if (w >= 8) out = right("Infinity", w);
      else if (w >= 3) out = right("Inf", w);
      else out = stars(w);
    }
    return true;
  }
  return false;
}

}  // namespace

std::string fmt_F(double x, int w, int d) {
  std::string out;
  if (nonfinite(x, w, out)) return out;
  char buf[512];
  std::snprintf(buf, sizeof buf, "%.*f", d, x);  // exact-value rounding, as libgfortran
  std::string s = buf;
  if (d == 0) s += '.';  // Fw.0 prints the decimal point
  if (static_cast<int>(s.size()) > w) {
    // optional leading zero: "0.123" -> ".123", "-0.123" -> "-.123"
    if (s.rfind("0.", 0) == 0) s.erase(0, 1);
    else if (s.rfind("-0.", 0) == 0) s.erase(1, 1);
  }
  return right(s, w);
}

std::string fmt_E(double x, int w, int d) {
  std::string out;
  if (nonfinite(x, w, out)) return out;
  const bool neg = std::signbit(x);
  std::string digits;
  int e = 0;
  if (x == 0.0) {
    digits.assign(static_cast<std::size_t>(d), '0');
    e = 0;
  } else {
    char buf[512];
    std::snprintf(buf, sizeof buf, "%.*e", d - 1, std::fabs(x));  // "d.dddde+XX"
    std::string s = buf;
    const auto epos = s.find('e');
    digits = s.substr(0, 1) + (d > 1 ? s.substr(2, static_cast<std::size_t>(d - 1)) : "");
    e = std::atoi(s.c_str() + epos + 1) + 1;  // 0.d1d2... normalisation
  }
  char ebuf[16];
  if (std::abs(e) <= 99) std::snprintf(ebuf, sizeof ebuf, "E%c%02d", e < 0 ? '-' : '+', std::abs(e));
  else std::snprintf(ebuf, sizeof ebuf, "%c%03d", e < 0 ? '-' : '+', std::abs(e));
  std::string s = std::string(neg ? "-" : "") + "0." + digits + ebuf;
  if (static_cast<int>(s.size()) > w) {
    if (neg) s.erase(1, 1);
    else s.erase(0, 1);
  }
  return right(s, w);
}

std::string fmt_I(long v, int w) { return right(std::to_string(v), w); }

std::string fmt_A(const std::string& s, int w) {
  if (static_cast<int>(s.size()) >= w) return s.substr(0, static_cast<std::size_t>(w));
  return std::string(static_cast<std::size_t>(w) - s.size(), ' ') + s;
}

std::string field(const std::string& record, int col, int w) {
  std::string f;
  for (int k = 0; k < w; ++k) {
    const std::size_t p = static_cast<std::size_t>(col - 1 + k);
    f += p < record.size() ? record[p] : ' ';
  }
  return f;
}

double read_D(const std::string& fld, int d) {
  // BLANK='NULL': blanks are ignored
  std::string s;
  for (char c : fld)
    if (c != ' ' && c != '\t') s += c;
  if (s.empty()) return 0.0;
  std::size_t p = 0;
  std::string mant;
  if (s[p] == '+' || s[p] == '-') mant += s[p++];
  bool point = false;
  std::string digs;
  while (p < s.size() && (std::isdigit(static_cast<unsigned char>(s[p])) || s[p] == '.')) {
    if (s[p] == '.') point = true;
    digs += s[p++];
  }
  long expo = 0;
  if (p < s.size()) {
    char c = static_cast<char>(std::toupper(static_cast<unsigned char>(s[p])));
    if (c == 'E' || c == 'D' || c == 'Q') ++p;
    else if (c != '+' && c != '-') throw std::runtime_error("bad numeric input field '" + fld + "'");
    std::string es = s.substr(p);
    if (es.empty() || es == "+" || es == "-") es += "0";
    char* end = nullptr;
    expo = std::strtol(es.c_str(), &end, 10);
    if (*end != '\0') throw std::runtime_error("bad exponent in input field '" + fld + "'");
  }
  if (!point) expo -= d;  // implied decimal point
  if (digs.empty()) digs = "0";
  const std::string num = mant + digs + "e" + std::to_string(expo);
  return std::strtod(num.c_str(), nullptr);
}

long read_I(const std::string& fld) {
  std::string s;
  for (char c : fld)
    if (c != ' ' && c != '\t') s += c;
  if (s.empty()) return 0;
  char* end = nullptr;
  const long v = std::strtol(s.c_str(), &end, 10);
  if (*end != '\0') throw std::runtime_error("bad integer input field '" + fld + "'");
  return v;
}

bool read_list_logical(const std::string& record, bool& ok) {
  std::size_t p = record.find_first_not_of(" \t,");
  ok = (p != std::string::npos);
  if (!ok) return false;
  if (record[p] == '.') ++p;
  if (p >= record.size()) {
    ok = false;
    return false;
  }
  const char c = static_cast<char>(std::toupper(static_cast<unsigned char>(record[p])));
  if (c == 'T') return true;
  if (c == 'F') return false;
  ok = false;
  return false;
}

}  // namespace rcslacpol::io
