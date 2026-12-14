/*
 * kinematics.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (input part) (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file kinematics.cpp
 * @brief Kinematics input: legacy kine.dat, named-column table, inline list, grid.
 */
#include "rcslacpol/io/kinematics.hpp"

#include <cctype>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "rcslacpol/core/constants.hpp"
#include "rcslacpol/io/fortran_format.hpp"

namespace rcslacpol::kinematics {

namespace {

constexpr double kM = constants::nucleon_mass;  // nucleon mass used throughout the code [GeV]
constexpr double kDeg = 3.14159265358979323846 / 180.0;

std::runtime_error error_at(const std::string& file, int line, const std::string& what) {
  return std::runtime_error(file + ":" + std::to_string(line) + ": " + what);
}

/// Legacy kine.dat: two header records, then (3D10.3,D10.4[,D10.3]) per record until the
/// end of the file (every record, even a blank one, is a point: Fortran READ semantics).
std::vector<KinematicPoint> load_legacy(const std::string& file, bool arbitrary) {
  std::ifstream in(file);
  if (!in) throw std::runtime_error("could not open kinematics file >" + file + "<");
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) lines.push_back(line);
  std::vector<KinematicPoint> pts;
  for (std::size_t i = 2; i < lines.size(); ++i) {
    const std::string& rec = lines[i];
    KinematicPoint p;
    p.E_GeV = io::read_D(io::field(rec, 1, 10), 3);
    p.Eprime_GeV = io::read_D(io::field(rec, 11, 10), 3);
    p.theta_deg = io::read_D(io::field(rec, 21, 10), 3);
    p.x_cut = io::read_D(io::field(rec, 31, 10), 4);
    if (arbitrary) p.phi_deg = io::read_D(io::field(rec, 41, 10), 3);
    pts.push_back(p);
  }
  return pts;
}

/// Splits a data line at blanks, tabs and commas.
std::vector<std::string> tokens(const std::string& s) {
  std::vector<std::string> t;
  std::string cur;
  for (char c : s) {
    if (c == ' ' || c == '\t' || c == ',' || c == '\r') {
      if (!cur.empty()) t.push_back(cur), cur.clear();
    } else {
      cur += c;
    }
  }
  if (!cur.empty()) t.push_back(cur);
  return t;
}

/// Canonical column name for a header token ("" = not a known column).
std::string column_name(std::string tok) {
  for (auto& ch : tok) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  static const std::map<std::string, std::string> alias = {
      {"e_gev", "E"},       {"e", "E"},          {"e0", "E"},          {"eprime_gev", "Eprime"},
      {"eprime", "Eprime"}, {"ep", "Eprime"},    {"theta_deg", "theta"}, {"theta", "theta"},
      {"th", "theta"},      {"x_cut", "x_cut"},  {"xcut", "x_cut"},    {"phi_deg", "phi"},
      {"phi", "phi"},       {"x", "x"},          {"q2_gev2", "Q2"},    {"q2", "Q2"},
      {"w_gev", "W"},       {"w", "W"}};
  const auto it = alias.find(tok);
  return it == alias.end() ? std::string() : it->second;
}

double to_number(const std::string& tok, const std::string& file, int line) {
  char* end = nullptr;
  const double v = std::strtod(tok.c_str(), &end);
  if (end == tok.c_str() || *end != '\0') throw error_at(file, line, "not a number: '" + tok + "'");
  return v;
}

/// Named-column table: the first comment line whose tokens are all known column names
/// defines the columns; '#' starts a comment; blank lines are ignored.
std::vector<KinematicPoint> load_table(const std::string& file, double default_x_cut) {
  std::ifstream in(file);
  if (!in) throw std::runtime_error("could not open kinematics file >" + file + "<");
  std::vector<std::string> cols;
  std::vector<KinematicPoint> pts;
  std::string line;
  int n = 0;
  while (std::getline(in, line)) {
    ++n;
    const auto hash = line.find('#');
    if (hash != std::string::npos) {
      if (cols.empty()) {  // try to read the column header from this comment
        std::vector<std::string> names;
        bool all_known = true;
        for (const auto& t : tokens(line.substr(hash + 1))) {
          std::string t2 = t;
          if (t2.size() > 2 && t2.front() == '[' && t2.back() == ']') t2 = t2.substr(1, t2.size() - 2);
          const std::string c = column_name(t2);
          if (c.empty()) all_known = false;
          names.push_back(c);
        }
        if (all_known && !names.empty()) cols = names;
      }
      line = line.substr(0, hash);
    }
    const auto tok = tokens(line);
    if (tok.empty()) continue;
    if (cols.empty())
      throw error_at(file, n, "data before the column header (first comment line must name the columns, "
                              "e.g. '# E_GeV Eprime_GeV theta_deg')");
    if (tok.size() != cols.size())
      throw error_at(file, n, "expected " + std::to_string(cols.size()) + " values, found " +
                                  std::to_string(tok.size()));
    std::map<std::string, double> v;
    for (std::size_t i = 0; i < tok.size(); ++i) v[cols[i]] = to_number(tok[i], file, n);
    KinematicPoint p;
    p.x_cut = v.count("x_cut") ? v["x_cut"] : default_x_cut;
    p.phi_deg = v.count("phi") ? v["phi"] : 0.0;
    if (!v.count("E")) throw error_at(file, n, "the beam energy column E_GeV is required");
    p.E_GeV = v["E"];
    try {
      if (v.count("Eprime") && v.count("theta")) {
        p.Eprime_GeV = v["Eprime"];
        p.theta_deg = v["theta"];
      } else if (v.count("Q2") && (v.count("x") || v.count("W"))) {
        const double Q2 = v["Q2"];
        const double nu = v.count("x") ? Q2 / (2.0 * kM * v["x"]) : (v["W"] * v["W"] - kM * kM + Q2) / (2.0 * kM);
        p.Eprime_GeV = p.E_GeV - nu;
        if (!(p.Eprime_GeV > 0.0)) throw std::runtime_error("E' <= 0");
        const double s2 = Q2 / (4.0 * p.E_GeV * p.Eprime_GeV);
        if (!(s2 > 0.0 && s2 < 1.0)) throw std::runtime_error("no scattering angle for this Q2");
        p.theta_deg = 2.0 * std::asin(std::sqrt(s2)) / kDeg;
      } else if (v.count("theta") && (v.count("x") || v.count("W"))) {
        p.theta_deg = v["theta"];
        p.Eprime_GeV = v.count("x") ? eprime_from_x(p.E_GeV, p.theta_deg, v["x"])
                                    : eprime_from_W(p.E_GeV, p.theta_deg, v["W"]);
      } else {
        throw std::runtime_error(
            "columns must be (E, Eprime, theta), (E, x|W, Q2) or (E, theta, x|W)");
      }
    } catch (const std::runtime_error& e) {
      throw error_at(file, n, e.what());
    }
    pts.push_back(p);
  }
  if (pts.empty()) throw std::runtime_error(file + ": no kinematic points");
  return pts;
}

}  // namespace

DerivedKinematics derive(const KinematicPoint& p) {
  DerivedKinematics d{};
  const double s = std::sin(0.5 * p.theta_deg * kDeg);
  const double t2 = std::tan(0.5 * p.theta_deg * kDeg);
  d.nu_GeV = p.E_GeV - p.Eprime_GeV;
  d.Q2_GeV2 = 4.0 * p.E_GeV * p.Eprime_GeV * s * s;
  d.x = d.Q2_GeV2 / (2.0 * kM * d.nu_GeV);
  const double W2 = kM * kM + 2.0 * kM * d.nu_GeV - d.Q2_GeV2;
  d.W_GeV = W2 > 0.0 ? std::sqrt(W2) : std::nan("");
  d.y = d.nu_GeV / p.E_GeV;
  d.epsilon = 1.0 / (1.0 + 2.0 * (1.0 + d.nu_GeV * d.nu_GeV / d.Q2_GeV2) * t2 * t2);
  return d;
}

double eprime_from_x(double E, double theta_deg, double x) {
  // x * 2 M (E - E') = 4 E E' sin^2(theta/2)  =>  E' = M x E / (M x + 2 E sin^2(theta/2))
  const double s = std::sin(0.5 * theta_deg * kDeg);
  if (!(x > 0.0)) throw std::runtime_error("x must be > 0");
  return kM * x * E / (kM * x + 2.0 * E * s * s);
}

double eprime_from_W(double E, double theta_deg, double W) {
  // W^2 = M^2 + 2 M (E - E') - 4 E E' sin^2(theta/2)  =>  E' = (M^2 + 2 M E - W^2) / (2 M + 4 E s^2)
  const double s = std::sin(0.5 * theta_deg * kDeg);
  const double ep = (kM * kM + 2.0 * kM * E - W * W) / (2.0 * kM + 4.0 * E * s * s);
  if (!(ep > 0.0)) throw std::runtime_error("W too large for this beam energy and angle");
  return ep;
}

std::vector<KinematicPoint> load(const config::KinematicsSettings& k, double default_x_cut,
                                 bool arbitrary_polarization) {
  using config::KinematicsFormat;
  if (!k.file.empty()) {
    KinematicsFormat fmt = k.format;
    if (fmt == KinematicsFormat::Auto) {  // table if the first non-blank character is '#'
      std::ifstream in(k.file);
      if (!in) throw std::runtime_error("could not open kinematics file >" + k.file + "<");
      char c = ' ';
      while (in.get(c) && std::isspace(static_cast<unsigned char>(c))) {
      }
      fmt = (c == '#') ? KinematicsFormat::Table : KinematicsFormat::Legacy;
    }
    return fmt == KinematicsFormat::Legacy ? load_legacy(k.file, arbitrary_polarization)
                                           : load_table(k.file, default_x_cut);
  }
  std::vector<KinematicPoint> pts;
  if (!k.points.empty()) {
    for (const auto& ip : k.points)
      pts.push_back({ip.E_GeV, ip.Eprime_GeV, ip.theta_deg, ip.x_cut >= 0 ? ip.x_cut : default_x_cut, 0.0});
    return pts;
  }
  // grid: beam energy (outer) x angle x (E' | x | W) (inner)
  for (double E : k.grid_beam_energy_GeV.values)
    for (double th : k.grid_theta_deg.values) {
      auto add = [&](double ep) { pts.push_back({E, ep, th, default_x_cut, 0.0}); };
      for (double ep : k.grid_Eprime_GeV.values) add(ep);
      for (double x : k.grid_x.values) add(eprime_from_x(E, th, x));
      for (double W : k.grid_W_GeV.values) add(eprime_from_W(E, th, W));
    }
  for (const auto& p : pts)
    if (!(p.Eprime_GeV > 0.0) || !(p.Eprime_GeV < p.E_GeV))
      throw std::runtime_error("kinematics grid: point with E' outside (0, E): E=" + std::to_string(p.E_GeV) +
                               " theta=" + std::to_string(p.theta_deg));
  return pts;
}

}  // namespace rcslacpol::kinematics
