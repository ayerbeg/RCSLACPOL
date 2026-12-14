/*
 * writers.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (output part) (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file writers.cpp
 * @brief Column schema and the ROOT-free writers (legacy, table, csv).
 */
#include "rcslacpol/io/writers.hpp"

#include <cstdio>
#include <stdexcept>

#include "rcslacpol/io/fortran_format.hpp"

namespace rcslacpol::output {

// ------------------------------------------------------------------------------------
// Schema
// ------------------------------------------------------------------------------------

const std::vector<Column>& result_columns() {
  using P = PointResult;
  static const std::vector<Column> cols = {
      {"E_GeV", "GeV", "beam energy", &P::E_GeV},
      {"Eprime_GeV", "GeV", "scattered-electron energy", &P::Eprime_GeV},
      {"theta_deg", "deg", "scattering angle", &P::theta_deg},
      {"phi_deg", "deg", "azimuth of the scattered electron (arbitrary polarization)", &P::phi_deg},
      {"x", "", "Bjorken x", &P::x},
      {"Q2_GeV2", "GeV^2", "four-momentum transfer squared", &P::Q2_GeV2},
      {"W_GeV", "GeV", "invariant mass of the hadronic final state", &P::W_GeV},
      {"nu_GeV", "GeV", "energy transfer E - E'", &P::nu_GeV},
      {"y", "", "nu / E", &P::y},
      {"epsilon", "", "virtual-photon polarization parameter", &P::epsilon},
      {"x_cut", "", "x_cut used for f_rc", &P::x_cut},
      {"t_before_X0", "X0", "radiator before the vertex (mean over vertices, scaled)", &P::t_before_X0},
      {"t_after_X0", "X0", "radiator after the vertex (mean over vertices, scaled)", &P::t_after_X0},
      {"sigma_born_unpol", "nb/(sr GeV)", "Born cross section, unpolarized", &P::sigma_born_unpol},
      {"sigma_born_pol", "nb/(sr GeV)", "Born cross section, polarized component", &P::sigma_born_pol},
      {"A_born", "", "Born asymmetry sigma_born_pol / sigma_born_unpol", &P::A_born},
      {"delta_vertex_vacuum", "", "vertex + vacuum-polarization correction delta_VR (KS83 Eq. 33)",
       &P::delta_vertex_vacuum},
      {"tail_elastic_unpol", "nb/(sr GeV)", "elastic radiative tail (internal), unpolarized", &P::tail_elastic_unpol},
      {"tail_elastic_pol", "nb/(sr GeV)", "elastic radiative tail (internal), polarized", &P::tail_elastic_pol},
      {"tail_quasielastic_unpol", "nb/(sr GeV)", "quasi-elastic radiative tail (internal), unpolarized",
       &P::tail_quasielastic_unpol},
      {"tail_quasielastic_pol", "nb/(sr GeV)", "quasi-elastic radiative tail (internal), polarized",
       &P::tail_quasielastic_pol},
      {"tail_inelastic_unpol", "nb/(sr GeV)", "inelastic radiative tail (internal), unpolarized",
       &P::tail_inelastic_unpol},
      {"tail_inelastic_pol", "nb/(sr GeV)", "inelastic radiative tail (internal), polarized", &P::tail_inelastic_pol},
      {"sigma_int_unpol", "nb/(sr GeV)", "internally radiated cross section, unpolarized", &P::sigma_int_unpol},
      {"sigma_int_pol", "nb/(sr GeV)", "internally radiated cross section, polarized", &P::sigma_int_pol},
      {"A_int", "", "internally radiated asymmetry", &P::A_int},
      {"sigma_rad_unpol", "nb/(sr GeV)", "fully radiated cross section, unpolarized", &P::sigma_rad_unpol},
      {"sigma_rad_unpol_no_tails", "nb/(sr GeV)", "fully radiated, unpolarized, without tails (for f_rc)",
       &P::sigma_rad_unpol_no_tails},
      {"sigma_rad_pol", "nb/(sr GeV)", "fully radiated cross section, polarized", &P::sigma_rad_pol},
      {"A_rad", "", "fully radiated asymmetry", &P::A_rad},
      {"delta_unpol_int", "", "sigma_int_unpol / sigma_born_unpol - 1", &P::delta_unpol_int},
      {"delta_pol_int", "", "sigma_int_pol / sigma_born_pol - 1", &P::delta_pol_int},
      {"delta_unpol", "", "sigma_rad_unpol / sigma_born_unpol - 1", &P::delta_unpol},
      {"delta_pol", "", "sigma_rad_pol / sigma_born_pol - 1", &P::delta_pol},
      {"f_rc", "", "radiative dilution sigma_rad_unpol_no_tails / sigma_rad_unpol", &P::f_rc},
      {"A_rc_additive", "", "A_born - A_rad (E143 Eq. 54)", &P::A_rc_additive},
      {"A_rc_with_frc", "", "A_born - A_rad / f_rc", &P::A_rc_with_frc},
  };
  return cols;
}

const char* status_legend() {
  return "1 = no target integration (nothing computed), 2 = f_rc not computed (x_cut >= 1), "
         "4 = non-finite result, 8 = polarized Born cross section is 0";
}

std::string join_path(const std::string& dir, const std::string& file) {
  if (dir.empty() || dir == ".") return file;
  return dir.back() == '/' ? dir + file : dir + "/" + file;
}

std::unique_ptr<std::ofstream> open_output(const std::string& path, bool overwrite) {
  if (!overwrite && std::ifstream(path).good())
    throw std::runtime_error("output file " + path + " exists (set run.overwrite = true or use --force)");
  auto f = std::make_unique<std::ofstream>(path, std::ios::trunc);
  if (!*f) throw std::runtime_error("could not open output file " + path);
  return f;
}

namespace {

std::string sci(double v) {
  char b[32];
  std::snprintf(b, sizeof b, "%.10e", v);
  return b;
}

// ------------------------------------------------------------------------------------
// Legacy writer (rcslacpol.f FORMAT 4, 5, 11, 12, 15 and the footer)
// ------------------------------------------------------------------------------------
class LegacyWriter : public ResultWriter {
 public:
  explicit LegacyWriter(bool high) : high_(high) {}

  void begin(const RunInfo& info) override {
    info_ = info;
    using io::fmt_A;
    const std::string dateline = " This file was created on Linux on " + fmt_A("   040315", 10) + " by RCSLACPOL";
    if (!high_) {
      out_ = open_output(join_path(info.output_dir, info.legacy_out_file), true);  // Fortran: replaced
      top_ = open_output(join_path(info.output_dir, info.legacy_top_file), info.overwrite);  // STATUS='NEW'
      *out_ << dateline << "\n\n\n"
            << " " << "  X      Q2    THETA    A0      A1_I    A0/A1_I" << " ADIFF_I  DELU_I   DELP_I    A1_E    A0/A1_E"
            << " ADIFF_E    FRC      ARC    DELU_E   DELP_E" << "\n";
      *top_ << dateline << "\n\n\n"
            << " " << "  X     Q2   THETA   A  ELTAILA QTAILA" << " INTAILA RADA RADANOTAIL P ELTAILP"
            << " QTAILP INTAILP RADP" << "\n";
      files_ = {join_path(info.output_dir, info.legacy_out_file), join_path(info.output_dir, info.legacy_top_file)};
    } else {
      const std::string name = join_path(info.output_dir, info.legacy_out_file + ".high");
      out_ = open_output(name, true);
      *out_ << " " << "   xBj    Q2      A0        A1" << "\n";
      files_ = {name};
    }
  }

  void write(const PointResult& r) override {
    using io::fmt_E;
    using io::fmt_F;
    const LegacyRow& L = r.legacy;
    last_E_ = L.E;
    if (!high_) {
      // FORMAT 11
      *out_ << fmt_F(L.x, 6, 3) << " " << fmt_F(L.Q2, 6, 2) << " " << fmt_F(L.theta_deg, 7, 3) << " "
            << fmt_F(L.A0, 7, 4) << " " << fmt_F(L.ARAD_I, 8, 4) << " " << fmt_F(L.RAT1_I, 8, 3) << " "
            << fmt_F(L.ADIFF_I, 7, 3) << " " << fmt_F(L.DELTA_I, 8, 2) << " " << fmt_F(L.DELTP_I, 9, 2) << " "
            << fmt_F(L.ARAD_E, 8, 4) << " " << fmt_F(L.RAT1_E, 8, 3) << " " << fmt_F(L.ADIFF_E, 8, 3) << " "
            << fmt_F(L.FRC_E, 7, 3) << " " << fmt_F(L.ARC_E, 9, 3) << " " << fmt_F(L.DELTA_E, 8, 2) << " "
            << fmt_F(L.DELTP_E, 9, 2) << "\n";
      // FORMAT 12: F6.3,1x,F6.3,1x,F7.3,1x,11(E12.5,1x)  (trailing 1X not written)
      std::string top = fmt_F(L.x, 6, 3) + " " + fmt_F(L.Q2, 6, 3) + " " + fmt_F(L.theta_deg, 7, 3);
      const double v[11] = {L.SIGA, L.SIGELTAILA, L.SIGQTAILA, L.SIGINTAILA, L.SIGRADA, L.SIGRADANOTAIL,
                            L.SIGP, L.SIGELTAILP, L.SIGQTAILP, L.SIGINTAILP, L.SIGRADP};
      for (double x : v) top += " " + fmt_E(x, 12, 5);
      *top_ << top << "\n";
      out_->flush();
      top_->flush();
    } else {
      // FORMAT 15: f7.4, f6.2, 2f10.7
      *out_ << fmt_F(L.x, 7, 4) << fmt_F(L.Q2, 6, 2) << fmt_F(L.A0, 10, 7) << fmt_F(L.ARAD_E, 10, 7) << "\n";
      out_->flush();
    }
  }

  void end() override {
    if (high_) return;
    static const char* target_labels[6] = {"        ", "PROTON  ", "3HELIUM ", "ND3     ", "LiD     ", "NEUTRON "};
    const std::string& t = info_.legacy_target;
    const int label_index = t == "NH3" ? 1 : t == "HE3" ? 2 : t == "ND3" ? 3 : t == "LID" ? 4 : t == "NEU" ? 5 : 0;
    auto& o = *out_;
    o << (info_.internal_peaking ? "\n Peaking approximation used for INTERNAL.\n"
                                 : "\n Peaking approximation was NOT used for INTERNAL.\n");
    o << (info_.external_peaking ? " Peaking approximation used for EXTERNAL.\n"
                                 : " Peaking approximation was NOT used for EXTERNAL.\n");
    o << " E0 = " << io::fmt_F(last_E_, 6, 2) << "\n";
    o << " " << target_labels[label_index] << " target\n";
    o << " " << io::fmt_A(info_.legacy_poltype, 4) << " mode\n\n";
    o << " A0 is the Born asymmetry : either A_parr or A_perp\n";
    o << " A1 is the radiated asymmetry\n";
    o << " DELU is the unpolarized cross section correction: sigu = sigbornu*(1+DELU/100)\n";
    o << " DELP is the polarized cross section component correction: sigp = sigbornp*(1+DELP/100)\n";
    o << " ADIFF = (A0 - A1)*100.0\n";
    o << " FRC = RC tail dilution = Rate DIS/(Rate DIS + Rate tails)\n";
    o << " ARC = (A0 - A1/FRC)*100.0\n";
    o << " _I denotes internally radiated\n";
    o << " _E denotes fully radiated: internal and external\n";
    o.flush();
  }

  std::vector<std::string> files() const override { return files_; }

 private:
  bool high_;
  RunInfo info_;
  std::unique_ptr<std::ofstream> out_, top_;
  double last_E_ = 0.0;
  std::vector<std::string> files_;
};

// ------------------------------------------------------------------------------------
// Aligned text table and CSV
// ------------------------------------------------------------------------------------
class TextWriter : public ResultWriter {
 public:
  explicit TextWriter(bool csv) : csv_(csv) {}

  void begin(const RunInfo& info) override {
    file_ = join_path(info.output_dir, csv_ ? "results.csv" : "results.txt");
    out_ = open_output(file_, info.overwrite);
    const auto& cols = result_columns();
    if (csv_) {
      *out_ << "point,status";
      for (const auto& c : cols) *out_ << "," << c.name;
      *out_ << "\n";
      return;
    }
    auto& o = *out_;
    o << "# RCSLACPOL radiative corrections: " << info.title << "\n";
    o << "# " << info.version << ", run started " << info.started << "\n";
    o << "# configuration: run_info.toml in the same directory\n";
    o << "# cross sections in nb/(sr GeV); corrections are fractions (not %)\n";
    o << "# status bits: " << status_legend() << "\n";
    o << "# columns:\n";
    char b[256];
    std::snprintf(b, sizeof b, "#  %2d  %-26s %-12s %s\n", 1, "point", "", "kinematic point (input order)");
    o << b;
    std::snprintf(b, sizeof b, "#  %2d  %-26s %-12s %s\n", 2, "status", "", "status bits (see above)");
    o << b;
    int k = 3;
    for (const auto& c : cols) {
      std::snprintf(b, sizeof b, "#  %2d  %-26s %-12s %s\n", k++, c.name, c.unit, c.description);
      o << b;
    }
    o << "#\n#point status";
    for (const auto& c : cols) {
      std::snprintf(b, sizeof b, " %17s", c.name);
      o << b;
    }
    o << "\n";
  }

  void write(const PointResult& r) override {
    auto& o = *out_;
    if (csv_) {
      o << r.point << "," << r.status;
      for (const auto& c : result_columns()) o << "," << sci(r.*c.member);
    } else {
      char b[64];
      std::snprintf(b, sizeof b, "%6d %6u", r.point, r.status);
      o << b;
      for (const auto& c : result_columns()) {
        std::snprintf(b, sizeof b, " %17.10e", r.*c.member);
        o << b;
      }
    }
    o << "\n";
    o.flush();
  }

  void end() override { out_->flush(); }
  std::vector<std::string> files() const override { return {file_}; }

 private:
  bool csv_;
  std::string file_;
  std::unique_ptr<std::ofstream> out_;
};

}  // namespace

std::unique_ptr<ResultWriter> make_legacy_writer(bool high) { return std::make_unique<LegacyWriter>(high); }
std::unique_ptr<ResultWriter> make_table_writer() { return std::make_unique<TextWriter>(false); }
std::unique_ptr<ResultWriter> make_csv_writer() { return std::make_unique<TextWriter>(true); }

}  // namespace rcslacpol::output
