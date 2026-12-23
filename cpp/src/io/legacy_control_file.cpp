/*
 * legacy_control_file.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * Translated from: rcslacpol.f (input part) (Fortran RCSLACPOL, 2012 version)
 *                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
 * Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file legacy_control_file.cpp
 * @brief Reader of the Fortran control file (rcslacpol.f lines 68-111), see the header.
 */
#include "rcslacpol/io/legacy_control_file.hpp"

#include <fstream>
#include <stdexcept>

#include "rcslacpol/io/fortran_format.hpp"
#include "rcslacpol/io/list_directed.hpp"

namespace rcslacpol::config {

namespace {

using io::field;

/// Sequential formatted file read record by record (Fortran unit semantics).
class RecordFile {
 public:
  explicit RecordFile(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("could not open input file >" + path + "<");
    std::string line;
    while (std::getline(in, line)) lines_.push_back(line);
  }
  /// Next record; throws at end of file (READ without END=).
  const std::string& next(const char* what) {
    if (pos_ >= lines_.size()) throw std::runtime_error(std::string("end of file while reading ") + what);
    return lines_[pos_++];
  }
  void skip(int n, const char* what) {
    for (int k = 0; k < n; ++k) next(what);
  }

 private:
  std::vector<std::string> lines_;
  std::size_t pos_ = 0;
};

/// READ(u,*) LOGICAL: blank records are skipped, the first token decides.
bool read_logical(RecordFile& f, const char* what) {
  for (;;) {
    const std::string& rec = f.next(what);
    bool ok = false;
    const bool v = io::read_list_logical(rec, ok);
    if (ok) return v;
    if (rec.find_first_not_of(" \t") != std::string::npos)
      throw std::runtime_error(std::string("bad logical value for ") + what + ": '" + rec + "'");
  }
}

/// READ(u,*) REAL*8 (first token of the next non-blank record).
double read_real(RecordFile& f, const char* what) {
  for (;;) {
    const std::string& rec = f.next(what);
    const auto p = rec.find_first_not_of(" \t,");
    if (p == std::string::npos) continue;
    const auto q = rec.find_first_of(" \t,/", p);
    return io::parse_fortran_real(rec.substr(p, q == std::string::npos ? std::string::npos : q - p), what);
  }
}

/// LEN = INDEX(NAME,'  ') - 1 (or LEN(NAME)); file = NAME(2:LEN), trailing blanks trimmed.
std::string file_name(const std::string& a40) {
  const auto p = a40.find("  ");
  const std::size_t len = (p == std::string::npos) ? a40.size() : p;
  std::string s = len >= 2 ? a40.substr(1, len - 1) : std::string();
  while (!s.empty() && s.back() == ' ') s.pop_back();
  return s;
}

int read_i2(RecordFile& f, const char* what) { return static_cast<int>(io::read_I(field(f.next(what), 2, 2))); }

}  // namespace

bool is_toml_file(const std::string& path) {
  return path.size() >= 5 && path.compare(path.size() - 5, 5, ".toml") == 0;
}

RunConfig read_legacy_control_file(const std::string& path, bool high_precision,
                                   std::vector<std::string>& warnings) {
  RunConfig c;
  auto& L = c.legacy;
  L.from_control_file = true;
  RecordFile ctl(path);

  // ---- records 1-32 ----
  c.rc.internal = read_logical(ctl, "INTPEAKING") ? InternalMethod::Peaking : InternalMethod::Exact;
  c.rc.external = read_logical(ctl, "EXTPEAKING") ? ExternalMethod::Peaking : ExternalMethod::Full;
  L.targ = field(ctl.next("TARG"), 2, 3);
  c.target.fermi_momentum_GeV = io::read_D(field(ctl.next("PFERMI"), 2, 5), 3);
  L.poltype = field(ctl.next("POLTYPE"), 2, 4);
  L.experiment = field(ctl.next("EXPERIMENT"), 2, 6);
  L.iffmod = read_i2(ctl, "IFFMOD");
  L.ipol = read_i2(ctl, "IPOL");
  L.ipolres = read_i2(ctl, "IPOLRES");
  L.ipauli = read_i2(ctl, "IPAULI");
  L.ia1 = read_i2(ctl, "IA1");
  L.iexternal = read_i2(ctl, "IEXTERNAL");
  L.asym_choice = read_i2(ctl, "AsymChoice");
  ctl.skip(9, "AsymChoice comments");  // (1X,I2,/////////)
  L.sf_choice = read_i2(ctl, "SFchoice");
  ctl.skip(6, "SFchoice comments");  // (1X,I2,//////)
  c.kinematics.file = file_name(field(ctl.next("FILENAME1"), 1, 40));
  c.kinematics.format = KinematicsFormat::Legacy;
  c.run.legacy_out_file = file_name(field(ctl.next("FILENAME2"), 1, 40));
  c.run.legacy_top_file = file_name(field(ctl.next("FILENAME3"), 1, 40));
  ctl.skip(1, "model-flag header");  // (A40,/)
  // ---- records 34-42 ----
  L.nmc = read_logical(ctl, "NMC");
  c.models.suppress_resonances = read_logical(ctl, "NORES");
  L.bodek1 = read_logical(ctl, "BODEK1");
  L.error = read_logical(ctl, "ERROR");
  L.targneg = read_logical(ctl, "TARGNEG");
  L.targpos = read_logical(ctl, "TARGPOS");
  L.deltest = read_logical(ctl, "DELTEST");
  L.ztest = read_logical(ctl, "ZTEST");
  c.rc.multi_soft_photons = read_logical(ctl, "MULTISOFT");
  if (L.poltype == "ARBI") {
    c.target.spin_polar_deg = read_real(ctl, "TS_ALPHA");
    c.target.spin_azimuth_deg = read_real(ctl, "TS_BETA");
  }
  c.run.output_formats = {high_precision ? "legacy_high" : "legacy"};

  // ---- typed equivalents (used by --convert and for the run record) ----
  auto warn = [&](const std::string& s) { warnings.push_back(s); };
  if (!parse(L.targ, c.target.material)) {
    if (L.targ == "LID")
      c.target.material = TargetMaterial::LiD;
    else
      warn("TARG '" + L.targ + "' is not a known target");
  }
  if (!parse(L.poltype, c.target.polarization)) warn("POLTYPE '" + L.poltype + "' is not LONG, TRAN or ARBI");

  const std::string exper4 = L.experiment.substr(0, 4);
  auto sampling = [&] {
    const int tmod = static_cast<int>(io::read_I(L.experiment.substr(5, 1)));
    return static_cast<VertexSampling>((tmod < 1 || tmod > 4) ? 1 : tmod);
  };
  if (exper4 == "E80 ") c.geometry.model = Geometry::E80;
  else if (exper4 == "E130") c.geometry.model = Geometry::E130;
  else if (exper4 == "E142") c.geometry.model = Geometry::E142;
  else if (exper4 == "E154") c.geometry.model = Geometry::E154;
  else if (exper4 == "E143") { c.geometry.model = Geometry::E143; c.geometry.vertex_sampling = sampling(); }
  else if (exper4 == "E155") { c.geometry.model = Geometry::E155; c.geometry.vertex_sampling = sampling(); }
  else if (exper4 == "EG1A") { c.geometry.model = Geometry::EG1a; c.geometry.vertex_sampling = sampling(); }
  else if (exper4 == "EG1B") { c.geometry.model = Geometry::EG1b; c.geometry.vertex_sampling = sampling(); }
  else {
    c.geometry.model = Geometry::None;
    warn("EXPERIMENT '" + L.experiment + "': no target integration, the Fortran computes nothing (B43)");
  }

  if (L.ipol >= 1 && L.ipol <= 7)
    c.models.g2 = static_cast<G2Model>(L.ipol);
  else
    warn("IPOL=" + std::to_string(L.ipol) + " is not 1-7: the Fortran sets A1 = A2 = 0 in DIS");
  if (L.ipauli >= 1 && L.ipauli <= 5)
    c.models.quasielastic_suppression = static_cast<QuasielasticSuppression>(L.ipauli);
  else
    warn("IPAULI=" + std::to_string(L.ipauli) + " is not 1-5");
  if (L.ia1 >= 4 && L.ia1 <= 6) {
    c.models.dis_A1_variation = static_cast<DisA1Variation>(L.ia1 - 4);
  } else if (L.ia1 >= 7 && L.ia1 <= 9) {  // 2021 code only
    c.models.model_set = ModelSet::Y2021;
    c.models.dis_A1 = "sek_2021";
    c.models.dis_A1_variation = static_cast<DisA1Variation>(L.ia1 - 7);
    warn("IA1=" + std::to_string(L.ia1) + " exists only in the 2021 code: the 2021 model set is used");
  } else
    warn("IA1=" + std::to_string(L.ia1) + " is not 4-6: the Fortran sets the DIS A1 to 0 and prints an error at every call (B07)");
  if (L.iexternal == 1)
    c.rc.external_code = ExternalCode::Extern;
  else if (L.iexternal != 2)
    warn("IEXTERNAL=" + std::to_string(L.iexternal) + " is not 1 or 2: the external RC result is undefined");
  if (L.sf_choice >= 11 && L.sf_choice <= 19) {
    const int k = L.sf_choice - 11;
    c.models.unpolarized = static_cast<UnpolarizedModel>(k / 3);
    c.models.unpolarized_variation = static_cast<UnpolarizedVariation>(k % 3);
  } else if (L.sf_choice == 10 || (L.sf_choice >= 20 && L.sf_choice <= 25)) {  // 2021 code only
    c.models.model_set = ModelSet::Y2021;
    if (L.sf_choice == 10) {
      c.models.unpolarized = UnpolarizedModel::CB07;
    } else {
      const int k = L.sf_choice - 20;
      c.models.unpolarized = k < 3 ? UnpolarizedModel::CK14 : UnpolarizedModel::Christy21;
      c.models.unpolarized_variation = static_cast<UnpolarizedVariation>(k % 3);
    }
    warn("SFchoice=" + std::to_string(L.sf_choice) + " exists only in the 2021 code: the 2021 model set is used");
  } else {
    warn("SFchoice=" + std::to_string(L.sf_choice) + " is not 11-19: the Fortran gives F1 = F2 = 0 (B05)");
  }
  if (L.asym_choice >= 11 && L.asym_choice <= 15)
    c.models.resonance_asymmetry = static_cast<ResonanceAsymmetry>(L.asym_choice - 11);
  else
    warn("AsymChoice=" + std::to_string(L.asym_choice) + " is not 11-15: the Fortran gives A1 = A2 = 0 (B06)");
  if (L.iffmod != 22) warn("IFFMOD=" + std::to_string(L.iffmod) + " has no effect (overwritten by 22/21, B04)");
  if (!L.nmc || L.bodek1 || L.error) warn("NMC, BODEK1 and ERROR have no effect in the 2012 code (B47)");
  if (L.ipolres != 1) warn("IPOLRES=" + std::to_string(L.ipolres) + " has no effect (forced to 1, B47)");
  // generalised systematic switches
  if (L.targneg) c.systematics.radiator_scale = 0.95;
  if (L.targpos) c.systematics.radiator_scale = 1.05;
  if (L.deltest) c.systematics.external_soft_cut_GeV = 0.05;
  if (L.ztest) c.systematics.external_Z = 1.0;
  return c;
}

}  // namespace rcslacpol::config
