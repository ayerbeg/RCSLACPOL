/*
 * run_config.cpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file run_config.cpp
 * @brief Names of the run-file options, mapping to the legacy Fortran codes, validation.
 */
#include "rcslacpol/io/run_config.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace rcslacpol::config {

namespace {

/// Case-insensitive comparison (run files accept "nh3" as well as "NH3").
bool iequal(const std::string& a, const char* b) {
  std::size_t n = 0;
  for (; b[n] != '\0'; ++n) {
    if (n >= a.size()) return false;
    if (std::tolower(static_cast<unsigned char>(a[n])) != std::tolower(static_cast<unsigned char>(b[n])))
      return false;
  }
  return n == a.size();
}

/// One spelling of an enum value.  The first entry for a value is its canonical name;
/// further entries are accepted aliases (mostly the legacy Fortran spellings).
template <class E>
struct Spelling {
  E value;
  const char* name;
};

template <class E, std::size_t N>
const char* name_of(const Spelling<E> (&table)[N], E v) {
  for (const auto& s : table)
    if (s.value == v) return s.name;
  return "?";
}

template <class E, std::size_t N>
bool lookup(const Spelling<E> (&table)[N], const std::string& name, E& out) {
  for (const auto& s : table)
    if (iequal(name, s.name)) {
      out = s.value;
      return true;
    }
  return false;
}

const Spelling<TargetMaterial> kMaterial[] = {
    {TargetMaterial::NH3, "NH3"},         {TargetMaterial::ND3, "ND3"},
    {TargetMaterial::LiD, "LiD"},         {TargetMaterial::He3, "3He"},
    {TargetMaterial::Neutron, "neutron"}, {TargetMaterial::He3, "HE3"},
    {TargetMaterial::Neutron, "NEU"}};
const Spelling<Polarization> kPolarization[] = {
    {Polarization::Longitudinal, "longitudinal"}, {Polarization::Transverse, "transverse"},
    {Polarization::Arbitrary, "arbitrary"},       {Polarization::Longitudinal, "LONG"},
    {Polarization::Transverse, "TRAN"},           {Polarization::Arbitrary, "ARBI"}};
const Spelling<Geometry> kGeometry[] = {
    {Geometry::E80, "E80"},   {Geometry::E130, "E130"}, {Geometry::E142, "E142"},
    {Geometry::E143, "E143"}, {Geometry::E154, "E154"}, {Geometry::E155, "E155"},
    {Geometry::EG1a, "EG1a"}, {Geometry::EG1b, "EG1b"}, {Geometry::Fixed, "fixed"},
    {Geometry::None, "none"}, {Geometry::RGC, "RGC"}};
const Spelling<VertexSampling> kSampling[] = {{VertexSampling::Center, "center"},
                                              {VertexSampling::ZScan, "z_scan"},
                                              {VertexSampling::Raster, "raster"},
                                              {VertexSampling::ZScanRaster, "z_scan_raster"},
                                              {VertexSampling::Layers, "layers"}};
const Spelling<RasterSampling> kRaster[] = {{RasterSampling::MeanWallDistance, "mean_wall_distance"},
                                            {RasterSampling::UniformDisk, "uniform_disk"}};
const Spelling<RadiatorB> kRadiatorB[] = {{RadiatorB::PerMaterial, "per_material"}, {RadiatorB::ZEff, "z_eff"}};
const Spelling<InternalMethod> kInternal[] = {{InternalMethod::Peaking, "peaking"},
                                              {InternalMethod::Exact, "exact"}};
const Spelling<ExternalMethod> kExternal[] = {{ExternalMethod::Peaking, "peaking"},
                                              {ExternalMethod::Full, "full"}};
const Spelling<ExternalCode> kExtCode[] = {{ExternalCode::ExternNew, "externnew"},
                                           {ExternalCode::Extern, "extern"}};
const Spelling<UnpolarizedModel> kUnpol[] = {{UnpolarizedModel::CB09, "CB09"},
                                             {UnpolarizedModel::CB09_NoRTable, "CB09_noRtable"},
                                             {UnpolarizedModel::CB09_DR, "CB09_dr"}};
const Spelling<UnpolarizedVariation> kUnpolVar[] = {{UnpolarizedVariation::Nominal, "nominal"},
                                                    {UnpolarizedVariation::F2Error, "F2_error"},
                                                    {UnpolarizedVariation::RError, "R_error"}};
const Spelling<ResonanceAsymmetry> kResAsym[] = {{ResonanceAsymmetry::Nominal, "nominal"},
                                                 {ResonanceAsymmetry::A1Column2, "A1_column2"},
                                                 {ResonanceAsymmetry::A1Column1, "A1_column1"},
                                                 {ResonanceAsymmetry::A2Column2, "A2_column2"},
                                                 {ResonanceAsymmetry::A2Column1, "A2_column1"}};
const Spelling<DisA1Variation> kA1Var[] = {{DisA1Variation::Nominal, "nominal"},
                                           {DisA1Variation::PlusOneSigma, "plus_1sigma"},
                                           {DisA1Variation::MinusOneSigma, "minus_1sigma"}};
const Spelling<G2Model> kG2[] = {{G2Model::WandzuraWilczek, "wandzura_wilczek"},
                                 {G2Model::WWPlusTwist3, "ww_plus_twist3"},
                                 {G2Model::WWPlusTwist3Q2, "ww_plus_twist3_q2"},
                                 {G2Model::Zero, "zero"},
                                 {G2Model::A2Zero, "A2_zero"},
                                 {G2Model::APerpZero, "A_perp_zero"},
                                 {G2Model::SofferLimit, "soffer_limit"}};
const Spelling<QuasielasticSuppression> kQE[] = {{QuasielasticSuppression::Stein, "stein"},
                                                 {QuasielasticSuppression::Tsai, "tsai"},
                                                 {QuasielasticSuppression::DeForest, "deforest"},
                                                 {QuasielasticSuppression::VanOrden, "van_orden"},
                                                 {QuasielasticSuppression::None, "none"}};
const Spelling<KinematicsFormat> kKinFmt[] = {{KinematicsFormat::Auto, "auto"},
                                              {KinematicsFormat::Table, "table"},
                                              {KinematicsFormat::Legacy, "legacy"}};

}  // namespace

const char* to_string(TargetMaterial v) { return name_of(kMaterial, v); }
const char* to_string(Polarization v) { return name_of(kPolarization, v); }
const char* to_string(Geometry v) { return name_of(kGeometry, v); }
const char* to_string(VertexSampling v) { return name_of(kSampling, v); }
const char* to_string(RasterSampling v) { return name_of(kRaster, v); }
const char* to_string(RadiatorB v) { return name_of(kRadiatorB, v); }
const char* to_string(InternalMethod v) { return name_of(kInternal, v); }
const char* to_string(ExternalMethod v) { return name_of(kExternal, v); }
const char* to_string(ExternalCode v) { return name_of(kExtCode, v); }
const char* to_string(UnpolarizedModel v) { return name_of(kUnpol, v); }
const char* to_string(UnpolarizedVariation v) { return name_of(kUnpolVar, v); }
const char* to_string(ResonanceAsymmetry v) { return name_of(kResAsym, v); }
const char* to_string(DisA1Variation v) { return name_of(kA1Var, v); }
const char* to_string(G2Model v) { return name_of(kG2, v); }
const char* to_string(QuasielasticSuppression v) { return name_of(kQE, v); }
const char* to_string(KinematicsFormat v) { return name_of(kKinFmt, v); }

bool parse(const std::string& n, TargetMaterial& v) { return lookup(kMaterial, n, v); }
bool parse(const std::string& n, Polarization& v) { return lookup(kPolarization, n, v); }
bool parse(const std::string& n, Geometry& v) { return lookup(kGeometry, n, v); }
bool parse(const std::string& n, VertexSampling& v) { return lookup(kSampling, n, v); }
bool parse(const std::string& n, RasterSampling& v) { return lookup(kRaster, n, v); }
bool parse(const std::string& n, RadiatorB& v) { return lookup(kRadiatorB, n, v); }
bool parse(const std::string& n, InternalMethod& v) { return lookup(kInternal, n, v); }
bool parse(const std::string& n, ExternalMethod& v) { return lookup(kExternal, n, v); }
bool parse(const std::string& n, ExternalCode& v) { return lookup(kExtCode, n, v); }
bool parse(const std::string& n, UnpolarizedModel& v) { return lookup(kUnpol, n, v); }
bool parse(const std::string& n, UnpolarizedVariation& v) { return lookup(kUnpolVar, n, v); }
bool parse(const std::string& n, ResonanceAsymmetry& v) { return lookup(kResAsym, n, v); }
bool parse(const std::string& n, DisA1Variation& v) { return lookup(kA1Var, n, v); }
bool parse(const std::string& n, G2Model& v) { return lookup(kG2, n, v); }
bool parse(const std::string& n, QuasielasticSuppression& v) { return lookup(kQE, n, v); }
bool parse(const std::string& n, KinematicsFormat& v) { return lookup(kKinFmt, n, v); }

// ---- legacy codes ----

int legacy_sf_choice(const ModelSettings& m) {
  // SFchoice = 11 + 3*(base model) + (variation): 11-13 CB09, 14-16 without the R table,
  // 17-19 the "dr" version of Christy-Bosted (newSFs.f, comment block of F1F2new).
  const int base = m.unpolarized == UnpolarizedModel::CB09            ? 11
                   : m.unpolarized == UnpolarizedModel::CB09_NoRTable ? 14
                                                                      : 17;
  const int var = m.unpolarized_variation == UnpolarizedVariation::Nominal   ? 0
                  : m.unpolarized_variation == UnpolarizedVariation::F2Error ? 1
                                                                             : 2;
  return base + var;
}

int legacy_asym_choice(const ModelSettings& m) {
  // G1G2new: AsymChoice 11-13 -> A1 column 14-AsymChoice, 14-15 -> A2 column 16-AsymChoice.
  switch (m.resonance_asymmetry) {
    case ResonanceAsymmetry::Nominal: return 11;
    case ResonanceAsymmetry::A1Column2: return 12;
    case ResonanceAsymmetry::A1Column1: return 13;
    case ResonanceAsymmetry::A2Column2: return 14;
    case ResonanceAsymmetry::A2Column1: return 15;
  }
  return 11;
}

int legacy_ia1(const ModelSettings& m) {
  return m.dis_A1_variation == DisA1Variation::Nominal        ? 4
         : m.dis_A1_variation == DisA1Variation::PlusOneSigma ? 5
                                                              : 6;
}

const char* legacy_target_code(TargetMaterial t) {
  switch (t) {
    case TargetMaterial::NH3: return "NH3";
    case TargetMaterial::ND3: return "ND3";
    case TargetMaterial::LiD: return "LID";
    case TargetMaterial::He3: return "HE3";
    case TargetMaterial::Neutron: return "NEU";
  }
  return "NH3";
}

const char* legacy_poltype(Polarization p) {
  switch (p) {
    case Polarization::Longitudinal: return "LONG";
    case Polarization::Transverse: return "TRAN";
    case Polarization::Arbitrary: return "ARBI";
  }
  return "LONG";
}

std::string legacy_experiment(const GeometrySettings& g) {
  std::string s;
  const char mode = static_cast<char>('0' + static_cast<int>(g.vertex_sampling));
  switch (g.model) {
    case Geometry::E80: s = "E80"; break;
    case Geometry::E130: s = "E130"; break;
    case Geometry::E142: s = "E142"; break;
    case Geometry::E154: s = "E154"; break;
    case Geometry::E143: s = std::string("E143_") + mode; break;
    case Geometry::E155: s = std::string("E155_") + mode; break;
    case Geometry::EG1a: s = std::string("EG1A_") + mode; break;
    case Geometry::EG1b: s = std::string("EG1B_") + mode; break;
    case Geometry::Fixed: s = "FIXED"; break;
    case Geometry::None: s = "NONE"; break;
    case Geometry::RGC: s = std::string("RGC_") + mode; break;  // RG-C extension: no Fortran counterpart
  }
  s.resize(6, ' ');  // CHARACTER*6
  return s;
}

// ---- geometry RGC ----

target::RGCTargetSettings rgc_target_settings(const RunConfig& c) {
  const auto& g = c.geometry;
  const target::rgc::Period* period = target::rgc::find_period(g.period);
  if (!period)
    throw std::invalid_argument("geometry.period: unknown RG-C run period '" + g.period +
                                "' (allowed: summer22, fall22, spring23)");
  target::RGCTargetSettings s;
  s.deuterated = c.target.material == TargetMaterial::ND3;
  s.packing_fraction = g.packing_fraction;
  s.shrink = g.shrink;
  s.raster_radius = g.raster_radius_cm >= 0.0 ? g.raster_radius_cm : period->raster_radius;
  s.side_wall_X0 = g.side_wall_X0;
  s.extra_before_X0 = g.extra_before_X0;
  s.extra_after_X0 = g.extra_after_X0;
  s.slice_length = g.slice_cm;
  s.nodes_per_slice = g.nodes_per_slice;
  // the bath is centered on the period's vz window (AuxTarget_RadModel.vz_lab), also when the
  // acceptance window is changed with vz_window_cm (AuxTarget_RadModel_v2 --vz-cut)
  s.vz_center = 0.5 * (period->vz_min + period->vz_max);
  const bool own_window = g.vz_window_cm.size() == 2;
  s.vz_min = own_window ? g.vz_window_cm[0] : period->vz_min;
  s.vz_max = own_window ? g.vz_window_cm[1] : period->vz_max;
  s.vz_resolution = g.vz_resolution_cm;
  return s;
}

namespace {
void validate_rgc(const RunConfig& c, std::vector<std::string>& err, std::vector<std::string>& warnings) {
  const auto& g = c.geometry;
  const std::size_t n_before = err.size();
  if (g.vertex_sampling != VertexSampling::Layers && g.vertex_sampling != VertexSampling::Center)
    err.push_back("geometry 'RGC': vertex_sampling must be 'layers' or 'center'");
  if (c.target.material != TargetMaterial::NH3 && c.target.material != TargetMaterial::ND3)
    err.push_back("geometry 'RGC': target.material must be NH3 or ND3");
  if (!target::rgc::find_period(g.period))
    err.push_back("geometry.period: unknown RG-C run period '" + g.period + "' (allowed: summer22, fall22, spring23)");
  if (!(g.packing_fraction > 0.0 && g.packing_fraction <= 1.0))
    err.push_back("geometry 'RGC' needs 0 < geometry.packing_fraction <= 1 (bath packing fraction of the DF note)");
  if (!(g.slice_cm > 0.0)) err.push_back("geometry.slice_cm must be > 0");
  if (g.nodes_per_slice < 1 || g.nodes_per_slice > 64) err.push_back("geometry.nodes_per_slice must be 1..64");
  if (!g.vz_window_cm.empty() && (g.vz_window_cm.size() != 2 || !(g.vz_window_cm[1] > g.vz_window_cm[0])))
    err.push_back("geometry.vz_window_cm must be [vz_min, vz_max] with vz_min < vz_max (or [] for the period's)");
  if (!(g.vz_resolution_cm >= 0.0)) err.push_back("geometry.vz_resolution_cm must be >= 0");
  if (!(g.side_wall_X0 >= 0.0) || !(g.extra_before_X0 >= 0.0) || !(g.extra_after_X0 >= 0.0))
    err.push_back("geometry.side_wall_X0, extra_before_X0, extra_after_X0 must be >= 0");
  if (g.raster_radius_cm > target::rgc::radius)
    warnings.push_back("geometry.raster_radius_cm is larger than the cell radius: clipped to the radius");
  if (c.legacy.from_control_file) err.push_back("geometry 'RGC' cannot come from a legacy control file");
  if (err.size() != n_before) return;
  try {  // impossible combinations (e.g. a bead fraction > 1 in the cell) before any output is written
    const target::RadiatorRGC radiator(rgc_target_settings(c));
    (void)radiator;
  } catch (const std::exception& e) {
    err.push_back(std::string("geometry 'RGC': ") + e.what());
  }
}
}  // namespace

// ---- validation ----

std::vector<std::string> validate(const RunConfig& c, std::vector<std::string>& warnings) {
  std::vector<std::string> err;
  const auto& g = c.geometry;
  const bool sampled = g.model == Geometry::E143 || g.model == Geometry::E155 ||
                       g.model == Geometry::EG1a || g.model == Geometry::EG1b;
  if (!sampled && g.model != Geometry::RGC && g.vertex_sampling != VertexSampling::Center)
    warnings.push_back("geometry.vertex_sampling is only used by E143, E155, EG1a, EG1b, RGC");
  if (sampled && g.vertex_sampling == VertexSampling::Layers)
    err.push_back("geometry.vertex_sampling 'layers' is only available for geometry 'RGC'");
  if (g.model == Geometry::RGC) validate_rgc(c, err, warnings);
  if (g.model == Geometry::Fixed) {
    if (!(g.t_before_X0 >= 0.0) || !(g.t_after_X0 > 0.0))
      err.push_back("geometry 'fixed' needs t_before_X0 >= 0 and t_after_X0 > 0");
    if (!(g.radiator_Z > 0.0)) err.push_back("geometry.radiator_Z must be > 0");
  }
  if (g.model == Geometry::None)
    warnings.push_back(
        "geometry 'none': as in the Fortran, nothing is calculated for the points (defect B43)");
  if (c.target.polarization != Polarization::Arbitrary &&
      (c.target.spin_polar_deg != 0.0 || c.target.spin_azimuth_deg != 0.0))
    warnings.push_back("target spin angles are only used for polarization = 'arbitrary'");
  if (c.models.quasielastic_suppression == QuasielasticSuppression::VanOrden) {
    if (!(c.target.fermi_momentum_GeV > 0.0))
      err.push_back("quasielastic_suppression 'van_orden' needs target.fermi_momentum_GeV > 0");
    if (c.target.material == TargetMaterial::NH3 || c.target.material == TargetMaterial::Neutron)
      warnings.push_back("van_orden suppression is initialised only for ND3, LiD and 3He targets");
  }
  // Tsai and de Forest-Walecka suppression also use k_F (newSFs.f PAULI_SUPPnew): with k_F = 0
  // they silently do nothing for the nuclear targets that have a quasi-elastic peak.
  const bool nuclear = c.target.material == TargetMaterial::ND3 || c.target.material == TargetMaterial::LiD ||
                       c.target.material == TargetMaterial::He3;
  if (nuclear && !(c.target.fermi_momentum_GeV > 0.0) &&
      (c.models.quasielastic_suppression == QuasielasticSuppression::Tsai ||
       c.models.quasielastic_suppression == QuasielasticSuppression::DeForest))
    warnings.push_back("target.fermi_momentum_GeV = 0: the 'tsai'/'deforest' Pauli suppression of the "
                       "quasi-elastic peak does nothing (as the Fortran with PFERMI = 0)");
  if (!(c.rc.x_cut > 0.0)) err.push_back("radiative_correction.x_cut must be > 0");
  if (c.rc.x_cut >= 1.0)
    warnings.push_back("x_cut >= 1: f_rc is not computed (the Fortran then prints a stale value, B15)");
  if (!(c.systematics.radiator_scale > 0.0)) err.push_back("systematics.radiator_scale must be > 0");
  if (!(c.systematics.external_soft_cut_GeV > 0.0))
    err.push_back("systematics.external_soft_cut_GeV must be > 0");
  if (c.systematics.external_Z < 0.0) err.push_back("systematics.external_Z must be >= 0");
  if (!(c.numerics.integration_tolerance > 0.0) || !(c.numerics.ode_first_step > 0.0) ||
      !(c.numerics.ode_min_step > 0.0))
    err.push_back("numerics: all values must be > 0");
  if (c.models.dis_A1 != "sek_me") err.push_back("models.dis_A1: only 'sek_me' is available");
  if (c.run.plot_x_axis != "x" && c.run.plot_x_axis != "W" && c.run.plot_x_axis != "auto")
    err.push_back("run.plot_x_axis must be 'auto', 'x' or 'W'");
  static const char* kFormats[] = {"table", "csv", "root", "pdf", "legacy", "legacy_high"};
  for (const auto& f : c.run.output_formats) {
    bool ok = false;
    for (const char* k : kFormats) ok = ok || f == k;
    if (!ok)
      err.push_back("run.output_formats: unknown format '" + f +
                    "' (allowed: table, csv, root, pdf, legacy, legacy_high)");
  }
  const auto& k = c.kinematics;
  const int sources = (!k.file.empty()) + (!k.points.empty()) + (!k.grid_beam_energy_GeV.empty());
  if (sources == 0) err.push_back("kinematics: give a file, a list of points or a grid");
  if (sources > 1) err.push_back("kinematics: give only one of file, points, grid");
  if (!k.grid_beam_energy_GeV.empty()) {
    const int third = (!k.grid_Eprime_GeV.empty()) + (!k.grid_x.empty()) + (!k.grid_W_GeV.empty());
    if (k.grid_theta_deg.empty() || third != 1)
      err.push_back("kinematics.grid: needs beam_energy_GeV, theta_deg and exactly one of Eprime_GeV, x, W_GeV");
  }
  return err;
}

}  // namespace rcslacpol::config
