/*
 * run_config.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * C++ translation, version 0.2 (December 2026)
 *
 * New code of the C++ translation (no Fortran counterpart).
 * Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
 *                  with Claude (Anthropic)
 */
/**
 * @file run_config.hpp
 * @brief Complete, typed description of one RCSLACPOL run.
 *
 * A RunConfig is produced either from a TOML run file (include/rcslacpol/io/run_file.hpp) or from a
 * legacy Fortran control file (include/rcslacpol/io/legacy_control_file.hpp), and it is the only thing
 * the driver needs to set up the calculation.  Names say what a quantity is; units are
 * in the member names (_GeV, _deg, _X0).  The meaning of every setting, its default and
 * its legacy (Fortran) equivalent are listed once, in the option table of
 * src/io/run_file.cpp (options()), which is also used to read and check run files, to write
 * the commented template (`rcslacpol_cpp --template`) and the run record.
 */
#pragma once
#include <array>
#include <string>
#include <vector>

#include "rcslacpol/target/radiator_rgc.hpp"  // RG-C constants: defaults of the RGC geometry keys

namespace rcslacpol::config {

/// Polarized target material (legacy TARG).
enum class TargetMaterial { NH3, ND3, LiD, He3, Neutron };
/// Direction of the target polarization (legacy POLTYPE).
enum class Polarization { Longitudinal, Transverse, Arbitrary };
/// Target/spectrometer geometry used to compute the radiator thicknesses t_b, t_a
/// (legacy EXPERIMENT, first characters).  Fixed: user-given t_b, t_a.  None: no
/// external RC and, as in the Fortran, no calculation at all (defect B43).
/// RGC: CLAS12 RG-C NH3/ND3 target (RG-C extension of the C++ translation; no Fortran
/// counterpart, not in the Python translation).
enum class Geometry { E80, E130, E142, E143, E154, E155, EG1a, EG1b, Fixed, None, RGC };
/// How the scattering vertex is sampled inside the target (legacy EXPERIMENT(6:6) = TMOD),
/// for E143, E155, EG1a, EG1b; RGC: Center or Layers (Gauss-Legendre nodes per vertex slice).
enum class VertexSampling { Center = 1, ZScan = 2, Raster = 3, ZScanRaster = 4, Layers = 5 };
/// RGC: transverse sampling of the exit path (mean wall distance R_eff, or raster points and
/// electron azimuths of a uniform raster disk).
enum class RasterSampling { MeanWallDistance, UniformDisk };
/// RGC: thickness passed to the external RC (one effective Z): sum b_i t_i / b(Z_eff), or sum t_i.
enum class RadiatorB { PerMaterial, ZEff };
/// Internal RC: Kukhto-Shumeiko exact formula (KS83 Eq. 14) or peaking approximation (Eq. 27).
enum class InternalMethod { Peaking, Exact };
/// External RC: peaking approximation or full integration over the energy-loss spectra.
enum class ExternalMethod { Peaking, Full };
/// External-RC code version (legacy IEXTERNAL): externnew.f (2, nominal) or extern.f (1).
enum class ExternalCode { ExternNew, Extern };
/// F1/F2 base model (legacy SFchoice 11/14/17 + variation 0/1/2).
enum class UnpolarizedModel { CB09, CB09_NoRTable, CB09_DR };
enum class UnpolarizedVariation { Nominal, F2Error, RError };
/// Resonance-region A1/A2 tables resa*_fit_final.dat: column 3 (nominal) or the
/// alternative columns 2/1 for A1 or A2 (legacy AsymChoice 11..15).
enum class ResonanceAsymmetry { Nominal, A1Column2, A1Column1, A2Column2, A2Column1 };
/// DIS A1 fit (sek_me) and its one-sigma variations (legacy IA1 = 4, 5, 6).
enum class DisA1Variation { Nominal, PlusOneSigma, MinusOneSigma };
/// g2 / A2 model in the DIS region (legacy IPOL 1..7).
enum class G2Model {
  WandzuraWilczek = 1,     ///< g2 = g2^WW
  WWPlusTwist3 = 2,        ///< g2^WW + twist-3 fit to E155x
  WWPlusTwist3Q2 = 3,      ///< same, twist-3 term scaled by sqrt(3/Q2)
  Zero = 4,                ///< g2 = 0
  A2Zero = 5,              ///< A2 = 0
  APerpZero = 6,           ///< A_perp = 0
  SofferLimit = 7          ///< A2 at the Soffer bound
};
/// Pauli suppression of the quasi-elastic peak (legacy IPAULI 1..5).
enum class QuasielasticSuppression { Stein = 1, Tsai = 2, DeForest = 3, VanOrden = 4, None = 5 };
/// Format of the kinematics file.
enum class KinematicsFormat { Auto, Table, Legacy };

struct RunSettings {
  std::string title;
  std::string output_dir = ".";
  std::vector<std::string> output_formats;  ///< table, csv, root, pdf, legacy, legacy_high
  std::string data_dir;                    ///< "" = $RCSLACPOL_DATA, else "."
  bool overwrite = false;                  ///< allow existing output files to be replaced
  std::string legacy_out_file = "test.out";
  std::string legacy_top_file = "test.top";
  std::string plot_x_axis = "auto";        ///< "auto", "x" or "W" for the plots in the ROOT/PDF output
};

struct TargetSettings {
  TargetMaterial material = TargetMaterial::NH3;
  Polarization polarization = Polarization::Longitudinal;
  double spin_polar_deg = 0.0;      ///< angle of the target spin to the beam (arbitrary only)
  double spin_azimuth_deg = 0.0;    ///< azimuth of the target spin (arbitrary only)
  double fermi_momentum_GeV = 0.0;  ///< k_F for the tsai, deforest and van_orden q.e. suppression
};

struct GeometrySettings {
  Geometry model = Geometry::None;
  VertexSampling vertex_sampling = VertexSampling::Center;
  double t_before_X0 = 0.0;  ///< fixed geometry: radiator before the vertex [rad. lengths]
  double t_after_X0 = 0.0;   ///< fixed geometry: radiator after the vertex [rad. lengths]
  double radiator_Z = 7.0;   ///< fixed geometry: Z used in the external RC

  // --- geometry RGC (include/rcslacpol/target/radiator_rgc.hpp; defaults = RGC_Targets.py) ---
  std::string period = "summer22";  ///< run period: vz window, raster, bath position in vz
  double packing_fraction = 0.0;    ///< bath packing fraction PF of the DF note (required)
  bool shrink = true;               ///< cold (contracted) bath and cell lengths
  RasterSampling raster_sampling = RasterSampling::MeanWallDistance;
  double raster_radius_cm = -1.0;   ///< < 0: the period's raster radius
  std::vector<double> vz_window_cm; ///< [vz_min, vz_max] of the reconstructed vertex; [] = the period's
  double vz_resolution_cm = target::rgc::vz_resolution;  ///< sigma_vz; 0 = sharp window
  double slice_cm = target::rgc::slice_length;           ///< vertex slices of the bead column
  int nodes_per_slice = target::rgc::nodes_per_slice;    ///< Gauss-Legendre nodes per slice
  double side_wall_X0 = target::rgc::side_wall_X0;       ///< side wall of the bath [rad. lengths]
  double extra_before_X0 = target::rgc::extra_before_X0; ///< outside the bath, before [rad. lengths]
  double extra_after_X0 = target::rgc::extra_after_X0;   ///< outside the bath, after [rad. lengths]
  RadiatorB radiator_b = RadiatorB::PerMaterial;
};

struct RcSettings {
  InternalMethod internal = InternalMethod::Peaking;
  ExternalMethod external = ExternalMethod::Peaking;
  ExternalCode external_code = ExternalCode::ExternNew;
  bool multi_soft_photons = false;
  bool beam_depolarization = true;
  double x_cut = 0.99;  ///< default per-point x_cut (definition of f_rc)
};

struct ModelSettings {
  UnpolarizedModel unpolarized = UnpolarizedModel::CB09;
  UnpolarizedVariation unpolarized_variation = UnpolarizedVariation::Nominal;
  bool suppress_resonances = false;
  ResonanceAsymmetry resonance_asymmetry = ResonanceAsymmetry::Nominal;
  std::string dis_A1 = "sek_me";
  DisA1Variation dis_A1_variation = DisA1Variation::Nominal;
  G2Model g2 = G2Model::WandzuraWilczek;
  QuasielasticSuppression quasielastic_suppression = QuasielasticSuppression::Tsai;
};

struct SystematicsSettings {
  double radiator_scale = 1.0;            ///< factor on t_b and t_a
  double external_soft_cut_GeV = 0.01;    ///< Delta of the external RC
  double external_Z = 0.0;                ///< > 0: overrides the Z of the geometry
};

struct NumericsSettings {
  double integration_tolerance = 1.0e-4;  ///< QUADMO and ODEINT accuracy (Fortran EPS)
  double ode_first_step = 0.01;
  double ode_min_step = 1.0e-30;
};

/// One explicitly listed kinematic point (E, E', theta [, x_cut]).
struct InlinePoint {
  double E_GeV = 0, Eprime_GeV = 0, theta_deg = 0, x_cut = -1;  ///< x_cut < 0: use the default
};

/// A list of values given either explicitly or as {from, to, step}.
struct ValueList {
  std::vector<double> values;
  bool empty() const { return values.empty(); }
};

struct KinematicsSettings {
  std::string file;
  KinematicsFormat format = KinematicsFormat::Auto;
  std::vector<InlinePoint> points;
  // grid: all combinations of beam energy x angle x (one of E', x, W)
  ValueList grid_beam_energy_GeV, grid_theta_deg, grid_Eprime_GeV, grid_x, grid_W_GeV;
};

struct RunConfig {
  RunSettings run;
  TargetSettings target;
  GeometrySettings geometry;
  RcSettings rc;
  ModelSettings models;
  SystematicsSettings systematics;
  NumericsSettings numerics;
  std::vector<std::string> fixes;  ///< the defect list of the Translation guide ids of the corrections to enable
  KinematicsSettings kinematics;

  /// Legacy-only switches kept so that a legacy control file is reproduced exactly
  /// (they are echoed but have no effect in the 2012 code, see defect B47).
  /// When read from a legacy control file, the raw codes are used by the engine (so even
  /// invalid codes, e.g. SFchoice = 1, reproduce the Fortran exactly); the typed settings
  /// above then hold the nearest valid equivalent (used by --convert, with a warning).
  struct Legacy {
    bool from_control_file = false;  ///< true when read from a legacy control file
    int iffmod = 22, ipolres = 1;
    bool nmc = true, bodek1 = false, error = false;
    bool targneg = false, targpos = false, deltest = false, ztest = false;
    std::string targ, poltype, experiment;  ///< A3, A4, A6 fields as read
    int sf_choice = 11, asym_choice = 11, ia1 = 4, ipol = 1, ipauli = 2, iexternal = 2;
  } legacy;
};

// ---- names <-> enums (the spelling used in run files) ----
const char* to_string(TargetMaterial);
const char* to_string(Polarization);
const char* to_string(Geometry);
const char* to_string(VertexSampling);
const char* to_string(RasterSampling);
const char* to_string(RadiatorB);
const char* to_string(InternalMethod);
const char* to_string(ExternalMethod);
const char* to_string(ExternalCode);
const char* to_string(UnpolarizedModel);
const char* to_string(UnpolarizedVariation);
const char* to_string(ResonanceAsymmetry);
const char* to_string(DisA1Variation);
const char* to_string(G2Model);
const char* to_string(QuasielasticSuppression);
const char* to_string(KinematicsFormat);

/// Parse helpers: return false if `name` is not an allowed spelling.
bool parse(const std::string& name, TargetMaterial&);
bool parse(const std::string& name, Polarization&);
bool parse(const std::string& name, Geometry&);
bool parse(const std::string& name, VertexSampling&);
bool parse(const std::string& name, RasterSampling&);
bool parse(const std::string& name, RadiatorB&);
bool parse(const std::string& name, InternalMethod&);
bool parse(const std::string& name, ExternalMethod&);
bool parse(const std::string& name, ExternalCode&);
bool parse(const std::string& name, UnpolarizedModel&);
bool parse(const std::string& name, UnpolarizedVariation&);
bool parse(const std::string& name, ResonanceAsymmetry&);
bool parse(const std::string& name, DisA1Variation&);
bool parse(const std::string& name, G2Model&);
bool parse(const std::string& name, QuasielasticSuppression&);
bool parse(const std::string& name, KinematicsFormat&);

/// Legacy codes of the 2012 Fortran (what the engine's COMMON-like flags expect).
int legacy_sf_choice(const ModelSettings&);    ///< SFchoice 11..19
int legacy_asym_choice(const ModelSettings&);  ///< AsymChoice 11..15
int legacy_ia1(const ModelSettings&);          ///< IA1 4..6
const char* legacy_target_code(TargetMaterial);  ///< "NH3", "ND3", "LID", "HE3", "NEU"
const char* legacy_poltype(Polarization);        ///< "LONG", "TRAN", "ARBI"
/// EXPERIMENT string, e.g. "E143_2", "EG1B_1", "E142", "NONE" (Fixed -> "FIXED").
std::string legacy_experiment(const GeometrySettings&);

/// Consistency checks; returns a list of error messages (empty = valid) and appends
/// warnings (valid but suspicious settings) to `warnings`.
std::vector<std::string> validate(const RunConfig&, std::vector<std::string>& warnings);

/// Geometry RGC: the target settings of the run (the period's vz window and raster radius unless
/// given; the bath centered on the period's window).  Throws std::invalid_argument for an
/// unknown period.
target::RGCTargetSettings rgc_target_settings(const RunConfig&);

}  // namespace rcslacpol::config
