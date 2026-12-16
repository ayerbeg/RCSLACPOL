/*
 * radiator_rgc.hpp
 * RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
 * RG-C extension (CLAS12 Run Group C), Phase 1: target profile (December 2026)
 *
 * New code (no Fortran counterpart).  Port of the RG-C target description of
 * DF_Calc/RGC_Targets.py and of the layered ammonia model of DF_Calc/AuxTarget_RadModel.py
 * (RG-C inclusive analysis).
 * Written by:      Darren W. Upton
 *                  with Claude (Anthropic)
 */
/**
 * @file radiator_rgc.hpp
 * @brief Radiator model of the CLAS12 RG-C polarized ammonia targets (NH3, ND3): material
 *        before and after the vertex, per material, and the vertex nodes of the polarizable
 *        species.
 *
 * Geometry (z along the beam from the upstream face of the upstream bath window [cm]):
 *
 *   bath window (Al) | LHe | cell window (Al) | beads + LHe | cell window (Al) | LHe | bath window (Al)
 *
 *  - Bath length L = 5.86 cm and cell length 5.00 cm at room temperature, both x (1 + alpha_Iso)
 *    when cold (shrink = true, alpha_Iso = -1.9 %, Teflon); the cell is centered in the bath.
 *  - Four Al foils with 0.027 g/cm^2 in total: the cell windows 0.0020 cm each, the bath
 *    windows share the rest (0.0030 cm each).
 *  - Beads: uniformly mixed with LHe inside the cell.  With the BATH packing fraction PF of the
 *    DF note (Eq. 8, l_A = PF L), the bead volume fraction in the cell is f = PF L / l_cell,
 *    l_cell = inner cell length.  The bead column is split into vertex slices of about
 *    slice_length (0.25 cm), each with nodes_per_slice Gauss-Legendre vertex nodes.
 *  - One radius R = 1.0 cm for the whole bath (20 mm ID containers).  A track leaves through the
 *    downstream bath window or, if it reaches the radius first, through a side wall
 *    (side_wall_X0, a placeholder of ~0.2 mm PEEK).  The transverse distance to the wall is
 *    either the mean over a uniform raster disk and the electron azimuth (R_eff, as the Python
 *    chain) or the exact distance for a raster point and azimuth (wall_distance()).
 *  - Material outside the bath (beam line, heat shields, material up to the tracking) enters
 *    only through extra_before_X0 / extra_after_X0 (default 0, to be measured).
 *  - b and X0 per material from the DF note's Table III; b = 4/3 for material outside the bath
 *    and for the side wall.
 *
 * Radiators of a vertex at z, electron at polar angle theta (straight track):
 *   t_b(z)                = extra_before + Int_0^z rho/X0 dz'
 *   t_a(z, theta, d_wall) = extra_after + [Int_z^z_out rho/X0 dz'] / cos(theta)
 *                           + (side_wall / sin(theta) if z + d_wall/tan(theta) < L)
 *   z_out = min(z + d_wall / tan(theta), L)
 * Both are returned per material (MaterialThicknesses) so that the external RC can use either
 * the plain total (single effective Z) or the b-weighted total sum b_i t_i (DF note Eq. 14).
 *
 * Vertex weights.  A vertex node of the bead column carries the number of polarizable nuclei it
 * stands for, times the probability that its vertex is reconstructed inside the run period's vz
 * window:  w = n_P dz a(vz),  a(vz) = Phi((vz_max - vz)/sigma) - Phi((vz_min - vz)/sigma),
 * vz = lab vertex = vz_center + z - L/2 (bath centered on the window center, as AuxTarget).
 *
 * Sources: Dilution Factor Determination for RG-C (Kuhn, Holmberg, Upton): Table I (lengths,
 * densities, contractions), Table III (b, X0), Eqs. 8, 14; C. Keith's target notes (containers,
 * windows, disks); RG-C DIS analysis note (vz windows).  Values marked CHECK are placeholders.
 * All numbers are those of RGC_Targets.py (4 December 2026); edit them here and there together.
 */
#pragma once
#include <array>
#include <string>
#include <vector>

namespace rcslacpol::target {

/// CLAS12 RG-C targets: constants (cm, g/cm^3, g/cm^2, g/mol; source in the comment).
namespace rgc {

/// Materials of the RG-C ammonia targets.  kOutside collects the material outside the bath and
/// the side wall, given directly in radiation lengths, with b = 4/3.
enum MaterialId { kHelium = 0, kAluminum, kNH3, kND3, kOutside, kNumMaterials };

/// One material: radiation length, Tsai's b and molar mass of the formula unit.
struct Material {
  const char* name;
  double X0_gcm2;     ///< radiation length [g/cm^2] (0: not used, thickness given in X0)
  double b;           ///< b = 4/3 (1 + F(Z)) of the material (DF note Table III)
  double molar_mass;  ///< molar mass of the formula unit [g/mol]
};

/// DF note Table III, indexed by MaterialId.
inline constexpr Material material_table[kNumMaterials] = {
    {"He", 94.32, 1.3598, 4.0026},     ///< liquid 4He
    {"Al", 24.01, 1.3667, 26.982},     ///< aluminum windows
    {"NH3", 40.87, 1.3640, 17.031},    ///< ammonia beads
    {"ND3", 48.06, 1.3635, 20.049},    ///< deuterated ammonia beads
    {"outside", 0.0, 4.0 / 3.0, 0.0},  ///< outside the bath and side wall (RGC_Targets.B_EXT)
};
/// Materials of the unpolarized RG-C targets (DF note Table III), used from Phase 6 on.
inline constexpr Material carbon = {"C", 42.70, 1.3641, 12.011};
inline constexpr Material ch2 = {"CH2", 44.77, 1.3636, 14.027};
inline constexpr Material cd2 = {"CD2", 46.03, 1.3632, 16.039};

// --- densities [g/cm^3] ---
/// Superfluid LHe at ~1 K (DF note Table I: 0.03623 mol/cm^3); NOT Table III's 4.2 K value 0.1249.
inline constexpr double lhe_density = 0.145;
inline constexpr double al_density = 2.699;   ///< aluminum
inline constexpr double nh3_density = 0.867;  ///< solid NH3 of the beads (not contracted)
inline constexpr double nd3_density = 1.007;  ///< solid ND3 of the beads (not contracted)
inline constexpr int nuclei_per_molecule = 3; ///< H (D) nuclei per NH3 (ND3) molecule

// --- geometry [cm] ---
inline constexpr double alpha_iso = -1.9e-2;        ///< thermal contraction of the Teflon bath, room T -> ~1 K
inline constexpr double bath_length_warm = 5.86;    ///< LHe bath, window to window (room T)
inline constexpr double cell_length_warm = 5.00;    ///< sample cell (room T)
inline constexpr double radius = 1.0;               ///< cell (and bath) inner radius (20 mm ID containers)
inline constexpr double al_total_gcm2 = 0.027;      ///< all four Al foils together [g/cm^2] (DF note)
inline constexpr double al_cell_window = 0.0020;    ///< each cell window (0.020 mm Al 1100, Keith)
/// CHECK: ~0.2 mm PEEK side wall (rho 1.32 g/cm^3, X0 ~ 41.6 g/cm^2) [radiation lengths]
inline constexpr double side_wall_X0 = 0.02 * 1.32 / 41.6;
inline constexpr double extra_before_X0 = 0.0;      ///< CHECK: radiation lengths upstream of the bath
inline constexpr double extra_after_X0 = 0.0;       ///< CHECK: radiation lengths after the bath, before the tracking

// --- vertex sampling (AuxTarget_RadModel.py defaults) ---
inline constexpr double slice_length = 0.25;  ///< bead column split into vertex slices of about this length [cm]
inline constexpr int nodes_per_slice = 3;     ///< Gauss-Legendre vertex nodes per slice
inline constexpr double thin_layer = 0.05;    ///< layers thinner than this get one node [cm]
inline constexpr double vz_resolution = 0.4;  ///< vertex resolution sigma_vz [cm] (AuxTarget v2 DVZ_CM)
inline constexpr int raster_rings = 3;        ///< "uniform_disk": rings (equal area) of the raster disk
inline constexpr int raster_azimuths = 4;     ///< "uniform_disk": electron azimuths psi in (0, pi) per ring
inline constexpr int wall_distance_grid = 96; ///< grid (n x n) of the mean wall distance (RGC_Targets.py)

/// Run period: beam energy, reconstructed-vz window of the DIS analysis [cm] (bath centered on its
/// center) and raster radius [cm] (DF note overview: 0.60 FTon, 0.85 FTout).
struct Period {
  const char* name;
  double beam_energy_GeV;  ///< for reference only (the kinematics give E)
  double vz_min, vz_max;   ///< vz window [cm]
  double raster_radius;    ///< [cm]
};
inline constexpr Period periods[] = {
    {"summer22", 10.5593, -9.0, 1.0, 0.60},  // FTon
    {"fall22", 10.5593, -7.5, 2.5, 0.85},    // FTout
    {"spring23", 10.5563, -7.5, 2.5, 0.60},  // FTon (spring23out has no period of its own)
};
/// The period called @p name, or nullptr.
const Period* find_period(const std::string& name);

/// Disk of a C, CH2 or CD2 target (C. Keith): center relative to the cell center [cm], length
/// [cm], room-temperature density [g/cm^3].  Used from Phase 6 on.
struct Disk {
  double center, length, density_warm;
};
inline constexpr Disk carbon_disks[3] = {{-1.390, 0.560, 1.788}, {0.000, 0.559, 1.792}, {1.390, 0.559, 1.792}};
inline constexpr Disk ch2_disks[3] = {{-1.520, 1.060, 0.941}, {0.000, 1.060, 0.943}, {1.520, 1.060, 0.944}};
inline constexpr Disk cd2_disks[3] = {{-1.474, 0.895, 1.098}, {0.000, 0.895, 1.098}, {1.474, 0.896, 1.097}};
/// Thermal contractions of the disks, room T -> ~1 K (DF note Table I): diameter, length.
struct DiskContraction {
  double alpha_D, alpha_L;
};
inline constexpr DiskContraction carbon_contraction = {0.16e-2, 0.25e-2};
inline constexpr DiskContraction ch2_contraction = {-1.88e-2, -1.99e-2};
inline constexpr DiskContraction cd2_contraction = {-2.0e-2, -2.03e-2};

}  // namespace rgc

/// Thickness of each RG-C material [radiation lengths], indexed by rgc::MaterialId.
using MaterialThicknesses = std::array<double, rgc::kNumMaterials>;
/// sum_i t_i [radiation lengths]
double total_X0(const MaterialThicknesses& t);
/// sum_i b_i t_i, with b_i of rgc::material_table (DF note Eq. 14)
double total_bX0(const MaterialThicknesses& t);

/// Settings of one RG-C ammonia target (see the file header).
struct RGCTargetSettings {
  bool deuterated = false;        ///< false: NH3 (polarizable H), true: ND3 (polarizable D)
  double packing_fraction = 0.0;  ///< bath packing fraction PF (DF note Eq. 8)
  bool shrink = true;             ///< cold (contracted) bath and cell lengths
  double raster_radius = 0.60;    ///< raster radius [cm] (clipped to the cell radius)
  double side_wall_X0 = rgc::side_wall_X0;
  double extra_before_X0 = rgc::extra_before_X0;
  double extra_after_X0 = rgc::extra_after_X0;
  double slice_length = rgc::slice_length;  ///< [cm]
  int nodes_per_slice = rgc::nodes_per_slice;
  double vz_center = -4.0;                  ///< lab vz of the bath center [cm]
  double vz_min = -9.0, vz_max = 1.0;       ///< reconstructed-vz window [cm]
  double vz_resolution = rgc::vz_resolution;  ///< sigma_vz [cm]; 0 = sharp window
};

/// One layer of the target along z.
struct RGCLayer {
  double z0 = 0.0, z1 = 0.0;       ///< [cm] from the upstream face of the upstream bath window
  std::string label;
  MaterialThicknesses X0_per_cm{}; ///< radiation lengths per cm of each material
  double polarizable_density = 0;  ///< polarizable nuclei (H in NH3, D in ND3) [mol/cm^3]
};

/// One vertex node of the polarizable material.
struct RGCVertexNode {
  double z = 0.0;           ///< [cm]
  double dz = 0.0;          ///< length represented by the node (Gauss-Legendre weight) [cm]
  int layer = 0;            ///< index in RadiatorRGC::layers()
  double vz_lab = 0.0;      ///< lab vertex [cm]
  double acceptance = 0.0;  ///< a(vz): probability to be reconstructed inside the vz window
  double weight = 0.0;      ///< n_P dz a(vz) [mol/cm^2]
};

/// Radiator model of the RG-C NH3 / ND3 targets (see the file header).
class RadiatorRGC {
 public:
  /// Builds the layers and the vertex nodes; throws std::invalid_argument for impossible
  /// settings (bead fraction outside (0, 1], non-positive slice length, ...).
  explicit RadiatorRGC(const RGCTargetSettings& settings);

  /// Material between the upstream end (z = 0, plus the material outside) and the vertex z.
  MaterialThicknesses before(double z) const;
  /// Material crossed by the electron leaving the vertex z at polar angle theta [rad]
  /// (0 < theta < pi/2), with transverse distance d_wall [cm] from the beam spot to the wall
  /// along its azimuth.
  MaterialThicknesses after(double z, double theta_rad, double d_wall) const;

  /// Transverse distance from the point (r, 0) of the beam spot to the circle of radius R along
  /// the azimuth psi of the electron: -r cos(psi) + sqrt(R^2 - r^2 sin^2(psi)) [cm].
  static double wall_distance(double R, double r, double psi);
  /// Mean wall distance over a uniform raster disk of radius r_raster and a uniform azimuth
  /// (midpoint n x n grid, as RGC_Targets.mean_wall_distance); R if r_raster <= 0.
  static double mean_wall_distance(double R, double r_raster, int n = rgc::wall_distance_grid);

  const RGCTargetSettings& settings() const { return s_; }
  const std::vector<RGCLayer>& layers() const { return layers_; }
  /// Vertex nodes of the bead column, ordered in z.
  const std::vector<RGCVertexNode>& vertex_nodes() const { return nodes_; }
  /// One node at the middle of the bead column standing for the whole column.
  const RGCVertexNode& center_node() const { return center_; }

  double bath_length() const { return L_; }          ///< [cm]
  double cell_length() const { return L_cell_; }     ///< [cm]
  double beads_begin() const { return beads_z0_; }   ///< upstream end of the bead column [cm]
  double beads_end() const { return beads_z1_; }     ///< downstream end of the bead column [cm]
  double bead_fraction() const { return f_beads_; }  ///< bead volume fraction in the cell
  double effective_raster_radius() const { return r_raster_; }  ///< raster radius after clipping [cm]
  double mean_wall_distance() const { return R_eff_; }          ///< R_eff of this raster [cm]
  /// Polarizable nuclei per unit area of the whole target [mol/cm^2].
  double polarizable_areal_density() const;
  /// Acceptance a(vz) of the vz window for the lab vertex vz [cm].
  double acceptance(double vz_lab) const;
  /// Lab vz of the position z [cm].
  double vz_lab(double z) const { return s_.vz_center + z - 0.5 * L_; }
  /// Multi-line description (layers, radiators, nodes) for the run log.
  std::string summary() const;

 private:
  /// Int_0^z rho/X0 dz' per material (z clipped to [0, L]).
  MaterialThicknesses integral(double z) const;
  void add_layer(double z0, double z1, const std::string& label, const MaterialThicknesses& per_cm,
                 double polarizable_density);
  RGCVertexNode make_node(double z, double dz, int layer) const;

  RGCTargetSettings s_;
  double L_ = 0, L_cell_ = 0, beads_z0_ = 0, beads_z1_ = 0, f_beads_ = 0, r_raster_ = 0, R_eff_ = 0;
  std::vector<RGCLayer> layers_;
  std::vector<RGCVertexNode> nodes_;
  RGCVertexNode center_;
};

/// Gauss-Legendre nodes (ascending) and weights on [-1, 1] (Newton iteration; agrees with
/// numpy.polynomial.legendre.leggauss to ~1e-15).
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w);
/// Standard normal cumulative distribution Phi(u).
double normal_cdf(double u);

}  // namespace rcslacpol::target
