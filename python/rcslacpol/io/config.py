# config.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Complete, typed description of one RCSLACPOL run.

A RunConfig is produced either from a TOML run file (io/run_file.py) or from a legacy
Fortran control file (io/legacy_control_file.py), and it is the only thing the engine needs
to set up the calculation.  Names say what a quantity is; units are in the field names
(_GeV, _deg, _X0).  The meaning of every setting, its default and its legacy (Fortran)
equivalent are listed once, in the option table of io/run_file.py, which is also used to
read and check run files, to write the commented template (``python -m rcslacpol
--template``) and the run record.  Same schema as the C++ translation: a run file works with
both.

Choices are stored as their canonical spelling (a str); every choice has a table below
listing the canonical name first and then accepted aliases (case-insensitive).
"""
from dataclasses import dataclass, field


class ConfigError(Exception):
    """Invalid run file, override or settings."""


# ---- choices: canonical name first, then aliases (mostly the legacy Fortran spellings) ----
CHOICES = {
    "material": [("NH3", "NH3"), ("ND3", "ND3"), ("LiD", "LiD"), ("3He", "3He"), ("neutron", "neutron"),
                 ("3He", "HE3"), ("neutron", "NEU")],
    "polarization": [("longitudinal", "longitudinal"), ("transverse", "transverse"), ("arbitrary", "arbitrary"),
                     ("longitudinal", "LONG"), ("transverse", "TRAN"), ("arbitrary", "ARBI")],
    "geometry": [(n, n) for n in ("E80", "E130", "E142", "E143", "E154", "E155", "EG1a", "EG1b", "fixed", "none")],
    "vertex_sampling": [(n, n) for n in ("center", "z_scan", "raster", "z_scan_raster")],
    "internal": [(n, n) for n in ("peaking", "exact")],
    "external": [(n, n) for n in ("peaking", "full")],
    "external_code": [(n, n) for n in ("externnew", "extern")],
    "model_set": [(n, n) for n in ("2012", "2021")],
    # CB07, CK14, Christy21: 2021 model set only (SFchoice 10, 20-22, 23-25)
    "unpolarized": [(n, n) for n in ("CB09", "CB09_noRtable", "CB09_dr", "CB07", "CK14", "Christy21")],
    "old_fits_above_Q2_11": [(n, n) for n in ("dis_only", "unprotected")],
    "unpolarized_variation": [(n, n) for n in ("nominal", "F2_error", "R_error")],
    "resonance_asymmetry": [(n, n) for n in ("nominal", "A1_column2", "A1_column1", "A2_column2", "A2_column1")],
    "dis_A1_variation": [(n, n) for n in ("nominal", "plus_1sigma", "minus_1sigma")],
    "g2": [(n, n) for n in ("wandzura_wilczek", "ww_plus_twist3", "ww_plus_twist3_q2", "zero", "A2_zero",
                            "A_perp_zero", "soffer_limit")],
    "quasielastic_suppression": [(n, n) for n in ("stein", "tsai", "deforest", "van_orden", "none")],
    "kinematics_format": [(n, n) for n in ("auto", "table", "legacy")],
}


def canonical_values(kind):
    """The canonical names of a choice, in order."""
    out = []
    for canon, _ in CHOICES[kind]:
        if canon not in out:
            out.append(canon)
    return out


def parse_choice(kind, name):
    """Canonical name for ``name`` (case-insensitive), or None if not allowed."""
    low = name.lower()
    for canon, spelling in CHOICES[kind]:
        if spelling.lower() == low:
            return canon
    return None


# enumerations whose position is a Fortran code
VERTEX_SAMPLING_CODE = {"center": 1, "z_scan": 2, "raster": 3, "z_scan_raster": 4}
G2_CODE = {n: i + 1 for i, n in enumerate(canonical_values("g2"))}                     # IPOL 1..7
QE_SUPPRESSION_CODE = {n: i + 1 for i, n in enumerate(canonical_values("quasielastic_suppression"))}  # IPAULI 1..5


@dataclass
class RunSettings:
    title: str = ""
    output_dir: str = "."
    output_formats: list = field(default_factory=list)   # table, csv, root, pdf, legacy, legacy_high
    data_dir: str = ""                    # "" = $RCSLACPOL_DATA, else the search of program.py
    overwrite: bool = False               # allow existing output files to be replaced
    legacy_out_file: str = "test.out"
    legacy_top_file: str = "test.top"
    plot_x_axis: str = "auto"             # "auto", "x" or "W" for the plots


@dataclass
class TargetSettings:
    material: str = "NH3"
    polarization: str = "longitudinal"
    spin_polar_deg: float = 0.0          # angle of the target spin to the beam (arbitrary only)
    spin_azimuth_deg: float = 0.0        # azimuth of the target spin (arbitrary only)
    fermi_momentum_GeV: float = 0.0      # k_F for the tsai, deforest and van_orden q.e. suppression


@dataclass
class GeometrySettings:
    model: str = "none"
    vertex_sampling: str = "center"
    t_before_X0: float = 0.0   # fixed geometry: radiator before the vertex [rad. lengths]
    t_after_X0: float = 0.0    # fixed geometry: radiator after the vertex [rad. lengths]
    radiator_Z: float = 7.0    # fixed geometry: Z used in the external RC


@dataclass
class RcSettings:
    internal: str = "peaking"
    external: str = "peaking"
    external_code: str = "externnew"
    multi_soft_photons: bool = False
    beam_depolarization: bool = True
    x_cut: float = 0.99   # default per-point x_cut (definition of f_rc)


@dataclass
class ModelSettings:
    model_set: str = "2012"              # "2012" (default) or "2021" (models/sf2021.py)
    unpolarized: str = "CB09"
    old_fits_above_Q2_11: str = "dis_only"   # 2021 set, codes 10-19 above Q2 = 11 (defect B55)
    unpolarized_variation: str = "nominal"
    suppress_resonances: bool = False
    resonance_asymmetry: str = "nominal"
    dis_A1: str = "sek_me"               # or "sek_2021" (2021 set, proton only)
    dis_A1_variation: str = "nominal"
    g2: str = "wandzura_wilczek"
    quasielastic_suppression: str = "tsai"


@dataclass
class SystematicsSettings:
    radiator_scale: float = 1.0          # factor on t_b and t_a
    external_soft_cut_GeV: float = 0.01  # Delta of the external RC
    external_Z: float = 0.0              # > 0: overrides the Z of the geometry


@dataclass
class NumericsSettings:
    integration_tolerance: float = 1.0e-4   # QUADMO and ODEINT accuracy (Fortran EPS)
    ode_first_step: float = 0.01
    ode_min_step: float = 1.0e-30


@dataclass
class InlinePoint:
    """One explicitly listed kinematic point (E, E', theta [, x_cut]); x_cut < 0: default."""
    E_GeV: float = 0.0
    Eprime_GeV: float = 0.0
    theta_deg: float = 0.0
    x_cut: float = -1.0


@dataclass
class KinematicsSettings:
    file: str = ""
    format: str = "auto"
    points: list = field(default_factory=list)   # InlinePoint
    # grid: all combinations of beam energy x angle x (one of E', x, W)
    grid_beam_energy_GeV: list = field(default_factory=list)
    grid_theta_deg: list = field(default_factory=list)
    grid_Eprime_GeV: list = field(default_factory=list)
    grid_x: list = field(default_factory=list)
    grid_W_GeV: list = field(default_factory=list)


@dataclass
class LegacySettings:
    """Legacy-only switches kept so that a legacy control file is reproduced exactly (they
    are echoed but have no effect in the 2012 code, defect B47).  When read from a legacy
    control file the raw codes are used by the engine (so even invalid codes, e.g.
    SFchoice = 1, reproduce the Fortran exactly); the typed settings then hold the nearest
    valid equivalent (used by --convert, with a warning)."""
    from_control_file: bool = False
    iffmod: int = 22
    ipolres: int = 1
    nmc: bool = True
    bodek1: bool = False
    error: bool = False
    targneg: bool = False
    targpos: bool = False
    deltest: bool = False
    ztest: bool = False
    targ: str = ""
    poltype: str = ""
    experiment: str = ""   # A3, A4, A6 fields as read
    sf_choice: int = 11
    asym_choice: int = 11
    ia1: int = 4
    ipol: int = 1
    ipauli: int = 2
    iexternal: int = 2


@dataclass
class RunConfig:
    run: RunSettings = field(default_factory=RunSettings)
    target: TargetSettings = field(default_factory=TargetSettings)
    geometry: GeometrySettings = field(default_factory=GeometrySettings)
    rc: RcSettings = field(default_factory=RcSettings)
    models: ModelSettings = field(default_factory=ModelSettings)
    systematics: SystematicsSettings = field(default_factory=SystematicsSettings)
    numerics: NumericsSettings = field(default_factory=NumericsSettings)
    fixes: list = field(default_factory=list)   # defect ids of the corrections to enable
    kinematics: KinematicsSettings = field(default_factory=KinematicsSettings)
    legacy: LegacySettings = field(default_factory=LegacySettings)


# ---- legacy codes ------------------------------------------------------------------------
def legacy_sf_choice(m):
    """SFchoice = 11 + 3*(base model) + (variation): 11-13 CB09, 14-16 without the R table,
    17-19 the "dr" version of Christy-Bosted (newSFs.f, comment block of F1F2new)."""
    # 2021 model set: 10 CB07 (no variations), 20-22 CK14, 23-25 Christy21
    if m.unpolarized == "CB07":
        return 10
    base = {"CB09": 11, "CB09_noRtable": 14, "CB09_dr": 17, "CK14": 20}.get(m.unpolarized, 23)
    var = {"nominal": 0, "F2_error": 1}.get(m.unpolarized_variation, 2)
    return base + var


def legacy_asym_choice(m):
    """G1G2new: AsymChoice 11-13 -> A1 column 14-AsymChoice, 14-15 -> A2 column 16-AsymChoice."""
    return {"nominal": 11, "A1_column2": 12, "A1_column1": 13, "A2_column2": 14, "A2_column1": 15}.get(
        m.resonance_asymmetry, 11)


def legacy_ia1(m):
    """IA1 4-6 (sek_me) or 7-9 (sek_2021): nominal, +1 sigma, -1 sigma."""
    base = 7 if m.dis_A1 == "sek_2021" else 4
    return base + {"nominal": 0, "plus_1sigma": 1}.get(m.dis_A1_variation, 2)


def legacy_target_code(material):
    return {"NH3": "NH3", "ND3": "ND3", "LiD": "LID", "3He": "HE3", "neutron": "NEU"}.get(material, "NH3")


def legacy_poltype(polarization):
    return {"longitudinal": "LONG", "transverse": "TRAN", "arbitrary": "ARBI"}.get(polarization, "LONG")


def legacy_experiment(g):
    """EXPERIMENT string, e.g. "E143_2", "EG1B_1", "E142", "NONE" (fixed -> "FIXED"), CHARACTER*6."""
    mode = str(VERTEX_SAMPLING_CODE[g.vertex_sampling])
    s = {"E80": "E80", "E130": "E130", "E142": "E142", "E154": "E154", "E143": "E143_" + mode,
         "E155": "E155_" + mode, "EG1a": "EG1A_" + mode, "EG1b": "EG1B_" + mode, "fixed": "FIXED",
         "none": "NONE"}[g.model]
    return (s + " " * 6)[:6]


# ---- validation --------------------------------------------------------------------------
OUTPUT_FORMATS = ("table", "csv", "root", "pdf", "legacy", "legacy_high")


def validate(c, warnings):
    """Consistency checks; returns a list of error messages (empty = valid) and appends
    warnings (valid but suspicious settings) to ``warnings``."""
    err = []
    g = c.geometry
    sampled = g.model in ("E143", "E155", "EG1a", "EG1b")
    if not sampled and g.vertex_sampling != "center":
        warnings.append("geometry.vertex_sampling is only used by E143, E155, EG1a, EG1b")
    if g.model == "fixed":
        if not (g.t_before_X0 >= 0.0) or not (g.t_after_X0 > 0.0):
            err.append("geometry 'fixed' needs t_before_X0 >= 0 and t_after_X0 > 0")
        if not (g.radiator_Z > 0.0):
            err.append("geometry.radiator_Z must be > 0")
    if g.model == "none":
        warnings.append("geometry 'none': as in the Fortran, nothing is calculated for the points (defect B43)")
    if c.target.polarization != "arbitrary" and (c.target.spin_polar_deg != 0.0 or c.target.spin_azimuth_deg != 0.0):
        warnings.append("target spin angles are only used for polarization = 'arbitrary'")
    if c.models.quasielastic_suppression == "van_orden":
        if not (c.target.fermi_momentum_GeV > 0.0):
            err.append("quasielastic_suppression 'van_orden' needs target.fermi_momentum_GeV > 0")
        if c.target.material in ("NH3", "neutron"):
            warnings.append("van_orden suppression is initialised only for ND3, LiD and 3He targets")
    # Tsai and de Forest-Walecka suppression also use k_F (newSFs.f PAULI_SUPPnew): with
    # k_F = 0 they silently do nothing for the nuclear targets that have a quasi-elastic peak.
    nuclear = c.target.material in ("ND3", "LiD", "3He")
    if nuclear and not (c.target.fermi_momentum_GeV > 0.0) and c.models.quasielastic_suppression in ("tsai", "deforest"):
        warnings.append("target.fermi_momentum_GeV = 0: the 'tsai'/'deforest' Pauli suppression of the "
                        "quasi-elastic peak does nothing (as the Fortran with PFERMI = 0)")
    if not (c.rc.x_cut > 0.0):
        err.append("radiative_correction.x_cut must be > 0")
    if c.rc.x_cut >= 1.0:
        warnings.append("x_cut >= 1: f_rc is not computed (the Fortran then prints a stale value, B15)")
    if not (c.systematics.radiator_scale > 0.0):
        err.append("systematics.radiator_scale must be > 0")
    if not (c.systematics.external_soft_cut_GeV > 0.0):
        err.append("systematics.external_soft_cut_GeV must be > 0")
    if c.systematics.external_Z < 0.0:
        err.append("systematics.external_Z must be >= 0")
    n = c.numerics
    if not (n.integration_tolerance > 0.0) or not (n.ode_first_step > 0.0) or not (n.ode_min_step > 0.0):
        err.append("numerics: all values must be > 0")
    # ---- model set (2012 / 2021) ----
    m = c.models
    new_unpol = m.unpolarized in ("CB07", "CK14", "Christy21")
    if m.dis_A1 not in ("sek_me", "sek_2021"):
        err.append("models.dis_A1: allowed 'sek_me' or 'sek_2021'")
    if m.model_set == "2012":
        if new_unpol:
            err.append(f"models.unpolarized '{m.unpolarized}' needs models.model_set = \"2021\"")
        if m.dis_A1 == "sek_2021":
            err.append("models.dis_A1 'sek_2021' needs models.model_set = \"2021\"")
    else:
        warnings.append('models.model_set = "2021": translated from files S. Kuhn is still completing; '
                        "numerical validation pending (docs/KUHN_2026_FILES.md)")
        if m.unpolarized == "CB07" and m.unpolarized_variation != "nominal":
            err.append("models.unpolarized 'CB07' (SFchoice 10) has no unpolarized_variation")
        if m.unpolarized in ("CK14", "Christy21") and c.target.material == "3He":
            err.append(f"models.unpolarized '{m.unpolarized}' exists only for p and n: 3He would get "
                       "F1 = F2 = 0 (use CB07 or CB09*)")
        if m.dis_A1 == "sek_2021" and c.target.material != "NH3":
            warnings.append("models.dis_A1 'sek_2021' is a proton fit only: the neutron DIS A1 is 0 "
                            "(no 2021 neutron fit exists), +- a stale error for the variations")
    if c.run.plot_x_axis not in ("x", "W", "auto"):
        err.append("run.plot_x_axis must be 'auto', 'x' or 'W'")
    for f in c.run.output_formats:
        if f not in OUTPUT_FORMATS:
            err.append(f"run.output_formats: unknown format '{f}' (allowed: {', '.join(OUTPUT_FORMATS)})")
    k = c.kinematics
    sources = bool(k.file) + bool(k.points) + bool(k.grid_beam_energy_GeV)
    if sources == 0:
        err.append("kinematics: give a file, a list of points or a grid")
    if sources > 1:
        err.append("kinematics: give only one of file, points, grid")
    if k.grid_beam_energy_GeV:
        third = bool(k.grid_Eprime_GeV) + bool(k.grid_x) + bool(k.grid_W_GeV)
        if not k.grid_theta_deg or third != 1:
            err.append("kinematics.grid: needs beam_energy_GeV, theta_deg and exactly one of Eprime_GeV, x, W_GeV")
    return err
