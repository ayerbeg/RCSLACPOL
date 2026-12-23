# run_file.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""TOML run files: option table, reader, overrides, writer and template.

The option table below is the single definition of every run-file setting: its section,
key, description, legacy name, whether it appears active in the template, and how it is
read from / written to a RunConfig.  Everything else (unknown-key detection, the template,
to_toml) is derived from it.  The schema is the one of the C++ translation (same sections,
keys and spellings), so a run file works with both programs.

Reading uses the standard-library ``tomllib`` (Python >= 3.11); it does not report the line
of a key, so error messages name the key instead.
"""
import math
import tomllib

from . import config as C
from .config import ConfigError


# ------------------------------------------------------------------------------------------
# Formatting helpers (TOML literals)
# ------------------------------------------------------------------------------------------
def fmt_double(x):
    """Shortest decimal representation that reads back to the same double, always with a
    decimal point or an exponent (so TOML sees a float)."""
    if math.isnan(x):
        return "nan"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    for prec in range(1, 18):
        s = "%.*g" % (prec, x)
        if float(s) == x:
            break
    if not any(ch in s for ch in ".eEn"):
        s += ".0"
    return s


def quote(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def fmt_bool(b):
    return "true" if b else "false"


def fmt_string_list(v):
    return "[" + ", ".join(quote(s) for s in v) + "]"


def fmt_double_list(v):
    return "[" + ", ".join(fmt_double(x) for x in v) + "]"


# ------------------------------------------------------------------------------------------
# Typed readers of a TOML value (return (value, error); error "" = ok)
# ------------------------------------------------------------------------------------------
def get_double(v):
    if isinstance(v, bool):
        return None, "expected a number"
    if isinstance(v, (int, float)):
        return float(v), ""
    return None, "expected a number"


def get_string(v):
    return (v, "") if isinstance(v, str) else (None, 'expected a string in "quotes"')


def get_bool(v):
    return (v, "") if isinstance(v, bool) else (None, "expected true or false")


def get_string_list(v):
    if not isinstance(v, list) or not all(isinstance(s, str) for s in v):
        return None, 'expected a list of strings, e.g. ["a", "b"]'
    return list(v), ""


def get_value_list(v):
    """A list of numbers given as [v1, v2, ...] or as {from = a, to = b, step = c}."""
    if isinstance(v, list):
        out = []
        for el in v:
            x, e = get_double(el)
            if e:
                return None, "expected a list of numbers"
            out.append(x)
        return (out, "") if out else (None, "empty list")
    if isinstance(v, dict):
        if set(v) != {"from", "to", "step"}:
            return None, "expected {from = ..., to = ..., step = ...}"
        vals = [get_double(v[k]) for k in ("from", "to", "step")]
        if any(e for _, e in vals):
            return None, "from, to, step must be numbers"
        start, to, step = (x for x, _ in vals)
        if not (step > 0.0) or to < start:
            return None, "need step > 0 and to >= from"
        n_steps = int(math.floor((to - start) / step + 1e-9))
        if n_steps > 100000:
            return None, "too many grid values"
        return [start + float(i) * step for i in range(n_steps + 1)], ""
    return None, "expected a list [..] or {from = .., to = .., step = ..}"


# ------------------------------------------------------------------------------------------
# The option table
# ------------------------------------------------------------------------------------------
class Option:
    """One run-file setting.  ``path`` = (sub-object of RunConfig, attribute)."""

    def __init__(self, section, key, help_text, legacy, active, kind, path=None, choice=None, allowed="",
                 getter=None, setter=None, present=None):
        self.section, self.key, self.help, self.legacy, self.active = section, key, help_text, legacy, active
        self.kind, self.path, self.choice = kind, path, choice
        if choice:
            allowed = " | ".join(C.canonical_values(choice))
        elif kind == "bool":
            allowed = "true | false"
        self.allowed = allowed
        self._get, self._set, self._present = getter, setter, present

    @property
    def name(self):
        return self.section + "." + self.key

    def _obj(self, cfg):
        return getattr(cfg, self.path[0])

    def value(self, cfg):
        return getattr(self._obj(cfg), self.path[1])

    def get(self, cfg):
        """TOML literal of the value."""
        if self._get:
            return self._get(cfg)
        v = self.value(cfg)
        if self.kind in ("string", "choice"):
            return quote(v)
        if self.kind == "bool":
            return fmt_bool(v)
        if self.kind == "double":
            return fmt_double(v)
        if self.kind == "values":
            return fmt_double_list(v)
        raise AssertionError(self.kind)

    def set(self, cfg, v):
        """Sets the value from a TOML value; returns "" or an error message."""
        if self._set:
            return self._set(cfg, v)
        if self.kind == "string":
            x, e = get_string(v)
        elif self.kind == "bool":
            x, e = get_bool(v)
        elif self.kind == "double":
            x, e = get_double(v)
        elif self.kind == "values":
            x, e = get_value_list(v)
        elif self.kind == "choice":
            s, e = get_string(v)
            if e:
                return "expected one of: " + self.allowed
            x = C.parse_choice(self.choice, s)
            if x is None:
                return f'unknown value "{s}" (allowed: {self.allowed})'
        else:
            raise AssertionError(self.kind)
        if e:
            return e
        setattr(self._obj(cfg), self.path[1], x)
        return ""

    def present(self, cfg):
        """Write in to_toml?"""
        if self._present:
            return self._present(cfg)
        if self.kind == "values":
            return bool(self.value(cfg))
        return True


def default_output_formats():
    """Default run.output_formats: the table, plus the PDF plots if matplotlib is available."""
    try:
        import matplotlib  # noqa: F401
        return ["table", "pdf"]
    except ImportError:
        return ["table"]


def _points_get(cfg):
    parts = []
    for p in cfg.kinematics.points:
        s = "[" + fmt_double(p.E_GeV) + ", " + fmt_double(p.Eprime_GeV) + ", " + fmt_double(p.theta_deg)
        if p.x_cut >= 0:
            s += ", " + fmt_double(p.x_cut)
        parts.append(s + "]")
    return "[" + ", ".join(parts) + "]"


def _points_set(cfg, v):
    if not isinstance(v, list):
        return "expected a list of [E, Eprime, theta] lists"
    pts = []
    for el in v:
        if not isinstance(el, list) or len(el) not in (3, 4):
            return "each point must be [E, Eprime, theta(, x_cut)]"
        vals = [-1.0] * 4
        vals[3] = -1.0
        for i, x in enumerate(el):
            d, e = get_double(x)
            if e:
                return "point values must be numbers"
            vals[i] = d
        pts.append(C.InlinePoint(*vals))
    cfg.kinematics.points = pts
    return ""


def _formats_set(cfg, v):
    x, e = get_string_list(v)
    if e:
        return e
    cfg.run.output_formats = x
    return ""


def _fixes_set(cfg, v):
    x, e = get_string_list(v)
    if e:
        return e
    cfg.fixes = x
    return ""


OPTIONS = [
    # ---- [run] ----
    Option("run", "title", "free text written into every output file", "", True, "string", ("run", "title")),
    Option("run", "output_dir", "directory for all output files (created if needed)", "", True, "string",
           ("run", "output_dir")),
    Option("run", "output_formats",
           "files to write: table = results.txt (aligned columns), csv = results.csv,\n"
           "pdf = rc_plots.pdf (matplotlib), root = results.root (TTree, needs the uproot package),\n"
           "legacy = test.out/test.top as the Fortran, legacy_high = <legacy_out_file>.high.\n"
           "Every run also writes run_info.toml (configuration + provenance).",
           "", True, "list", allowed="table | csv | root | pdf | legacy | legacy_high",
           getter=lambda c: fmt_string_list(c.run.output_formats or default_output_formats()),
           setter=_formats_set),
    Option("run", "data_dir",
           "directory with the model tables (*.dat, *.ful, F2ALLM07.inp*);\n"
           "\"\" = environment variable RCSLACPOL_DATA, else the current directory if it holds\n"
           "the tables, else the data/ folder of the package",
           "", False, "string", ("run", "data_dir")),
    Option("run", "overwrite", "replace existing output files (otherwise the run stops)", "", False, "bool",
           ("run", "overwrite")),
    Option("run", "legacy_out_file", "file name of the legacy main table", "FILENAME2", False, "string",
           ("run", "legacy_out_file")),
    Option("run", "legacy_top_file", "file name of the legacy cross-section table", "FILENAME3", False, "string",
           ("run", "legacy_top_file")),
    Option("run", "plot_x_axis",
           "abscissa of the plots in rc_plots.pdf;\n"
           "auto = W if most points have W < 2 GeV (resonance region), else x",
           "", False, "string", ("run", "plot_x_axis"), allowed="auto | x | W"),
    # ---- [target] ----
    Option("target", "material", "polarized target (NH3 = proton, ND3/LiD = deuteron, 3He, neutron)", "TARG",
           True, "choice", ("target", "material"), choice="material"),
    Option("target", "polarization", "direction of the target polarization", "POLTYPE", True, "choice",
           ("target", "polarization"), choice="polarization"),
    Option("target", "spin_polar_deg", "polarization 'arbitrary': angle of the spin to the beam [deg]", "TS_ALPHA",
           False, "double", ("target", "spin_polar_deg")),
    Option("target", "spin_azimuth_deg", "polarization 'arbitrary': azimuth of the spin [deg]", "TS_BETA", False,
           "double", ("target", "spin_azimuth_deg")),
    Option("target", "fermi_momentum_GeV",
           "Fermi momentum k_F of the nucleus, used by quasielastic_suppression = tsai, deforest and\n"
           "van_orden (ND3, LiD, 3He); with k_F = 0, tsai and deforest suppress nothing.\n"
           "The Fortran control file suggests 0.050 for ND3 and 0.170 for 3He (\"guesses\")", "PFERMI", False,
           "double", ("target", "fermi_momentum_GeV")),
    # ---- [geometry] ----
    Option("geometry", "model",
           "target + spectrometer material model giving the radiator thicknesses t_b, t_a;\n"
           "fixed = use t_before_X0, t_after_X0 below; none = no calculation at all (B43)",
           "EXPERIMENT", True, "choice", ("geometry", "model"), choice="geometry"),
    Option("geometry", "vertex_sampling",
           "E143, E155, EG1a, EG1b: vertex at the target centre, 10 steps along z, raster disc,\n"
           "or z steps x raster (the radiated cross sections are averaged over the vertices)",
           "EXPERIMENT(6:6)", True, "choice", ("geometry", "vertex_sampling"), choice="vertex_sampling"),
    Option("geometry", "t_before_X0", "model 'fixed': radiator before the vertex [radiation lengths]", "", False,
           "double", ("geometry", "t_before_X0")),
    Option("geometry", "t_after_X0", "model 'fixed': radiator after the vertex [radiation lengths]", "", False,
           "double", ("geometry", "t_after_X0")),
    Option("geometry", "radiator_Z", "model 'fixed': Z of the radiator used in the external RC", "", False,
           "double", ("geometry", "radiator_Z")),
    # ---- [radiative_correction] ----
    Option("radiative_correction", "internal",
           "internal RC: peaking approximation (Kukhto-Shumeiko Eq. 27) or exact (Eq. 14)", "INTPEAKING", True,
           "choice", ("rc", "internal"), choice="internal"),
    Option("radiative_correction", "external",
           "external RC: peaking approximation or full integration (full is ~100x slower)", "EXTPEAKING", True,
           "choice", ("rc", "external"), choice="external"),
    Option("radiative_correction", "external_code", "external-RC code: externnew.f (nominal) or the older extern.f",
           "IEXTERNAL", False, "choice", ("rc", "external_code"), choice="external_code"),
    Option("radiative_correction", "multi_soft_photons", "exponentiate multiple soft-photon emission", "MULTISOFT",
           False, "bool", ("rc", "multi_soft_photons")),
    Option("radiative_correction", "beam_depolarization",
           "include the beam depolarization by bremsstrahlung in the external RC", "DEPOL (fixed)", False, "bool",
           ("rc", "beam_depolarization")),
    Option("radiative_correction", "x_cut",
           "radiative dilution f_rc: radiation from x' > x_cut counts as tail;\n"
           "x_cut >= 1 skips f_rc (per-point value possible in the kinematics table)",
           "XCUT (kinematics file)", False, "double", ("rc", "x_cut")),
    # ---- [models] ----
    Option("models", "model_set",
           "structure-function model set: the 2012 RCSLACPOL code, or the 2021 one (newer F1/F2\n"
           "fits, 2021 proton A1 fit; S. Kuhn 2026, validation pending)",
           "(newSFs.f version)", False, "choice", ("models", "model_set"), choice="model_set"),
    Option("models", "unpolarized",
           "F1, F2: Christy-Bosted 2009 with the resonance R table, without it, or the 'dr' version;\n"
           "model_set 2021 also: CB07 (Christy-Bosted 2007), CK14 (Christy-Kalantarians 2014, p/n/d),\n"
           "Christy21 (Christy et al. 2021, p/n/d)", "SFchoice",
           True, "choice", ("models", "unpolarized"), choice="unpolarized"),
    Option("models", "old_fits_above_Q2_11",
           "model_set 2021, CB07/CB09*: above Q2 = 11 GeV2 the 2007/2009 deuteron resonance fits vanish;\n"
           "dis_only = DIS model alone there (agreed fix), unprotected = the 2021 file as received (B55)",
           "-", False, "choice", ("models", "old_fits_above_Q2_11"), choice="old_fits_above_Q2_11"),
    Option("models", "unpolarized_variation", "systematic variation of F1/F2: F2 + its error, or R - its error",
           "SFchoice", False, "choice", ("models", "unpolarized_variation"), choice="unpolarized_variation"),
    Option("models", "suppress_resonances", "suppress the resonance region in F1/F2", "NORES", False, "bool",
           ("models", "suppress_resonances")),
    Option("models", "resonance_asymmetry",
           "resonance A1/A2 from column 3 (nominal) or the alternative columns 1, 2 of resa*_fit_final.dat",
           "AsymChoice", False, "choice", ("models", "resonance_asymmetry"), choice="resonance_asymmetry"),
    Option("models", "dis_A1",
           "DIS A1 fit (sek_me: Teama/Guler/Kuhn 2007; sek_2021: 2021 proton fit,\n"
           "model_set 2021 only, neutron A1 = 0)", "IA1", True, "string",
           ("models", "dis_A1"), allowed="sek_me | sek_2021"),
    Option("models", "dis_A1_variation", "one-sigma variation of the DIS A1 fit", "IA1", False, "choice",
           ("models", "dis_A1_variation"), choice="dis_A1_variation"),
    Option("models", "g2", "g2 (A2) in the DIS region", "IPOL", True, "choice", ("models", "g2"), choice="g2"),
    Option("models", "quasielastic_suppression", "Pauli suppression of the quasi-elastic peak", "IPAULI", True,
           "choice", ("models", "quasielastic_suppression"), choice="quasielastic_suppression"),
    # ---- [systematics] ----
    Option("systematics", "radiator_scale", "factor on t_b and t_a (TARGNEG = 0.95, TARGPOS = 1.05)",
           "TARGNEG/TARGPOS", False, "double", ("systematics", "radiator_scale")),
    Option("systematics", "external_soft_cut_GeV", "soft cut Delta of the external RC [GeV]", "DELTEST (0.05)",
           False, "double", ("systematics", "external_soft_cut_GeV")),
    Option("systematics", "external_Z", "> 0: Z used in the external RC instead of the geometry's", "ZTEST (1)",
           False, "double", ("systematics", "external_Z")),
    # ---- [numerics] ----
    Option("numerics", "integration_tolerance",
           "relative accuracy of the internal-RC integrals (adaptive Simpson: inelastic and\n"
           "elastic tails).  Original value 1e-4 (\"DO NOT CHANGE\").  Smaller values are slower\n"
           "but more accurate.  The external-RC integrals have fixed tolerances",
           "EPS", False, "double", ("numerics", "integration_tolerance")),
    Option("numerics", "ode_first_step",
           "not used: kept for the legacy control-file format (the older external code\n"
           "has a fixed first Runge-Kutta step of 0.01)", "H1", False, "double", ("numerics", "ode_first_step")),
    Option("numerics", "ode_min_step", "not used: kept for the legacy control-file format (fixed 1e-30)", "HMIN",
           False, "double", ("numerics", "ode_min_step")),
    # ---- [fixes] ----
    Option("fixes", "enable",
           "corrections of defects of the original code to switch on (defect ids of the Translation guide:\n"
           "B02 B03 B18 B22 B23 B25 B26 B28 B32 B33 B38, or \"all\"); [] = original behaviour.\n"
           "On the command line: --fix=ID",
           "", False, "list", getter=lambda c: fmt_string_list(c.fixes), setter=_fixes_set),
    # ---- [kinematics] ----
    Option("kinematics", "file",
           "kinematics table: columns named in the first '#' line, e.g.\n"
           "  # E_GeV  Eprime_GeV  theta_deg  [x_cut]  [phi_deg]\n"
           "or (E_GeV, x, Q2_GeV2), (E_GeV, W_GeV, Q2_GeV2), (E_GeV, theta_deg, x or W_GeV);\n"
           "or a legacy fixed-column kine.dat",
           "FILENAME1", True, "string", ("kinematics", "file"), present=lambda c: bool(c.kinematics.file)),
    Option("kinematics", "format", "auto = table if the file starts with '#', else legacy", "", False, "choice",
           ("kinematics", "format"), choice="kinematics_format"),
    Option("kinematics", "points",
           "instead of a file: list of [E_GeV, Eprime_GeV, theta_deg] or [E, E', theta, x_cut]", "", False, "list",
           getter=_points_get, setter=_points_set, present=lambda c: bool(c.kinematics.points)),
    Option("kinematics.grid", "beam_energy_GeV",
           "instead of a file: grid of all combinations, e.g.\n"
           "beam_energy_GeV = [5.7], theta_deg = [15.0, 20.0],\n"
           "x = {from = 0.1, to = 0.9, step = 0.05}   (or Eprime_GeV, or W_GeV)",
           "", False, "values", ("kinematics", "grid_beam_energy_GeV")),
    Option("kinematics.grid", "theta_deg", "scattering angles [deg]", "", False, "values",
           ("kinematics", "grid_theta_deg")),
    Option("kinematics.grid", "Eprime_GeV", "scattered energies [GeV]", "", False, "values",
           ("kinematics", "grid_Eprime_GeV")),
    Option("kinematics.grid", "x", "Bjorken x values", "", False, "values", ("kinematics", "grid_x")),
    Option("kinematics.grid", "W_GeV", "invariant masses W [GeV]", "", False, "values", ("kinematics", "grid_W_GeV")),
]

SECTION_ORDER = ["run", "target", "geometry", "radiative_correction", "models", "systematics", "numerics",
                 "fixes", "kinematics", "kinematics.grid"]

# Keys that were renamed after run files had been written: "section.old_key" -> new key.
# They are still accepted, with a warning.
RENAMED = {"numerics.ode_tolerance": "integration_tolerance"}   # 2026-12-11: it is also the QUADMO tolerance


def find_option(section, key):
    for o in OPTIONS:
        if o.section == section and o.key == key:
            return o
    return None


def _find_renamed(section, key):
    old = section + "." + key
    if old in RENAMED:
        return find_option(section, RENAMED[old]), \
            f"'{old}' is now called '{section}.{RENAMED[old]}' (old name accepted)"
    return None, ""


def _distance(a, b):
    """Edit distance, for "did you mean" suggestions."""
    prev = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return prev[len(b)]


def _suggestion(name):
    best, bd = "", 1000
    for o in OPTIONS:
        d = _distance(name, o.name)
        if d < bd:
            bd, best = d, o.name
    return f" (did you mean '{best}'?)" if bd <= 4 else ""


def _read_section(section, tbl, cfg, errors, warnings):
    for key, node in tbl.items():
        if section == "kinematics" and key == "grid":
            if isinstance(node, dict):
                _read_section("kinematics.grid", node, cfg, errors, warnings)
            else:
                errors.append("kinematics.grid must be a table")
            continue
        o = find_option(section, key)
        if o is None:
            o, note = _find_renamed(section, key)
            if o is not None:
                warnings.append(note)
        if o is None:
            errors.append(f"unknown key '{section}.{key}'" + _suggestion(section + "." + key))
            continue
        e = o.set(cfg, node)
        if e:
            errors.append(f"{o.name}: {e}")


def _read_document(doc, cfg, errors, warnings):
    for section, node in doc.items():
        if section not in SECTION_ORDER or section == "kinematics.grid":
            best = min(SECTION_ORDER, key=lambda s: _distance(section, s))
            hint = f" (did you mean '{best}'?)" if _distance(section, best) <= 3 else ""
            errors.append(f"unknown section '{section}'" + hint)
            continue
        if not isinstance(node, dict):
            errors.append(f"'{section}' must be a section [{section}]")
            continue
        _read_section(section, node, cfg, errors, warnings)


def _fail(what, errors):
    raise ConfigError(what + "".join("\n  - " + e for e in errors))


def apply_overrides(cfg, overrides):
    """Applies ``section.key=value`` overrides (value in TOML syntax; a bare word that is not
    valid TOML is taken as a string)."""
    errors = []
    for ov in overrides:
        eq = ov.find("=")
        dot = ov.rfind(".", 0, eq) if eq >= 0 else -1
        if eq < 0 or dot <= 0:
            errors.append(f"override '{ov}' is not of the form section.key=value")
            continue
        section, key, value = ov[:dot], ov[dot + 1:eq], ov[eq + 1:]
        o = find_option(section, key)
        if o is None:
            o, _ = _find_renamed(section, key)   # old names also accepted on the command line
        if o is None:
            errors.append(f"override: unknown key '{section}.{key}'" + _suggestion(section + "." + key))
            continue
        try:
            v = tomllib.loads("v = " + value)["v"]
        except tomllib.TOMLDecodeError:
            v = tomllib.loads("v = " + quote(value))["v"]
        e = o.set(cfg, v)
        if e:
            errors.append(f"override {o.name}: {e}")
    if errors:
        _fail("invalid override(s):", errors)


def read_run_file(path, overrides=(), warnings=None):
    """Reads and checks a TOML run file; returns a RunConfig.  Raises ConfigError."""
    if warnings is None:
        warnings = []
    cfg = C.RunConfig()
    try:
        with open(path, "rb") as f:
            doc = tomllib.load(f)
    except OSError as e:
        raise ConfigError(f"{path}: {e.strerror}") from None
    except tomllib.TOMLDecodeError as e:
        raise ConfigError(f"{path}: {e}") from None
    errors = []
    _read_document(doc, cfg, errors, warnings)
    if errors:
        _fail(f"{path}: invalid run file:", errors)
    apply_overrides(cfg, overrides)
    verr = C.validate(cfg, warnings)
    if verr:
        _fail(f"{path}: inconsistent settings:", verr)
    return cfg


def to_toml(cfg):
    """The complete configuration as TOML text (defaults included)."""
    s = ""
    for sec in SECTION_ORDER:
        body = "".join(f"{o.key} = {o.get(cfg)}\n" for o in OPTIONS if o.section == sec and o.present(cfg))
        if body:
            s += f"\n[{sec}]\n" + body
    return s


def make_template():
    """A commented run-file template with every option."""
    d = C.RunConfig()   # all defaults
    d.kinematics.file = "kinematics.dat"
    s = ("# RCSLACPOL run file (TOML format).\n"
         "#   [section]         starts a group of settings\n"
         "#   key = value       text in \"quotes\", numbers like 0.99 or 1e-4, true/false,\n"
         "#                     lists in [ ... ];  everything after '#' is a comment.\n"
         "# Active lines are the settings most runs need.  Lines '# key = value' show the\n"
         "# other settings at their default value: remove the '#' to change one.\n"
         "# Each setting is described above it; [legacy: X] = name in the old control file.\n"
         "# Run with:  python -m rcslacpol this_file.toml   (--set section.key=value overrides a setting)\n")
    for sec in SECTION_ORDER:
        s += f"\n[{sec}]\n"
        first = True
        for o in OPTIONS:
            if o.section != sec:
                continue
            if not first:
                s += "\n"
            first = False
            for line in o.help.split("\n"):
                s += "# " + line + "\n"
            if o.allowed and o.allowed != "true | false":
                s += "#   allowed: " + o.allowed + "\n"
            if o.legacy:
                s += "#   [legacy: " + o.legacy + "]\n"
            value = o.get(d)
            if sec == "kinematics.grid":
                value = "[]"
            if o.section == "kinematics" and o.key == "points":
                value = "[[5.7, 2.0, 15.0], [5.7, 2.5, 15.0]]"
            if o.section == "geometry" and o.key == "model":
                value = '"EG1b"'
            s += ("" if o.active else "# ") + o.key + " = " + value + "\n"
    return s
