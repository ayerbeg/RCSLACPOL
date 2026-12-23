# program.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: rcslacpol.f (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/driver/program.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The RCSLACPOL program: read the run description, compute every kinematic point, write the
requested outputs (``python -m rcslacpol --help``).

Input: a TOML run file (*.toml, see io/run_file.py and ``--template``) or a legacy Fortran
control file (io/legacy_control_file.py).  With a legacy control file the outputs
test.out/test.top have the format of the 2012 Fortran.

Deliberate deviations from the Fortran (I/O only, documented in the defect list of the
Translation guide), as in the C++ translation:

* B24: for deuteron targets the Fortran result lines end up in a stray fort.10 (Yoni.f
  closes unit 10); here everything goes to the requested output file.
* B14: in high-precision mode the Fortran writes its date header to an unopened unit 10
  (fort.10, with the date truncated by A8); not reproduced.
* More than 499 kinematic points would overwrite the PRINPLOT scratch slot 500 and then
  memory beyond the arrays (B45); here the run stops with an error instead.
* The model tables are checked before the first point (the Fortran stops when it first needs
  a missing table, possibly after a long time).

Every run also writes run_info.toml (resolved configuration + provenance).
"""
import os
import platform
import sys
import time

from . import __version__
from .engine import Engine
from .io import config as cfgmod
from .io.config import ConfigError
from .io.kinematics import load as load_kinematics
from .io.legacy_control_file import is_toml_file, read_legacy_control_file
from .io.run_file import default_output_formats, read_run_file, make_template, to_toml
from .io.writers import RunInfo, join_path, legacy_line, make_writers, write_run_info

PACKAGE_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

USAGE = """\
Usage:
  python -m rcslacpol RUN.toml [--set section.key=value ...] [--fix=ID ...] [--force]
      run the radiative corrections described by a TOML run file
  python -m rcslacpol CONTROL.file [high] [--fix=ID ...] [--model-set=2021] [--force]
      run with a legacy Fortran control file (test.out/test.top as the Fortran)
  python -m rcslacpol --template [FILE]
      write a commented run-file template with every option (default: stdout)
  python -m rcslacpol --convert CONTROL.file [FILE]
      translate a legacy control file into a TOML run file (default: stdout)
  python -m rcslacpol --print-config RUN.toml [--set ...]
      print the complete configuration, defaults included
  python -m rcslacpol --version | --help
Options:
  --set section.key=value  override one setting, e.g. --set models.g2=zero
  --fix=ID                 enable the correction of defect ID (Translation guide; "all" = every one)
  --force                  replace existing output files
  --model-set=2012|2021    structure-function model set (default 2012; also models.model_set)
Model tables are read from run.data_dir, else $RCSLACPOL_DATA, else the current directory if it
holds them, else the data/ folder of the package.
"""


def version_string():
    return (f"rcslacpol (Python) {__version__} (Python translation of RCSLACPOL, 2012 configuration), "
            f"Python {platform.python_version()}")


def _emit(text, path):
    """Writes text to path, or stdout if path is empty; refuses to replace an existing file."""
    if not path:
        sys.stdout.write(text)
        return 0
    if os.path.exists(path):
        print(f"rcslacpol: {path} exists, not replaced", file=sys.stderr)
        return 1
    with open(path, "w") as f:
        f.write(text)
    print(f"rcslacpol: wrote {path}", file=sys.stderr)
    return 0


def _now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def default_data_dir():
    """Directory of the model tables when neither run.data_dir nor $RCSLACPOL_DATA is set:
    the working directory if it holds the tables (as the original program), else the data/
    folder of the package.  A directory "holds the tables" if it contains F2ALLM07.inp1."""
    if os.path.exists("F2ALLM07.inp1"):
        return "."
    return PACKAGE_DATA_DIR


def required_tables(targ):
    """Model tables needed by the 2012 structure-function layer for this target."""
    t = ["F2ALLM07.inp1", "F2ALLM07.inp2", "resaR_fit_final.dat", "resa1p_fit_final.dat", "resa1n_fit_final.dat",
         "resa2p_fit_final.dat", "resa2n_fit_final.dat", "disa1p_fit_param.dat", "disa1p_fit_error.dat",
         "disa1n_fit_param.dat", "disa1n_fit_error.dat"]
    if targ in ("ND3", "LID"):   # deuteron: smearing tables of Yoni.f
        t += ["f00.ful", "f11.ful", "f12.ful", "f21.ful", "f22.ful", "f90.ful", "f99.ful", "yelas.dat"]
    return t


def check_tables(d, targ):
    missing = [f for f in required_tables(targ) if not os.path.exists(join_path(d, f))]
    if missing:
        raise RuntimeError(f"model tables not found in data_dir '{d}': {' '.join(missing)}\n"
                           "  (set run.data_dir in the run file or the environment variable RCSLACPOL_DATA)")


def _error(msg):
    print(f"\n  = = = = =   E R R O R   = = = =\n\n  {msg}\n", file=sys.stderr)
    return 1


def run(input_file="rcslacpol.file", high_precision=False, overwrite=False, fixes=(), overrides=(),
        model_factory=None, model_set=""):
    """Runs the program; returns 0 on success, 1 for an input/output error (message printed).
    ``model_factory``: structure-function model (None = the 2012 model set, see engine.py)."""
    # ---- configuration ----
    warnings = []
    toml_input = is_toml_file(input_file)
    try:
        if toml_input:
            ov = list(overrides) + ([f"models.model_set={model_set}"] if model_set else [])
            cfg = read_run_file(input_file, ov, warnings)
        else:
            if overrides:
                raise RuntimeError(f"--set needs a TOML run file (convert with --convert {input_file})")
            cfg = read_legacy_control_file(input_file, high_precision, warnings)
            if model_set:   # the control file has no such field: the codes are used verbatim
                if model_set not in ("2012", "2021"):
                    raise RuntimeError("--model-set: allowed 2012 or 2021")
                cfg.models.model_set = model_set
                if model_set == "2021":
                    warnings.append("--model-set=2021: the 2021 model set (newSFs.f 1/19/2026, S. Kuhn); "
                                    "validation pending")
    except (ConfigError, RuntimeError, ValueError) as e:
        return _error(str(e))
    cfg.fixes = list(cfg.fixes) + list(fixes)
    if overwrite:
        cfg.run.overwrite = True
    if not cfg.run.output_formats:
        cfg.run.output_formats = default_output_formats()

    print(f" --- RCSLACPOL: input {input_file} ({'TOML run file' if toml_input else 'legacy control file'}) ---")
    for w in warnings:
        print(f" WARNING: {w}")
    data_dir = cfg.run.data_dir or os.environ.get("RCSLACPOL_DATA") or default_data_dir()

    # ---- kinematics, tables, output directory: all checked before the first point ----
    try:
        L = cfg.legacy
        arbitrary = L.poltype == "ARBI" if L.from_control_file else cfg.target.polarization == "arbitrary"
        points = load_kinematics(cfg.kinematics, cfg.rc.x_cut, arbitrary)
        if len(points) >= 500:
            raise RuntimeError("at most 499 kinematic points per run (B45)")
        targ = L.targ if L.from_control_file else cfgmod.legacy_target_code(cfg.target.material)
        check_tables(data_dir, targ)
        if cfg.run.output_dir and cfg.run.output_dir != ".":
            os.makedirs(cfg.run.output_dir, exist_ok=True)
        info = RunInfo()
        info.title = cfg.run.title
        info.output_dir = cfg.run.output_dir
        info.overwrite = cfg.run.overwrite
        info.config_toml = to_toml(cfg)
        info.version = version_string()
        info.started = _now()
        info.data_dir_used = data_dir
        info.internal_peaking = cfg.rc.internal == "peaking"
        info.external_peaking = cfg.rc.external == "peaking"
        info.legacy_target = targ
        info.legacy_poltype = L.poltype if L.from_control_file else cfgmod.legacy_poltype(cfg.target.polarization)
        info.legacy_out_file = cfg.run.legacy_out_file
        info.legacy_top_file = cfg.run.legacy_top_file
        info.plot_x_axis = cfg.run.plot_x_axis
        writers = make_writers(cfg.run.output_formats)
        for w in writers:
            w.begin(info)
        run_info_path = join_path(cfg.run.output_dir, "run_info.toml")
        write_run_info(run_info_path, info, warnings)
    except (RuntimeError, ValueError, OSError) as e:
        return _error(str(e))

    # ---- the calculation ----
    engine = Engine(cfg, data_dir, model_factory)
    if not engine.has_target_integration():
        print(f" WARNING: EXPERIMENT '{engine.experiment}' has no target integration: no RC is computed"
              " (Fortran behaviour reproduced, results are 0/NaN)")
    t_start = time.time()
    legacy_console = cfg.legacy.from_control_file
    if not legacy_console:
        print(" %5s %8s %8s %8s %8s %10s %10s %8s %10s %8s" % ("point", "E", "theta", "x", "Q2", "delta_u",
                                                               "delta_p", "f_rc", "A_rc_add", "time[s]"))
    for i, p in enumerate(points):
        t_point = time.time()
        r = engine.compute(p)
        dt = time.time() - t_point
        if legacy_console:   # FORMAT 11 on the console, as the Fortran
            print(legacy_line(r.legacy))
        else:
            print(" %5d %8.3f %8.3f %8.4f %8.4f %10.5f %10.5f %8.5f %10.6f %8.2f   (%d/%d)"
                  % (r.point, r.E_GeV, r.theta_deg, r.x, r.Q2_GeV2, r.delta_unpol, r.delta_pol, r.f_rc,
                     r.A_rc_additive, dt, i + 1, len(points)))
        sys.stdout.flush()
        for w in writers:
            w.write(r)
    for w in writers:
        w.end()
    total = time.time() - t_start
    write_run_info(run_info_path, info, warnings, f"# finished: {_now()}, {len(points)} points, {total:.1f} s\n")
    files = [f for w in writers for f in w.files()] + [run_info_path]
    print(f" --- done: {len(points)} points in {total:.1f} s; files: {' '.join(files)}")
    return 0


def command_line(argv=None, model_factory=None):
    """The command line (see USAGE); returns the exit code (0 success, 1 input/output error,
    2 usage error)."""
    argv = sys.argv[1:] if argv is None else argv
    pos, mode = [], "run"
    overwrite, fixes, overrides, model_set = False, [], [], ""
    k = 0
    while k < len(argv):
        a = argv[k]
        if a in ("--help", "-h"):
            sys.stdout.write(USAGE)
            return 0
        if a == "--version":
            print(version_string())
            return 0
        if a in ("--template", "--convert", "--print-config"):
            mode = a[2:]
        elif a == "--force":
            overwrite = True
        elif a.startswith("--model-set="):
            model_set = a[len("--model-set="):]
        elif a.startswith("--fix="):
            fixes.append(a[6:])
        elif a == "--set" and k + 1 < len(argv):
            k += 1
            overrides.append(argv[k])
        elif a.startswith("--set="):
            overrides.append(a[6:])
        elif a.startswith("--"):
            print(f"rcslacpol: unknown option {a} (see --help)", file=sys.stderr)
            return 2
        else:
            pos.append(a)
        k += 1
    try:
        if mode == "template":
            return _emit(make_template(), pos[0] if pos else "")
        if mode == "convert":
            if not pos:
                sys.stdout.write(USAGE)
                return 2
            warnings = []
            cfg = read_legacy_control_file(pos[0], False, warnings)
            text = f"# Converted from the legacy control file {pos[0]} by python -m rcslacpol --convert\n"
            for w in warnings:
                text += f"# WARNING: {w}\n"
                print(f"WARNING: {w}", file=sys.stderr)
            text += '# The kinematics file keeps its legacy fixed-column format (format = "legacy").\n'
            return _emit(text + to_toml(cfg), pos[1] if len(pos) > 1 else "")
        if mode == "print-config":
            if not pos:
                sys.stdout.write(USAGE)
                return 2
            warnings = []
            cfg = read_run_file(pos[0], overrides, warnings)
            for w in warnings:
                print(f"WARNING: {w}", file=sys.stderr)
            sys.stdout.write(to_toml(cfg))
            return 0
        input_file = pos[0] if pos and pos[0].strip() else "rcslacpol.file"
        high = len(pos) > 1 and pos[1] == "high"
        return run(input_file, high, overwrite, fixes, overrides, model_factory, model_set)
    except (ConfigError, RuntimeError, ValueError) as e:
        print(f"rcslacpol: {e}", file=sys.stderr)
        return 2
