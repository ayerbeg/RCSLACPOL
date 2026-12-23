#!/usr/bin/env python3
# run_legacy_cases.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Regression test against the Fortran: runs the Python program on the legacy control files
of the Fortran reference package and compares test.out / test.top / test.out.high with the
outputs of the Fortran: legacy_reference/ (2021 model set, the default; outputs of the 2021
build of fortran/) or legacy_reference_2012/ (--models 2012; outputs of the original 2012
Fortran).

    python3 tests/regression/run_legacy_cases.py              quick set
    python3 tests/regression/run_legacy_cases.py all          every case (many hours, see below)
    python3 tests/regression/run_legacy_cases.py CASE ...     the named cases (legacy_cases/CASE.file)
    options:  --jobs N        cases run in parallel (default 1)
              --runs DIR      directory for the run folders (default tests/regression/runs)
              --models M      model set, 2021 (default) or 2012: passed to the program as
                              --model-set=M and selects the references

Each case runs in a new folder runs/<date-time>-<models>/<case>, which is kept.  The model tables are
those of the package (rcslacpol/data) overlaid with the padded neutron A1 fit of tests/data
(see tests/data/README.md), copied once to runs/<date-time>/data.

Comparison.  The Python computes in double precision where the Fortran uses some REAL*4
constants (as the C++ v0.2, Translation guide, "Precision"), so a printed digit can differ.
Every output file is first compared byte by byte; if it differs, each number is compared
and the difference is expressed in units of the last printed digit:

* identical            the files are the same byte for byte;
* last digit           every differing number differs by at most one unit of its last digit
                       (rounding of a value that differs at the 1e-7 level);
* known deviation      larger differences in a case listed in KNOWN_DEVIATIONS, within the
                       documented bound: ill-conditioned points where a 1e-7 change of the
                       input moves a printed value by more than its last digit.  The Python
                       outputs of these cases are byte-identical to those of the C++ v0.2;
* DIFFERS              anything else (more lines, text, larger differences): listed in detail.

The test fails only for DIFFERS.  Running times of the full set on one core of a 2020s PC:
quick set ~1.5 h; "all" adds e143_2, e143_4, e155_2, e155_4, eg1b_4, e142_he3, e154_he3
(each 10-60 min), eg1b_1_full (~2 h) and nd3_eg1b (~5 h).
"""
import math
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
PYROOT = os.path.dirname(os.path.dirname(HERE))
CASES_DIR = os.path.join(HERE, "legacy_cases")
REF_DIRS = {"2021": os.path.join(HERE, "legacy_reference"),
            "2012": os.path.join(HERE, "legacy_reference_2012")}

QUICK = ("shipped eg1b_nh3 e155_nh3 e155_nh3_high nd3_short e143_1 e155_1_arbi e155_1_tran "
         "e155_1_tp_zt_ms e155_1_oldext e155_3 e80_xcut eg1a_1 eg1b_2 eg1b_3").split()
LONG = "e143_2 e143_4 e155_2 e155_4 eg1b_4 e142_he3 e154_he3 eg1b_1_full nd3_eg1b".split()

#: Cases whose printed values differ from the Fortran by more than one unit of the last digit
#: because of the double-precision constants (Translation guide, "Validation"): case ->
#: (largest allowed difference in units of the last printed digit, reason).  Measured with
#: the 2012 model set; they are properties of the numerics and apply to both sets.
KNOWN_DEVIATIONS = {
    "eg1b_nh3": (50, "point 14 lies just above the pion threshold, where sigma_Born is almost 0: "
                     "DELU = 18814 % and its last digits are noise"),
    "e155_1_oldext": (20, "extern.f (IEXTERNAL=1) integrates with a fixed-step Runge-Kutta whose result "
                          "moves by 5e-4 in f_rc for a 1e-9 change of E' (noise floor of the old code)"),
    "e154_he3": (60, "3He: the polarized inelastic tail (INTAILP, a sign-changing integrand) moves by up "
                     "to 54 units (0.2 % of the tail, 4e-5 of the radiated polarized cross section), below "
                     "the integration error of the Fortran itself (3.5e-5)"),
    "nd3_eg1b": (120, "deuteron, 82 points: INTAILP moves by up to 117 units at x = 0.378 (0.19 % of the "
                      "tail, 1.6e-5 of the radiated polarized cross section); same numbers as the C++ 0.2"),
}


def last_digit_unit(tok):
    """Unit of the last printed digit of a Fortran F or E field (e.g. '0.183' -> 1e-3,
    '0.12345E-02' -> 1e-7); None if the token is not a number."""
    try:
        float(tok)
    except ValueError:
        return None
    mant, _, exp = tok.upper().partition("E")
    decimals = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** (-decimals + (int(exp) if exp else 0))


def compare_files(ref, out, allowed_units=1.0):
    """(verdict, details): verdict in 'identical', 'last digit', 'known deviation', 'DIFFERS';
    ``allowed_units`` > 1 for the cases of KNOWN_DEVIATIONS."""
    if not os.path.exists(out):
        return "DIFFERS", ["missing output file"]
    with open(ref, "rb") as f:
        a = f.read()
    with open(out, "rb") as f:
        b = f.read()
    if a == b:
        return "identical", []
    la, lb = a.decode().split("\n"), b.decode().split("\n")
    if len(la) != len(lb):
        return "DIFFERS", [f"{len(lb)} lines instead of {len(la)}"]
    details, worst, n_lines = [], 0.0, 0
    for n, (x, y) in enumerate(zip(la, lb), start=1):
        if x == y:
            continue
        n_lines += 1
        tx, ty = x.split(), y.split()
        if len(tx) != len(ty):
            details.append(f"line {n}: different number of fields\n    F: {x}\n    P: {y}")
            worst = math.inf
            continue
        for k, (u, v) in enumerate(zip(tx, ty), start=1):
            if u == v:
                continue
            unit = last_digit_unit(u)
            if unit is None or last_digit_unit(v) is None:
                details.append(f"line {n} field {k}: '{u}' -> '{v}'")
                worst = math.inf
                continue
            d = abs(float(u) - float(v)) / unit if not (math.isnan(float(u)) or math.isnan(float(v))) else math.inf
            worst = max(worst, d)
            if d > 1.0 + 1e-9:
                details.append(f"line {n} field {k}: {u} -> {v} ({d:.0f} units of the last digit)")
    if worst <= 1.0 + 1e-9:
        verdict = "last digit"
    elif worst <= allowed_units:
        verdict = "known deviation"
    else:
        verdict = "DIFFERS"
    return verdict, [f"{n_lines} line(s) differ"] + details


def prepare_data(runs):
    d = os.path.join(runs, "data")
    os.makedirs(d)
    pkg = os.path.join(PYROOT, "rcslacpol", "data")
    for f in sorted(os.listdir(pkg)):
        if f != "README.md":
            shutil.copy(os.path.join(pkg, f), d)
    tdata = os.path.join(PYROOT, "tests", "data")
    for f in sorted(os.listdir(tdata)):
        if f.endswith(".dat"):
            shutil.copy(os.path.join(tdata, f), d)
    return d


def run_case(case, runs, data_dir, models):
    ctl = os.path.join(CASES_DIR, case + ".file")
    if not os.path.exists(ctl):
        return case, 0.0, [("-", "DIFFERS", [f"no control file {ctl}"])], 1
    d = os.path.join(runs, case)
    os.makedirs(d)
    shutil.copy(ctl, d)
    for f in os.listdir(CASES_DIR):
        if f.endswith(".dat"):
            shutil.copy(os.path.join(CASES_DIR, f), d)
    cmd = ([sys.executable, "-m", "rcslacpol", case + ".file"] + (["high"] if case.endswith("_high") else [])
           + [f"--model-set={models}"])
    env = dict(os.environ, RCSLACPOL_DATA=data_dir,
               PYTHONPATH=PYROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    t0 = time.time()
    with open(os.path.join(d, "stdout.log"), "w") as o, open(os.path.join(d, "stderr.log"), "w") as e:
        status = subprocess.call(cmd, cwd=d, env=env, stdout=o, stderr=e)
    dt = time.time() - t0
    results = []
    allowed = KNOWN_DEVIATIONS.get(case, (1.0, ""))[0]
    ref_dir = REF_DIRS[models]
    for ref in sorted(os.listdir(ref_dir)):
        if ref.startswith(case + "."):
            out = ref[len(case) + 1:]
            results.append((out,) + compare_files(os.path.join(ref_dir, ref), os.path.join(d, out), allowed))
    if not results:
        results.append(("-", "DIFFERS", [f"no reference for {case} in {ref_dir}"]))
    return case, dt, results, status


def main(argv):
    jobs, runs_root, names, models = 1, os.path.join(HERE, "runs"), [], "2021"
    k = 0
    while k < len(argv):
        if argv[k] == "--jobs":
            jobs = int(argv[k + 1])
            k += 1
        elif argv[k] == "--runs":
            runs_root = os.path.abspath(argv[k + 1])
            k += 1
        elif argv[k] == "--models":
            models = argv[k + 1]
            if models not in REF_DIRS:
                sys.exit("--models must be 2021 or 2012")
            k += 1
        else:
            names.append(argv[k])
        k += 1
    if not names or names == ["quick"]:
        cases = QUICK
    elif names == ["all"]:
        cases = QUICK + LONG
    else:
        cases = names
    runs = os.path.join(runs_root, time.strftime("%Y%m%d-%H%M%S") + "-" + models)
    os.makedirs(runs)
    print(f"runs in {runs} (model set {models}, references {os.path.basename(REF_DIRS[models])})", flush=True)
    data_dir = prepare_data(runs)
    n_fail = 0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for case, dt, results, status in pool.map(lambda c: run_case(c, runs, data_dir, models), cases):
            line = ", ".join(f"{out} {verdict}" for out, verdict, _ in results)
            if status != 0:
                line += f", exit code {status}"
                n_fail += 1
            print(f"{case:<16s} {dt:7.0f} s  {line}", flush=True)
            if any(v == "known deviation" for _, v, _ in results):
                print(f"      known deviation: {KNOWN_DEVIATIONS[case][1]}")
            for out, verdict, details in results:
                if verdict == "DIFFERS":
                    n_fail += 1
                if verdict != "identical":
                    for det in details:
                        print(f"      {out}: {det}")
    print("ALL CASES PASSED" if n_fail == 0 else f"{n_fail} PROBLEM(S)")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
