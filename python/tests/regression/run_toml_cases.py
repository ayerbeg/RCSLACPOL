#!/usr/bin/env python3
# run_toml_cases.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Regression test of the TOML input path: runs the program on the run files of
toml_cases/ (the regression cases of the C++ translation: grids, fixed radiators,
arbitrary spin direction, exact internal and full external RC, the selectable fixes,
model variations; eleven pinned to the 2012 model set, four *_2021 cases with the 2021
set) and compares results.txt, number by number, with toml_reference/.

    python3 tests/regression/run_toml_cases.py [--jobs N] [--runs DIR] [CASE ...]

The references are the results of the C++ translation (version 0.2; the *_2021 cases
version 0.3), which is validated
against the Fortran.  Two numbers a, b agree if |a - b| <= tol * max(|a|, |b|) with
tol = 1e-5, ten times below the integration accuracy (the rule of the C++ suite);
non-numeric fields (nan, inf) must be identical.  The summary also says whether every
printed number (11 significant digits) is identical, which is what the Python gives.
Running time: about 15 min on 4 cores (p_external_full and p_internal_exact dominate).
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
CASES_DIR = os.path.join(HERE, "toml_cases")
REF_DIR = os.path.join(HERE, "toml_reference")
TOLERANCE = 1e-5

sys.path.insert(0, HERE)
from run_legacy_cases import prepare_data  # noqa: E402


def read_table(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                rows.append(line.split())
    return rows


def compare_tables(ref, new):
    """(ok, identical, worst relative deviation, message)."""
    a, b = read_table(ref), read_table(new)
    if len(a) != len(b):
        return False, False, math.inf, f"{len(b)} rows instead of {len(a)}"
    worst, identical, problems = 0.0, True, []
    for r, (ra, rb) in enumerate(zip(a, b), start=1):
        if len(ra) != len(rb):
            return False, False, math.inf, f"row {r}: {len(rb)} fields instead of {len(ra)}"
        for c, (u, v) in enumerate(zip(ra, rb), start=1):
            if u == v:
                continue
            identical = False
            try:
                x, y = float(u), float(v)
            except ValueError:
                problems.append(f"row {r} column {c}: '{u}' vs '{v}'")
                continue
            if math.isnan(x) and math.isnan(y):
                continue   # 'nan' vs '-nan': the C library of the C++ prints the sign bit of a NaN
            if not (math.isfinite(x) and math.isfinite(y)):
                problems.append(f"row {r} column {c}: '{u}' vs '{v}'")
                continue
            d = abs(x - y) / max(abs(x), abs(y))
            worst = max(worst, d)
            if d > TOLERANCE:
                problems.append(f"row {r} column {c}: {u} vs {v} (relative {d:.1e})")
    return not problems, identical, worst, "; ".join(problems[:5])


def run_case(case, runs, data_dir):
    out_dir = os.path.join(runs, case)
    cmd = [sys.executable, "-m", "rcslacpol", os.path.join(CASES_DIR, case + ".toml"),
           "--set", f"run.output_dir={out_dir}", "--set", f"run.data_dir={data_dir}", "--force"]
    env = dict(os.environ, PYTHONPATH=PYROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    os.makedirs(out_dir)
    t0 = time.time()
    with open(os.path.join(out_dir, "stdout.log"), "w") as o:
        status = subprocess.call(cmd, cwd=CASES_DIR, env=env, stdout=o, stderr=subprocess.STDOUT)
    dt = time.time() - t0
    if status != 0:
        return case, dt, False, False, math.inf, f"exit code {status} (see {out_dir}/stdout.log)"
    return (case, dt) + compare_tables(os.path.join(REF_DIR, case + ".txt"), os.path.join(out_dir, "results.txt"))


def main(argv):
    jobs, runs_root, names = 1, os.path.join(HERE, "runs"), []
    k = 0
    while k < len(argv):
        if argv[k] == "--jobs":
            jobs = int(argv[k + 1])
            k += 1
        elif argv[k] == "--runs":
            runs_root = os.path.abspath(argv[k + 1])
            k += 1
        else:
            names.append(argv[k])
        k += 1
    cases = names or sorted(f[:-5] for f in os.listdir(CASES_DIR) if f.endswith(".toml"))
    runs = os.path.join(runs_root, "toml-" + time.strftime("%Y%m%d-%H%M%S"))
    os.makedirs(runs)
    print(f"runs in {runs}", flush=True)
    data_dir = prepare_data(runs)
    n_fail = 0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for case, dt, ok, identical, worst, msg in pool.map(lambda c: run_case(c, runs, data_dir), cases):
            state = "identical" if identical else (f"agrees (max rel {worst:.1e})" if ok else "FAILED")
            print(f"{case:<22s} {dt:7.0f} s  {state}" + (f"  {msg}" if msg else ""), flush=True)
            n_fail += not ok
    print("ALL CASES PASSED" if n_fail == 0 else f"{n_fail} CASE(S) FAILED")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
