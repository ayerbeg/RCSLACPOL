#!/usr/bin/env python3
# run_systematics.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Example 6 -- systematic error of the radiative correction by model variation.

Runs systematics_nominal.toml once with the nominal models and once per variation (``--set`` on the
command line), then prints, for every kinematic point, the change of the additive
asymmetry correction A_rc = A_born - A_rad and of the radiative dilution f_rc with respect
to the nominal run.

Usage:  python run_systematics.py [--jobs N]      (N runs in parallel, default: all cores)
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

# name, setting changed with respect to systematics_nominal.toml
VARIATIONS = [
    ("F2_error", "models.unpolarized_variation=F2_error"),
    ("R_error", "models.unpolarized_variation=R_error"),
    ("A1_res_column2", "models.resonance_asymmetry=A1_column2"),
    ("A2_res_column2", "models.resonance_asymmetry=A2_column2"),
    ("A1_dis_plus_1sigma", "models.dis_A1_variation=plus_1sigma"),
    ("A1_dis_minus_1sigma", "models.dis_A1_variation=minus_1sigma"),
    ("g2_zero", "models.g2=zero"),
    ("radiators_plus_5pct", "systematics.radiator_scale=1.05"),
    ("radiators_minus_5pct", "systematics.radiator_scale=0.95"),
    ("internal_exact", "radiative_correction.internal=exact"),
]


def run(name, setting):
    """One run of the program; output in syst_out/<name>."""
    cmd = [sys.executable, "-m", "rcslacpol", "systematics_nominal.toml", "--force"]
    if setting:
        cmd += ["--set", setting, "--set", f"run.output_dir=syst_out/{name}"]
    status = subprocess.call(cmd, stdout=subprocess.DEVNULL)
    if status != 0:
        sys.exit(f"run {name} failed (exit code {status}); rerun it by hand to see the message")
    return name


def read_results(path):
    """Rows of a results.txt as dictionaries (column names from the '#point status ...' line)."""
    names, rows = None, []
    with open(path) as f:
        for line in f:
            if line.startswith("#point"):
                names = line[1:].split()
            elif not line.startswith("#") and line.strip():
                rows.append(dict(zip(names, (float(t) for t in line.split()))))
    return rows


def main():
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else os.cpu_count()
    print("nominal")
    run("nominal", "")
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for name in pool.map(lambda v: run(*v), VARIATIONS):
            print(name, "done")
    nominal = read_results("syst_out/nominal/results.txt")
    print(f"\n{'variation':<22s} {'point':>5s} {'W_GeV':>7s} {'A_rc':>12s} {'dA_rc':>12s} {'df_rc':>10s}")
    for name, _ in VARIATIONS:
        for n, v in zip(nominal, read_results(f"syst_out/{name}/results.txt")):
            print(f"{name:<22s} {int(n['point']):5d} {n['W_GeV']:7.3f} {n['A_rc_additive']:12.5f} "
                  f"{v['A_rc_additive'] - n['A_rc_additive']:12.5f} {v['f_rc'] - n['f_rc']:10.5f}")


if __name__ == "__main__":
    main()
