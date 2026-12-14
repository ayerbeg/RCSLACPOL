# compare.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Comparison of Python values with their Fortran (or reference) counterparts.

A quantity passes if its largest relative difference is within ``tol`` or if
max|P - F| <= scale_tolerance * max|F| over its grid (the criterion of the C++ tests):
1e-4 is the accuracy to which the RC integrals are computed (EPS = 1e-4), and the Python,
like the C++, evaluates in double precision where the Fortran used REAL*4 constants and
variables (Translation guide, "Numerical conventions").
"""
import math
import os
import struct
import time


def scale_tolerance(name):
    """Tolerance relative to the scale of a quantity (see module doc)."""
    # Points exactly at W2 = 1.30 GeV2, on the step of the Christy-Bosted deuteron smearing
    # (defect B49): the Fortran threshold is 1.30 in REAL*4 = 1.2999999523.
    if name.startswith("std d IN09"):
        return 2.5e-2
    if name.startswith("SIGMAR[ND3]") or name.startswith("SIGMAR[LID]"):
        return 5e-4
    return 1e-4


class Stat:
    """Accumulates the differences between reference (Fortran) and Python values of one quantity."""

    def __init__(self, name, tol=0.0):
        self.name, self.tol = name, tol
        self.n = self.n_exact = self.n_nonzero = self.n_gt6 = self.n_gt4 = 0
        self.max_rel = self.max_abs = self.max_ref = 0.0
        self.worst = None
        # Hash of the exact bits of every Python value, in order (FNV-1a, as in the C++
        # tests/compare.hpp).  Printed when the environment variable RCSLACPOL_FINGERPRINT is
        # set: two versions whose fingerprints agree computed bit-identical values.
        self.fingerprint = 1469598103934665603

    def add(self, ref, val, where=""):
        self.n += 1
        h = self.fingerprint
        for byte in struct.pack("<d", float(val)):
            h = ((h ^ byte) * 1099511628211) & 0xFFFFFFFFFFFFFFFF
        self.fingerprint = h
        if ref != 0.0:
            self.n_nonzero += 1
        if math.isfinite(ref):
            self.max_ref = max(self.max_ref, abs(ref))
        if ref == val or (math.isnan(ref) and math.isnan(val)):
            self.n_exact += 1
            return
        a = abs(ref - val)
        s = max(abs(ref), abs(val))
        r = a / s if s > 0 else a
        if r > 1e-6:
            self.n_gt6 += 1
        if r > 1e-4:
            self.n_gt4 += 1
        if r > self.max_rel or math.isnan(r):
            self.max_rel = math.inf if math.isnan(r) else r
            self.worst = (ref, val, where)
        if not math.isnan(a):
            self.max_abs = max(self.max_abs, a)

    def ok(self):
        return self.max_rel <= self.tol or self.max_abs <= scale_tolerance(self.name) * self.max_ref

    def report(self):
        s = (f"  {self.name:<28s} n={self.n:7d}  nonzero={self.n_nonzero:7d}  identical={self.n_exact:7d}"
             f"  max|rel|={self.max_rel:9.2e}  scale tol={scale_tolerance(self.name):7.1e}  "
             f"{'OK' if self.ok() else 'FAIL'}")
        if self.max_rel > 0:
            sc = self.max_abs / self.max_ref if self.max_ref > 0 else self.max_abs
            s += (f"\n      max|diff|/max|F| = {sc:.2e}   points with rel. diff > 1e-6: {self.n_gt6},"
                  f" > 1e-4: {self.n_gt4}")
        if self.worst and (not self.ok() or self.max_rel > 0):
            f, p, w = self.worst
            s += f"\n      worst: F={f!r} P={p!r}  {w}"
        return s


def summary(title, stats, out=None):
    """Prints the table of ``stats``; returns the names of the failing quantities."""
    lines = [title] + [s.report() for s in stats]
    if os.environ.get("RCSLACPOL_FINGERPRINT"):
        lines += [f"FINGERPRINT {s.name:<28s} n={s.n} {s.fingerprint:016x}" for s in stats]
    bad = [s.name for s in stats if not s.ok()]
    lines.append("RESULT: FAIL" if bad else "RESULT: PASS")
    text = "\n".join(lines)
    print(text, file=out)
    log_dir = os.environ.get("RCSLACPOL_TEST_LOG_DIR")
    if log_dir:
        os.makedirs(log_dir, exist_ok=True)
        fname = title.split(":")[0].strip().replace(" ", "_") + ".log"
        with open(os.path.join(log_dir, fname), "w") as f:
            f.write(text + "\n")
    return bad


_run_counter = 0


def fresh_run_dir(base, overlay=None):
    """Creates ``base/run_<time>_<pid>`` with links to every file of ``base`` and ``overlay``
    (overlay files replace same names) and changes into it.  Needed for Fortran routines
    that read tables from the working directory or create files with STATUS='NEW'."""
    global _run_counter
    _run_counter += 1
    d = os.path.join(base, f"run_{int(time.time())}_{os.getpid()}_{_run_counter}")
    os.makedirs(d)
    ov = set(os.listdir(overlay)) if overlay else set()
    for f in os.listdir(base):
        p = os.path.join(base, f)
        if os.path.isfile(p) and f not in ov:
            os.symlink(os.path.realpath(p), os.path.join(d, f))
    for f in ov:
        os.symlink(os.path.realpath(os.path.join(overlay, f)), os.path.join(d, f))
    os.chdir(d)
    return d
