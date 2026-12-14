# _setup.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Common set-up of the tests: import path, data folders, oracle availability."""
import os
import sys
import tempfile
import unittest

TESTS = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(TESTS)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from tests.oracle import fortran  # noqa: E402
from tests import compare  # noqa: E402

DATA = os.path.join(ROOT, "rcslacpol", "data")      # the model tables of the package
TEST_DATA = os.path.join(TESTS, "data")             # padded neutron A1 fit (tests only)

needs_oracle = unittest.skipUnless(
    fortran.available(), "Fortran oracle library not built (tests/oracle/build_oracle.sh)")


def oracle_run_dir():
    """Fresh working directory with links to the model tables (and the padded neutron fit),
    for Fortran routines that read tables or create files in the working directory."""
    base = os.environ.get("RCSLACPOL_TEST_WORK") or os.path.join(tempfile.gettempdir(), "rcslacpol_py_tests")
    os.makedirs(base, exist_ok=True)
    work = os.path.join(base, "tables")
    if not os.path.isdir(work):
        os.makedirs(work)
        for f in os.listdir(DATA):
            os.symlink(os.path.join(DATA, f), os.path.join(work, f))
    return compare.fresh_run_dir(work, TEST_DATA)
