# test_oracle_sf2021.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The 2021 model set (StructureFunctions2021, F1F2IN07/F1F2QE07) against the Fortran 2021
working copy (newSFs.f of 1/19/2026 + F1F207.f + sek_2021.f, with the fixes of defects B55,
B56), built as tests/oracle/build/liboracle2021.so (see build_oracle.sh).  Same grids as the
C++ test_sf2021.

The oracle library reads the tables of the Python package; the Python model runs in a fresh
directory with the padded neutron A1 fit (tests/data, defect B21), so the sek_me A1
(IA1 4-6) is compared for the proton only.  ``RCSLACPOL_QUICK=1`` thins the grids.
"""
import io
import os
import unittest
from contextlib import redirect_stdout

from tests._setup import fortran, compare, oracle_run_dir
from rcslacpol.context import Context
from rcslacpol.models.christy_bosted09 import ChristyBosted09, STANDARD
from rcslacpol.models.sf2021 import StructureFunctions2021

QUICK = os.environ.get("RCSLACPOL_QUICK", "") not in ("", "0")
STEP = 3 if QUICK else 1
TARGETS = "PND3"


def F(name, *args):
    return fortran.call(name, *args, library=fortran.lib2021())


def geometric(start, stop, factor):
    v = start
    while v < stop:
        yield v
        v *= factor


@unittest.skipUnless(fortran.available_2021(),
                     "Fortran 2021 oracle not built (tests/oracle/build_oracle.sh <2021 src> liboracle2021.so)")
class TestSF2021(unittest.TestCase):
    stats = {}

    @classmethod
    def setUpClass(cls):
        cls.run_dir = oracle_run_dir()
        cls.ctx = Context()
        cls.ctx.flags.target = "ND3"
        cls.ctx.flags.dis_A1_model_code = 4
        cls.ctx.flags.unpolarized_sf_choice = 11
        cls.I = fortran.common("instructi", fortran.InstructI, library=fortran.lib2021())
        cls.I.ia1, cls.I.sfchoice = 4, 11
        cls.sf = StructureFunctions2021(cls.ctx, cls.run_dir)

    @classmethod
    def S(cls, name, tol=1e-4):
        st = cls.stats.get(name)
        if st is None:
            st = cls.stats[name] = compare.Stat(name, tol)
        return st

    @classmethod
    def tearDownClass(cls):
        compare.summary("StructureFunctions2021 vs Fortran 2021", list(cls.stats.values()))

    def check(self, prefix):
        bad = [s.name for n, s in self.stats.items() if n.startswith(prefix) and not s.ok()]
        self.assertFalse(bad, f"outside tolerance: {bad}")

    def test_F1F2new(self):
        """F1F2new 2021, codes 10-25, p/n/d/3He, across Q2 = 11 and the blending regions."""
        for code in range(10, 26):
            self.I.sfchoice = code
            self.ctx.flags.unpolarized_sf_choice = code
            for iq, q2 in enumerate(geometric(0.03, 40.0, 1.3)):
                for iw, w2 in enumerate(geometric(1.0, 36.0, 1.06)):
                    if (iq + iw) % STEP:
                        continue
                    x = q2 / (w2 - 0.880354345984 + q2)
                    for t in TARGETS:
                        _, v = F("F1F2new", x, q2, t, 0.0, 0.0, 0.0, False)
                        f1, f2, s = v[3], v[4], v[5]
                        g1, g2, u = self.sf.unpolarized_F1F2(x, q2, t, False)
                        where = f"SF={code} {t} x={x:.6g} Q2={q2:.6g}"
                        # deuteron, codes 11-19: F1F2IN09 smearing at A = 2 (as "std d IN09" in 2012)
                        tol = 5e-4 if (t == 'D' and code <= 19) else 1e-4
                        p = f"F1F2new21 {code} {t} "
                        self.S(p + "F1", tol).add(f1, g1, where)
                        self.S(p + "F2", tol).add(f2, g2, where)
                        self.S(p + "sig_n/p", tol).add(s, u, where)
        self.check("F1F2new21")

    def test_A1new(self):
        """A1new 2021: IA1 4-6 sek_me (proton), 7-9 sek_2021 (all targets)."""
        self.I.sfchoice = 11
        self.ctx.flags.unpolarized_sf_choice = 11
        for ia in range(4, 10):
            self.I.ia1 = ia
            self.ctx.flags.dis_A1_model_code = ia
            for q2 in geometric(0.5, 30.0, 1.3):
                for x in geometric(0.01, 0.95, 1.15):
                    for t in TARGETS:
                        if ia <= 6 and t != 'P':
                            continue
                        with redirect_stdout(io.StringIO()):
                            _, v = F("A1new", x, q2, t, 0.3, 0.0)
                            _, b1 = self.sf.dis_A1(x, q2, t, 0.3)
                        self.S(f"A1new21 {ia} {t}").add(v[4], b1, f"IA1={ia} {t} x={x:.6g} Q2={q2:.6g}")
        self.check("A1new21")

    def test_CB07(self):
        """F1F2IN07, F1F2QE07 (Christy-Bosted 2007, SFchoice 10)."""
        cb = ChristyBosted09(STANDARD)
        for Z, A in ((1., 1.), (0., 1.), (1., 2.), (2., 3.), (2., 4.), (6., 12.), (26., 56.)):
            for q2 in geometric(0.05, 12.0, 1.4):
                for w2 in geometric(0.3, 12.0, 1.08):
                    _, v = F("F1F2IN07", Z, A, q2, w2, 0.0, 0.0, 0.0)
                    c1, c2, crc = cb.inelastic_F1F2_2007(Z, A, q2, w2, 0.0)
                    where = f"Z={Z:g} A={A:g} Q2={q2:.6g} W2={w2:.6g}"
                    p = f"IN07 A={int(A)} "
                    self.S(p + "F1").add(v[4], c1, where)
                    self.S(p + "F2").add(v[5], c2, where)
                    self.S(p + "R").add(v[6], crc, where)
                    if A > 1.5:
                        _, v = F("F1F2QE07", Z, A, q2, w2, 0.0, 0.0)
                        q1, q2_ = cb.quasielastic_F1F2_2007(Z, A, q2, w2)
                        self.S(f"QE07 A={int(A)} F1").add(v[4], q1, where)
                        self.S(f"QE07 A={int(A)} F2").add(v[5], q2_, where)
        self.check("IN07")
        self.check("QE07")


if __name__ == "__main__":
    unittest.main()
