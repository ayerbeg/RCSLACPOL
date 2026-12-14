# test_oracle_christy_bosted09.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Christy-Bosted 2009 (F1F209.f and f1f209_dr.f) against the Fortran routines."""
import ctypes as C
import unittest

from tests._setup import needs_oracle, fortran, compare, oracle_run_dir
from rcslacpol.models.christy_bosted09 import ChristyBosted09, STANDARD, DR

Stat = compare.Stat
F = fortran.call

NUCLEI = [(1., 1., "p"), (0., 1., "n"), (1., 2., "d"), (2., 3., "3He"), (7., 14., "14N"), (3., 6., "6Li")]


@needs_oracle
class TestChristyBosted09(unittest.TestCase):
    def test_f1f209(self):
        oracle_run_dir()
        models = {STANDARD: ChristyBosted09(STANDARD), DR: ChristyBosted09(DR)}
        sEmc, sP1, sPR, sPT = Stat("FITEMC"), Stat("christy507 F1"), Stat("christy507 R"), Stat("christy507 sigT")
        st = {}
        for v in ("std", "dr"):
            for _, _, name in NUCLEI:
                for q in ("IN09 F1", "IN09 F2", "IN09 R", "QE09 F1", "QE09 F2"):
                    st[(v, name, q)] = Stat(f"{v} {name} {q}")
        for iq in range(40):
            q2 = 0.03 * 1.16 ** iq
            for iw in range(90):
                w2 = 0.6 + iw * 0.1
                where = f"Q2={q2:.6g} W2={w2:.6g}"
                if w2 > 1.16:
                    _, (_, _, F1, R, T, L) = F("christy507", w2, q2, 0., 0., 0., 0.)
                    cF1, cR, cT, cL = models[STANDARD].christy507(w2, q2)
                    sP1.add(F1, cF1, where); sPR.add(R, cR, where); sPT.add(T, cT, where)
                for v, variant, sfx in (("std", STANDARD, ""), ("dr", DR, "dr")):
                    m = models[variant]
                    for Z, A, name in NUCLEI:
                        wh = f"{where} {name}"
                        _, (_, _, _, _, F1, F2, rc) = F("f1f2in09" + sfx, Z, A, q2, w2, 0., 0., -7.0)
                        cF1, cF2, crc = m.inelastic_F1F2(Z, A, q2, w2, -7.0)
                        st[(v, name, "IN09 F1")].add(F1, cF1, wh)
                        st[(v, name, "IN09 F2")].add(F2, cF2, wh)
                        st[(v, name, "IN09 R")].add(rc, crc, wh)
                        _, (_, _, _, _, qF1, qF2) = F("f1f2qe09" + sfx, Z, A, q2, w2, 0., 0.)
                        cqF1, cqF2 = m.quasielastic_F1F2(Z, A, q2, w2)
                        st[(v, name, "QE09 F1")].add(qF1, cqF1, wh)
                        st[(v, name, "QE09 F2")].add(qF2, cqF2, wh)
        fitemc = fortran.lib().fitemc_
        fitemc.restype = C.c_float
        for ia in (3, 4, 6, 12, 14, 27, 56, 197):
            for ix in range(400):
                x = C.c_float(0.001 + ix * 0.0025)
                a = C.c_float(ia)
                g = C.c_int()
                ref = fitemc(C.byref(x), C.byref(a), C.byref(g))
                sEmc.add(ref, ChristyBosted09.fitemc(x.value, a.value)[0], f"x={x.value:.6g} A={ia}")
        bad = compare.summary("test_christy_bosted09: F1F209 / f1f209_dr (Python vs Fortran)",
                              [sEmc, sP1, sPR, sPT] + list(st.values()))
        self.assertEqual(bad, [])


if __name__ == "__main__":
    unittest.main()
