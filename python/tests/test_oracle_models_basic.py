# test_oracle_models_basic.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""R1998, DR1998, rdcorr and ALLM07 (SIGMATOT_PARAM) against the Fortran routines."""
import os
import unittest

from tests._setup import needs_oracle, DATA, fortran, compare
from rcslacpol.models.r1998 import r1998, dr1998, rdcorr
from rcslacpol.models.allm07 import Allm07

Stat = compare.Stat
F = fortran.call


@needs_oracle
class TestModelsBasic(unittest.TestCase):
    def test_r1998_rdcorr_allm07(self):
        os.environ.pop("RCSLACPOL_DATA", None)
        sR, sdR, sG, sD = Stat("R1998.R"), Stat("R1998.dR"), Stat("R1998.goodfit"), Stat("DR1998")
        sRd = Stat("rdcorr")
        sS1, sE1, sF1, sW1 = (Stat("ALLM sigtot (flag 1)"), Stat("ALLM esigtot (flag 1)"),
                              Stat("ALLM F2 (flag 1)"), Stat("ALLM W2 out (flag 1)"))
        sS2, sF2, sX2, sS0 = (Stat("ALLM sigtot (flag 2)"), Stat("ALLM F2 (flag 2)"),
                              Stat("ALLM x out (flag 2)"), Stat("ALLM sigtot (Q2=0)"))
        allm = Allm07(DATA)
        for ix in range(120):
            x = 0.001 + ix * 0.0083
            for iq in range(80):
                q2 = 0.01 * 1.09 ** iq
                w = f"x={x:.5g} Q2={q2:.5g}"
                _, (_, _, fr, fdr, fg) = F("r1998", x, q2, 0.0, 0.0, 0)
                c = r1998(x, q2)
                sR.add(fr, c.R, w); sdR.add(fdr, c.dR, w); sG.add(float(fg != 0), float(c.in_fit_range), w)
                res, _ = F("dr1998", x, q2, restype=fortran.C.c_double)
                sD.add(res, dr1998(x, q2), w)
                _, (ax, aq, aw, fl, st, est, f2, ef2) = F("sigmatot_param", x, q2, 0.0, 1, 0., 0., 0., 0.)
                a = allm.evaluate(x, q2, 0.0, 1)
                sS1.add(st, a.sigma_tot, w); sE1.add(est, a.sigma_tot_error, w)
                sF1.add(f2, a.F2, w); sW1.add(aw, a.W2, w)
        for iw in range(200):
            w2 = 0.9 + iw * 0.05
            _, (_, _, drd) = F("rdcorr", w2, 1.0, 0.0)
            sRd.add(drd, rdcorr(w2, 1.0), f"W2={w2:.5g}")
            for iq in range(40):
                q2 = 0.05 * 1.15 ** iq
                w = f"W2={w2:.5g} Q2={q2:.5g}"
                _, (ax, aq, aw, fl, st, est, f2, ef2) = F("sigmatot_param", 0.0, q2, w2, 2, 0., 0., 0., 0.)
                a = allm.evaluate(0.0, q2, w2, 2)
                sS2.add(st, a.sigma_tot, w); sF2.add(f2, a.F2, w); sX2.add(ax, a.x, w)
            _, (ax, aq, aw, fl, st, est, f2, ef2) = F("sigmatot_param", 0.0, 0.0, w2 + 1.0, 2, 0., 0., 0., 0.)
            sS0.add(st, allm.evaluate(0.0, 0.0, w2 + 1.0, 2).sigma_tot, f"W2={w2 + 1:.5g}")
        bad = compare.summary("test_models_basic: R1998, rdcorr, ALLM07 (Python vs Fortran)",
                              [sR, sdR, sG, sD, sRd, sS1, sE1, sF1, sW1, sS2, sF2, sX2, sS0])
        self.assertEqual(bad, [])


if __name__ == "__main__":
    unittest.main()
