# test_oracle_targets.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Target radiator models against the Fortran (same grids as the C++ test_targets):
RLE143/L143 (inte143.f), RLE155/L/ZEE/L2 (rle155.f), RLEG1/RADXY (rleg1.f),
RLEG1B/RADXY1 (rleg1b.f).  The grids cover all branches (end cap / side wall / hanger /
front steps / tail-piece flange; EG1 exit window / wall / NMR coil / outside; error exits).
Calls are made in the same order for Python and Fortran so that SAVEd locals evolve
identically.

Requirement: bit-identical for E155 (all constants REAL*8 in rle155.f) and for the
geometric helpers; E143 and EG1 use REAL*4 literals in the Fortran, which the translation
writes as doubles (as the C++ v0.2): relative differences up to ~2e-6 are expected there
(the C++ v0.2 shows the same numbers).
"""
import ctypes as C
import io
import contextlib
import time
import unittest

from tests._setup import needs_oracle, fortran, compare
from rcslacpol.target.radiators import RadiatorE143, RadiatorE155, RadiatorEG1

F = fortran.call
D = C.c_double
deg = 3.141592654 / 180.0


def quiet(f, *a):
    """Calls f with Python's stdout captured (the radiator error messages)."""
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a)


@needs_oracle
class TestTargets(unittest.TestCase):
    def test_radiators(self):
        t0 = time.time()
        names = ["RLE143 RADA", "RLE143 RADB", "L143", "RLE155 RADA", "RLE155 RADB", "L", "ZEE", "L2",
                 "RLEG1 RADA", "RLEG1 RADB", "RADXY", "RLEG1B RADA", "RLEG1B RADB", "RADXY1"]
        S = {n: compare.Stat(n, 0.0) for n in names}

        # ---- E143 ----
        cnt = 0
        for R in (0.0, 0.3, 0.6, 1.0, 1.26):
            for Z in (0.0, 0.4, 0.65, 1.5, 2.9, 3.0):
                for PHIB in (0.0, 0.7, 2.5, 4.0):
                    for THA in (4.5 * deg, -4.5 * deg, 7.0 * deg, -7.0 * deg, 0.0, 25.0 * deg):
                        for PHIA in (0.0, 0.02, -0.4):
                            cnt += 1
                            I, J = 1 + cnt % 3, 1 + cnt % 2
                            H = 'T' if cnt % 7 == 0 else 'A'
                            _, v = F("rle143", -1., -1., R, Z, PHIB, THA, PHIA, I, J, H)
                            ca, cb = quiet(RadiatorE143.radiation_lengths, R, Z, PHIB, THA, PHIA, I, J, H)
                            w = f"R={R:g} Z={Z:g} PHIB={PHIB:g} THA={THA:g} PHIA={PHIA:g} I={I} J={J} {H}"
                            S["RLE143 RADA"].add(v[0], ca, w)
                            S["RLE143 RADB"].add(v[1], cb, w)
                            RC = 1.27 + 0.0127 * (cnt % 2)
                            lf, _ = F("l143", THA, PHIB, PHIA, R, RC, restype=D)
                            S["L143"].add(lf, RadiatorE143.path_to_cylinder(THA, PHIB, PHIA, R, RC), w)
        for I in (4, 5):   # carbon and aluminium targets
            for Z in (0.1, 0.5, 0.65, 0.7):
                for THA in (4.5 * deg, -7.0 * deg):
                    _, v = F("rle143", -1., -1., 0.2, Z, 1.0, THA, 0.0, I, 1, 'A')
                    ca, cb = quiet(RadiatorE143.radiation_lengths, 0.2, Z, 1.0, THA, 0.0, I, 1, 'A')
                    S["RLE143 RADA"].add(v[0], ca, "solid")
                    S["RLE143 RADB"].add(v[1], cb, "solid")
        _, v = F("rle143", -1., -1., 1.3, 1.0, 0.0, 0.1, 0.0, 2, 1, 'A')   # outside the cell
        ca, cb = quiet(RadiatorE143.radiation_lengths, 1.3, 1.0, 0.0, 0.1, 0.0, 2, 1, 'A')
        S["RLE143 RADA"].add(v[0], ca, "outside")
        S["RLE143 RADB"].add(v[1], cb, "outside")

        # ---- E155 ----
        rle = RadiatorE155()
        SH = (0.0, 0.1, -0.2)
        cnt = 0
        for R in (0.0, 0.4, 0.8, 1.2, 1.31):
            for Z in (0.0, 0.3, 0.7, 0.8, 1.0, 1.5, 2.5, 2.8, 3.0):
                for PHIB in (0.0, 1.0, 2.5, 3.5, 5.0):
                    for THA in (2.75 * deg, -2.75 * deg, 5.5 * deg, -5.5 * deg, 10.5 * deg, -10.5 * deg,
                                0.0, 20.0 * deg, 35.0 * deg):
                        for PHIA in (0.0, 0.01, -0.03):
                            cnt += 1
                            I, J, K = 1 + cnt % 6, 1 + cnt % 3, 1 + (cnt // 3) % 2
                            PC, DC = 1 + (cnt // 7) % 5, 1 + (cnt // 5) % 3
                            XS, YS = SH[cnt % 3], SH[(cnt // 3) % 3]
                            Ru = R * 0.4 if I in (3, 5) else R
                            Zu = 2.4 + Z * 0.2 if I in (3, 5) else (0.78 + Z * 0.2 if I in (4, 6) else Z)
                            _, v = F("rle155", -1., -1., Ru, Zu, PHIB, THA, PHIA, XS, YS, I, J, K, PC, DC)
                            ca, cb = quiet(rle.radiation_lengths, Ru, Zu, PHIB, THA, PHIA, XS, YS, I, J, K, PC, DC)
                            w = (f"R={Ru:g} Z={Zu:g} PHIB={PHIB:g} THA={THA:g} PHIA={PHIA:g} XS={XS:g} YS={YS:g}"
                                 f" I={I} J={J} K={K} PC={PC} DC={DC}")
                            S["RLE155 RADA"].add(v[0], ca, w)
                            S["RLE155 RADB"].add(v[1], cb, w)
                            RXY, CL = 1.3564 + 0.05 * (cnt % 3), 3.0
                            S["L"].add(F("l", THA, PHIB, PHIA, R, RXY, XS, YS, restype=D)[0],
                                       RadiatorE155.path_to_circle(THA, PHIB, PHIA, R, RXY, XS, YS), w)
                            S["ZEE"].add(F("zee", THA, PHIB, PHIA, Z, R, RXY, XS, YS, restype=D)[0],
                                         RadiatorE155.z_at_radius(THA, PHIB, PHIA, Z, R, RXY, XS, YS), w)
                            S["L2"].add(F("l2", THA, PHIB, PHIA, Z, R, RXY, CL, restype=D)[0],
                                        RadiatorE155.path_to_circle_xz(THA, PHIB, PHIA, Z, R, RXY, CL), w)
        for bad in range(3):   # invalid flags (error exits)
            I, J, K = (7 if bad == 0 else 2), (4 if bad == 1 else 2), (3 if bad == 2 else 2)
            _, v = F("rle155", -1., -1., 0.5, 1.0, 0.3, 0.05, 0.0, 0., 0., I, J, K, 2, 2)
            ca, cb = quiet(rle.radiation_lengths, 0.5, 1.0, 0.3, 0.05, 0.0, 0., 0., I, J, K, 2, 2)
            S["RLE155 RADA"].add(v[0], ca, "bad flag")
            S["RLE155 RADB"].add(v[1], cb, "bad flag")

        # ---- EG1a / EG1b ----
        for variant in (0, 1):
            rg = RadiatorEG1(variant == 1)
            sa, sb, sx = (("RLEG1B RADA", "RLEG1B RADB", "RADXY1") if variant else
                          ("RLEG1 RADA", "RLEG1 RADB", "RADXY"))
            fr, fxy = ("rleg1b", "radxy1") if variant else ("rleg1", "radxy")
            XYs = (0.0, 0.3, -0.5, 0.7)
            cnt = 0
            for X in XYs:
                for Y in XYs:
                    for Z in (-55.5, -55.4, -55.0, -54.8, -54.55, -54.5):
                        for THA in (0.0, 0.05, 0.15, 0.3, 0.6, -0.2):
                            for PHIA in (0.0, 0.03, -0.1):
                                cnt += 1
                                I = 1 + cnt % 4
                                Zu = -55.5 + (Z + 55.5) * 0.2 if I == 3 else Z
                                _, v = F(fr, -1., -1., X, Y, Zu, THA, PHIA, I)
                                ca, cb = quiet(rg.radiation_lengths, X, Y, Zu, THA, PHIA, I)
                                w = f"X={X:g} Y={Y:g} Z={Zu:g} THA={THA:g} PHIA={PHIA:g} I={I}"
                                S[sa].add(v[0], ca, w)
                                S[sb].add(v[1], cb, w)
                                ZP = -46.0 + cnt % 5
                                S[sx].add(F(fxy, THA, PHIA, X, Y, Zu, ZP, restype=D)[0],
                                          RadiatorEG1.radius_at_plane(THA, PHIA, X, Y, Zu, ZP), w)
            for Z in (-55.0, -55.45, -54.55):   # as used by INTEG1(B): on the axis, THA = 0
                for I in (1, 2):
                    _, v = F(fr, -1., -1., 0., 0., Z, 0., 0., I)
                    ca, cb = quiet(rg.radiation_lengths, 0., 0., Z, 0., 0., I)
                    S[sa].add(v[0], ca, "on axis")
                    S[sb].add(v[1], cb, "on axis")
                    if Z == -55.0:
                        print(f"  {'EG1B' if variant else 'EG1A'} I={I} z=-55: t_b={cb:.6f} t_a={ca:.6f}")

        stats = [S[n] for n in names]
        bad = compare.summary(f"test_targets (Python vs Fortran, {time.time() - t0:.0f} s; bit-identical required for E155 and the helpers)",
                              stats)
        self.assertEqual(bad, [])
        exact_required = ("RLE155 RADA", "RLE155 RADB", "L", "ZEE", "L2", "L143", "RADXY", "RADXY1")
        self.assertEqual([s.name for s in stats if s.name in exact_required and s.n_exact != s.n], [])


if __name__ == "__main__":
    unittest.main()
