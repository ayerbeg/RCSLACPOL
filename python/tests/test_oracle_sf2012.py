# test_oracle_sf2012.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The 2012 model set (newSFs.f, DSFs.f, Yoni.f, sek_me.f) and the form factors against the
Fortran routines.  Same grids as the C++ test_sf2012.  Runs in a fresh directory (Yoni.out
is opened with STATUS='NEW') with the validation overlay of the neutron A1 fit files
(tests/data, see defect B21).

Each section is a separate test method; ``RCSLACPOL_QUICK=1`` thins the grids (every
third point) for a fast check.
"""
import os
import time
import unittest

from tests._setup import needs_oracle, fortran, compare, oracle_run_dir
from rcslacpol.context import Context
from rcslacpol.models import form_factors as ffm
from rcslacpol.models.sf2012 import StructureFunctions2012

F = fortran.call
QUICK = os.environ.get("RCSLACPOL_QUICK", "") not in ("", "0")
STEP = 3 if QUICK else 1
TARGETS = "PND3"


def xg(i):
    return 0.005 + 0.0331 * i          # i = 0..29 -> 0.005 .. 0.965


def q2g(j):
    return 0.01 * 1.35 ** j            # j = 0..25 -> 0.01 .. 18.3


def sync_commons(ctx):
    """Copies the Python context into the Fortran COMMON blocks."""
    f, r = ctx.flags, ctx.run_constants
    L = fortran.common("instructl", fortran.InstructL)
    for name, v in (("intpeaking", f.internal_peaking), ("fl_pol", f.do_polarized), ("fl_unpol", f.do_unpolarized),
                    ("nmc", f.legacy_nmc), ("nores", f.suppress_resonances), ("bodek1", f.legacy_bodek1),
                    ("error", f.legacy_error), ("targneg", f.radiators_minus_5pct),
                    ("targpos", f.radiators_plus_5pct), ("deltest", f.external_cut_test),
                    ("ztest", f.external_Z_test), ("tail_on", f.tails_on), ("extpeaking", f.external_peaking),
                    ("depol", f.beam_depolarization), ("multisoft", f.multi_soft_photons)):
        setattr(L, name, 1 if v else 0)
    I = fortran.common("instructi", fortran.InstructI)
    for name, v in (("iunpol", f.unpolarized_model_code), ("ipol", f.g2_model_code),
                    ("iffmod", f.form_factor_model_code), ("ipauli", f.pauli_suppression_code),
                    ("ipolres", f.polarized_resonance_code), ("ia1", f.dis_A1_model_code),
                    ("iexternal", f.external_code), ("asymchoice", f.resonance_asymmetry_choice),
                    ("sfchoice", f.unpolarized_sf_choice)):
        setattr(I, name, v)
    R = fortran.common("radconst", fortran.RadConst)
    for name, v in (("M", r.target_mass), ("ML", r.lepton_mass), ("AOP", r.alpha_over_pi),
                    ("EU2", r.charge_u_squared), ("ED2", r.charge_d_squared), ("M2", r.target_mass2),
                    ("ML2", r.lepton_mass2), ("MMU2", r.muon_mass2), ("MTAU2", r.tau_mass2),
                    ("MPITHR", r.pion_threshold_MX2), ("PI2", r.pi_squared), ("EPS", r.integration_tolerance),
                    ("H1", r.ode_first_step), ("HMIN", r.ode_min_step), ("PFERMI", r.fermi_momentum)):
        setattr(R, name, v)


@needs_oracle
class TestSF2012(unittest.TestCase):
    """One shared model instance, as the C++ test (state carries over between sections)."""
    stats = {}

    @classmethod
    def setUpClass(cls):
        cls.run_dir = oracle_run_dir()
        ctx = Context()
        fl = ctx.flags
        fl.internal_peaking = fl.external_peaking = True
        fl.do_polarized = fl.do_unpolarized = True
        fl.g2_model_code = 1
        fl.dis_A1_model_code = 4
        fl.unpolarized_sf_choice = 11
        fl.resonance_asymmetry_choice = 11
        fl.pauli_suppression_code = 2
        fl.polarized_resonance_code = 1
        ctx.run_constants.fermi_momentum = 0.05
        sync_commons(ctx)
        cls.ctx = ctx
        cls.sf = StructureFunctions2012(ctx, cls.run_dir)

    @classmethod
    def S(cls, name):
        st = cls.stats.get(name)
        if st is None:
            st = cls.stats[name] = compare.Stat(name)
        return st

    def report(self, section, names_prefix, t0):
        mine = [s for n, s in sorted(self.stats.items()) if n.startswith(names_prefix)]
        bad = compare.summary(f"test_sf2012 [{section}] (Python vs Fortran, {time.time() - t0:.0f} s)", mine)
        self.assertEqual(bad, [])

    # ---- form factors ------------------------------------------------------------------
    def test_1_form_factors(self):
        t0 = time.time()
        S = self.S
        for i in range(400):
            q2 = 1e-3 * 1.04 ** i if i < 300 else 0.69 + (i - 300) * 0.0012
            where = f"Q2={q2:.6g}"
            for ig in (21, 22):
                _, v = F("newform", ig, q2, 0., 0., 0., 0.)
                f = ffm.nucleon_form_factors(ig, q2)
                t = f"FF NewFORM{ig}"
                S(t + " GEp").add(v[2], f.GEp, where)
                S(t + " GEn").add(v[3], f.GEn, where)
                S(t + " GMp").add(v[4], f.GMp, where)
                S(t + " GMn").add(v[5], f.GMn, where)
            _, v = F("ffdnew", q2, 0., 0.)
            ge, gm = ffm.deuteron_form_factors(q2)
            S("FF FFDnew GE").add(v[1], ge, where)
            S("FF FFDnew GM").add(v[2], gm, where)
            _, v = F("ffhe3new", q2, 0., 0.)
            ge, gm = ffm.he3_form_factors(q2)
            S("FF FFHE3new GE").add(v[1], ge, where)
            S("FF FFHE3new GM").add(v[2], gm, where)
        self.report("form factors", "FF ", t0)

    # ---- F1F2new for all SFchoice, targets, suppress ------------------------------------
    def test_2_f1f2new(self):
        t0 = time.time()
        ctx, sf, S = self.ctx, self.sf, self.S
        for sfc in range(11, 20):
            ctx.flags.unpolarized_sf_choice = sfc
            sync_commons(ctx)
            for t in TARGETS:
                for sup in (0, 1):
                    for j in range(0, 26, STEP):
                        for i in range(0, 30, STEP):
                            x, q2 = xg(i), q2g(j)
                            where = f"SF{sfc} {t} sup={sup} x={x:.6g} Q2={q2:.6g}"
                            _, v = F("f1f2new", x, q2, t, 0., 0., 0., bool(sup))
                            cF1, cF2, cSP = sf.unpolarized_F1F2(x, q2, t, sup != 0)
                            S(f"F1F2new F1 {t}").add(v[3], cF1, where)
                            S(f"F1F2new F2 {t}").add(v[4], cF2, where)
                            S(f"F1F2new SIGNP {t}").add(v[5], cSP, where)
        ctx.flags.unpolarized_sf_choice = 11
        sync_commons(ctx)
        self.report("F1F2new", "F1F2new", t0)

    # ---- sek_me / A1new -----------------------------------------------------------------
    def test_3_a1(self):
        t0 = time.time()
        ctx, sf, S = self.ctx, self.sf, self.S
        for ia1 in (4, 5, 6):
            ctx.flags.dis_A1_model_code = ia1
            sync_commons(ctx)
            for t in TARGETS:
                for j in range(0, 26, STEP):
                    for i in range(0, 30, STEP):
                        x, q2 = xg(i), q2g(j)
                        where = f"IA1={ia1} {t} x={x:.6g} Q2={q2:.6g}"
                        _, v = F("a1new", x, q2, t, 0.3, -9.)
                        csp, ca1 = sf.dis_A1(x, q2, t, 0.3)
                        S(f"A1 A1new A1 {t}").add(v[4], ca1, where)
                        S(f"A1 A1new SIGNP {t}").add(v[3], csp, where)
                        if ia1 == 4:
                            w2 = 0.939 * 0.939 + q2 * (1 / x - 1)
                            _, v = F("sek_me", w2, q2, t, 0.3, 0., 0.)
                            csp2, caa, cda = sf.dis_A1_fit(w2, q2, t, 0.3)
                            S(f"A1 sek_me A1 {t}").add(v[4], caa, where)
                            S(f"A1 sek_me delA1 {t}").add(v[5], cda, where)
        ctx.flags.dis_A1_model_code = 4
        sync_commons(ctx)
        self.report("A1new, sek_me", "A1 ", t0)

    # ---- G2TW3new ---------------------------------------------------------------------
    def test_4_g2tw3(self):
        t0 = time.time()
        S = self.S
        for ip in (1, 2, 3):
            for t in TARGETS:
                for j in range(26):
                    for i in range(30):
                        x, q2 = xg(i), q2g(j)
                        _, v = F("g2tw3new", x, q2, t, ip, -5.)
                        cm = StructureFunctions2012.g2_twist3(x, q2, t, ip, -5.)
                        S("G2TW3new").add(v[4], cm, f"IP={ip} {t} x={x:.6g} Q2={q2:.6g}")
        self.report("G2TW3new", "G2TW3new", t0)

    # ---- G1G2DIS for IPOL 1..7 ------------------------------------------------------------
    def test_5_g1g2dis(self):
        t0 = time.time()
        ctx, sf, S = self.ctx, self.sf, self.S
        for ipol in range(1, 8):
            ctx.flags.g2_model_code = ipol
            sync_commons(ctx)
            for t in TARGETS:
                for a2in in (0.0, 0.05):
                    for j in range(0, 26, 2 * STEP):
                        for i in range(0, 30, 2 * STEP):
                            x, q2, th = xg(i), q2g(j), 7.0
                            _, v = F("g1g2dis", x, q2, th, t, 0., 0., 0., a2in, 0., 0.)
                            c = sf.dis_g1g2(x, q2, th, t, 0., a2in)
                            where = f"IPOL={ipol} {t} A2in={a2in:g} x={x:.6g} Q2={q2:.6g}"
                            for k, nm in enumerate(("G1", "G2", "A1", "A2", "G1F1", "IX")):
                                S("G1G2DIS " + nm).add(v[4 + k], c[k], where)
        ctx.flags.g2_model_code = 1
        sync_commons(ctx)
        self.report("G1G2DIS", "G1G2DIS", t0)

    # ---- G1G2new for AsymChoice 11..15 --------------------------------------------------
    def test_6_g1g2new(self):
        t0 = time.time()
        ctx, sf, S = self.ctx, self.sf, self.S
        for ac in range(11, 16):
            ctx.flags.resonance_asymmetry_choice = ac
            sync_commons(ctx)
            for t in TARGETS:
                for j in range(0, 26, STEP):
                    for i in range(0, 30, STEP):
                        x, q2, th = xg(i), q2g(j), 7.0
                        _, v = F("g1g2new", x, q2, th, t, 0., 0., 0., 0.)
                        c = sf.polarized_g1g2(x, q2, th, t)
                        where = f"AC={ac} {t} x={x:.6g} Q2={q2:.6g}"
                        for k, nm in enumerate(("G1", "G2", "A1", "A2")):
                            S(f"G1G2new {t} {nm}").add(v[4 + k], c[k], where)
        ctx.flags.resonance_asymmetry_choice = 11
        sync_commons(ctx)
        self.report("G1G2new", "G1G2new", t0)

    # ---- Yoni and DSFs directly -----------------------------------------------------------
    def test_7_yoni_dsfs(self):
        t0 = time.time()
        sf, S = self.sf, self.S
        for yi in (1, 2, 3):
            for j in range(0, 26, 3 * STEP):
                for i in range(0, 30, 2 * STEP):
                    x, q2 = xg(i), q2g(j)
                    where = f"YI={yi} x={x:.6g} Q2={q2:.6g}"
                    for t in "PN":
                        _, v = F("yoni", x, q2, t, yi, 0., 0., 0., 0., 0., 0., 0., False)
                        c = sf.smeared_nucleon(x, q2, t, yi, False)
                        for k, nm in enumerate(("F1", "F2", "R", "g1", "g2", "A1", "A2")):
                            S(f"Yoni {t} {nm}").add(v[4 + k], c[k], where)
                    _, v = F("dsfs", x, q2, yi, 0., 0., 0., 0., 0., 0., 0., False)
                    c = sf.deuteron_structure_functions(x, q2, yi, False)
                    for k, nm in enumerate(("F1", "F2", "R", "G1", "G2", "A1", "A2")):
                        S(f"DSFs {nm}").add(v[3 + k], c[k], where)
        self.report("Yoni, DSFs", "Yoni", t0)
        self.report("DSFs", "DSFs", t0)

    # ---- ELASnew and Pauli suppression ----------------------------------------------------
    def test_8_elasnew(self):
        t0 = time.time()
        ctx, sf, S = self.ctx, self.sf, self.S
        F("q_e_vanorden_initnew", 1., 2., 0.05, 1)
        sf.van_orden_init(1., 2., 0.05, 1)
        etarg = ("NH3", "ND3", "LID", "HE3", "NEU")
        emass = (0.938272, 1.87561339, 1.87561339, 2.80841, 0.938272)
        for pf in (0.05, 0.17):
            ctx.run_constants.fermi_momentum = pf
            sync_commons(ctx)
            for ip in (1, 2, 3, 4):
                for k in range(5):
                    for itail in (1, 2):
                        for j in range(60):
                            q2, e0, m = 0.005 * 1.12 ** j, 5.7, emass[k]
                            if ip == 4 and j % 6:
                                continue   # Van Orden is slow
                            _, v = F("elasnew", 20, ip, q2, e0, etarg[k], itail, m, -1., -1., -1., -1.)
                            c = sf.elastic_structure_functions(20, ip, q2, e0, etarg[k], itail, m, -1., -1., -1., -1.)
                            where = f"{etarg[k]} IPAULI={ip} ITAIL={itail} PF={pf:g} Q2={q2:.6g}"
                            S("ELASnew W1").add(v[7], c[1], where)
                            S("ELASnew W2").add(v[8], c[2], where)
                            S("ELASnew G1").add(v[9], c[3], where)
                            S("ELASnew G2").add(v[10], c[4], where)
                            S("ELASnew IFFMOD").add(float(v[0]), float(c[0]), where)
        ctx.run_constants.fermi_momentum = 0.05
        sync_commons(ctx)
        self.report("ELASnew", "ELASnew", t0)

    # ---- INELnew (unpolarized+polarized, and polarized only) ------------------------------
    def test_9_inelnew(self):
        t0 = time.time()
        ctx, sf, S = self.ctx, self.sf, self.S
        for mode in (0, 1):
            ctx.flags.do_unpolarized = (mode == 0)
            sync_commons(ctx)
            for t in TARGETS:
                for j in range(0, 24, STEP):
                    for i in range(0, 24, STEP):
                        if t == 'D' and (i % 3 or j % 3):
                            continue   # deuteron (Yoni) is slow
                        E, th, EP = 5.7, 4.0 + 1.0 * j, 0.4 + i * 0.22
                        if EP >= E:
                            continue
                        _, v = F("inelnew", E, EP, th, t, 0., 0., 0., 0.)
                        c = sf.inelastic_structure_functions(E, EP, th, t)
                        where = f"mode={mode} {t} E={E:g} EP={EP:.6g} TH={th:g}"
                        for k, nm in enumerate(("W1", "W2", "G1", "G2")):
                            S(f"INELnew {t} {nm}").add(v[4 + k], c[k], where)
        ctx.flags.do_unpolarized = True
        sync_commons(ctx)
        self.report("INELnew", "INELnew", t0)


if __name__ == "__main__":
    unittest.main()
