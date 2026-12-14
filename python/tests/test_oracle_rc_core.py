# test_oracle_rc_core.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The RC core against the Fortran routines (same cases as the C++ test_rc_core):

* numerics.adaptive_simpson vs QUADMO1 (util_opt3.f), including the sequence of x values;
* numerics.RungeKuttaQuadrature vs ODEINT_EX1 (util_opt3.f);
* rc.eloss (BREMS, ELOSS_PROB, GAMMA, DEPOLARIZATION) vs eloss_prob.f; SPENCE;
* InternalRC.sigma_radiated vs SIGMAR (the whole sigmarNEW.f chain, all /PRINPLOT/ outputs);
* ExternalRC (externnew.f, extern.f).

Both implementations keep their own SAVEd state (integrand caches, model tables); the test
drives them through the same call sequence.

Grids: ``RCSLACPOL_QUICK=1`` -> the C++ "quick" subset; default -> all configurations
except "HE3 full ms" (the exact internal RC for 3He: about 5 minutes in C++, hours in
Python); ``RCSLACPOL_FULL=1`` -> everything, as the C++ test.
"""
import ctypes as C
import math
import os
import time
import unittest

from tests._setup import needs_oracle, fortran, compare, oracle_run_dir
from tests.test_oracle_sf2012 import sync_commons
from rcslacpol.context import Context
from rcslacpol import numerics
from rcslacpol.rc import eloss
from rcslacpol.rc.internal_rc import InternalRC, spence
from rcslacpol.rc.external_rc import ExternalRC
from rcslacpol.models.sf2012 import StructureFunctions2012

F = fortran.call
QUICK = os.environ.get("RCSLACPOL_QUICK", "") not in ("", "0")
FULL = os.environ.get("RCSLACPOL_FULL", "") not in ("", "0")

FUNCT = C.CFUNCTYPE(None, C.POINTER(C.c_double), C.POINTER(C.c_double), C.POINTER(C.c_double))


def testf(fun, x):
    if fun == 0:
        return math.sin(x) * math.exp(-x)
    if fun == 1:
        return 1.0 / math.sqrt(x + 1e-3)
    if fun == 2:
        return 1.0 / ((x - 0.3) * (x - 0.3) + 1e-4)
    if fun == 3:
        return x * x * x - 2.0 * x
    return math.exp(-50.0 * x * x) * math.cos(7.0 * x)


def ep_of_w2(E, th_deg, W2):
    M = 0.938272
    s2 = math.sin(th_deg * math.pi / 360.0) ** 2
    return (M * M + 2 * M * E - W2) / (2 * M + 4 * E * s2)


def sync_fix(inrc):
    """Copies the point settings of the Python InternalRC into /RADVARFIX2,3/ and /INFO/."""
    r2 = fortran.common("radvarfix2", fortran.RadVarFix2)
    r2.poltype = inrc.point.polarization_type.encode()[:4]
    r2.lepton = inrc.point.lepton.encode()[:4]
    r2.targ = inrc.point.target.encode()[:3]
    r3 = fortran.common("radvarfix3", fortran.RadVarFix3)
    p = inrc.point
    r3.PL, r3.PN, r3.XCUT = p.lepton_polarization, p.target_polarization, p.x_cut
    r3.TS_ALPHA, r3.TS_BETA, r3.SCAT_PHIR = p.target_spin_theta, p.target_spin_phi, p.scattering_phi
    info = fortran.common("info", fortran.Info)
    info.external = 1 if inrc.in_external_rc else 0
    info.next = inrc.slot


PP_MAP = (("SIGA", "born_unpol"), ("SIGP", "born_pol"), ("SIGELTAILA", "elastic_tail_unpol"),
          ("SIGELTAILP", "elastic_tail_pol"), ("SIGQTAILA", "quasielastic_tail_unpol"),
          ("SIGQTAILP", "quasielastic_tail_pol"), ("SIGINTAILA", "inelastic_tail_unpol"),
          ("SIGINTAILP", "inelastic_tail_pol"), ("SIGRADA", "radiated_unpol"), ("SIGRADP", "radiated_pol"),
          ("DVR", "delta_vr"), ("DELTA_I", "delta_internal_unpol"), ("DELTP_I", "delta_internal_pol"),
          ("A0", "asym_born"), ("ARAD_I", "asym_radiated_internal"),
          ("RAT1_I", "ratio_born_over_radiated_internal"), ("RAT2", "tail_fraction_unpol"),
          ("RAT3", "tail_fraction_pol"), ("ADIFF_I", "asym_difference_internal"), ("X", "x"), ("Y", "y"))

CONFIGS = [  # name, targ, poltype, intpeaking, multisoft, tail_on, fl_pol, fl_unpol, ipol, ipauli, pfermi, xcut
    ("NEU  peak", "NEU", "LONG", True, False, True, True, True, 1, 2, 0.0, 1.0),   # first: M=0 at GETREADY(1)
    ("NH3  peak", "NH3", "LONG", True, False, True, True, True, 1, 2, 0.0, 1.0),
    ("NH3  full", "NH3", "LONG", False, False, True, True, True, 1, 2, 0.0, 1.0),
    ("NH3  peak TRAN ms", "NH3", "TRAN", True, True, True, True, True, 1, 2, 0.0, 1.0),
    ("NH3  peak TRAN ipol5", "NH3", "TRAN", True, False, True, True, True, 5, 2, 0.0, 1.0),
    ("NH3  peak notail", "NH3", "LONG", True, False, False, False, True, 1, 2, 0.0, 0.8),
    ("NH3  full notail", "NH3", "LONG", False, False, False, False, True, 1, 2, 0.0, 0.8),
    ("HE3  peak", "HE3", "LONG", True, False, True, True, True, 1, 2, 0.17, 1.0),
    ("HE3  full ms", "HE3", "LONG", False, True, True, True, True, 1, 3, 0.17, 1.0),
    ("ND3  peak", "ND3", "LONG", True, False, True, True, True, 1, 2, 0.05, 1.0),
    ("LID  peak ipauli4", "LID", "LONG", True, False, True, True, True, 1, 4, 0.05, 1.0),
]
KINS = [(5.735, 15.0), (5.735, 35.0), (48.35, 5.5), (29.1, 10.5)]
W2S = (0.95, 1.3, 1.9, 3.0, 6.0)
EXT_CASES = [  # name, targ, extpeak, tail_on, fl_pol, fl_unpol, iext, tb, ta, E, th, w2, xcut
    ("E2N peak unpol", "NH3", True, True, False, True, 2, 0.026, 0.044, 48.35, 5.5, 3.0, 1.0),
    ("E2N peak pol", "NH3", True, True, True, False, 2, 0.026, 0.044, 48.35, 5.5, 3.0, 1.0),
    ("E2N peak notail", "NH3", True, False, False, True, 2, 0.026, 0.044, 48.35, 5.5, 3.0, 0.8),
    ("E1N unpol", "NH3", True, True, False, True, 2, 0.0, 0.044, 5.735, 25.0, 2.5, 1.0),
    ("E1N pol", "NH3", True, True, True, False, 2, 0.0, 0.044, 5.735, 25.0, 2.5, 1.0),
    ("E2N peak eg1b pol", "NH3", True, True, True, False, 2, 0.01, 0.02, 5.735, 25.0, 1.8, 1.0),
    ("E2N full unpol", "NH3", False, True, False, True, 2, 0.026, 0.044, 29.1, 10.5, 4.0, 1.0),
    ("E2N full pol", "NH3", False, True, True, False, 2, 0.026, 0.044, 29.1, 10.5, 4.0, 1.0),
    ("E2 (old) peak unpol", "NH3", True, True, False, True, 1, 0.026, 0.044, 48.35, 5.5, 3.0, 1.0),
    ("E1 (old) unpol", "NH3", True, True, False, True, 1, 0.0, 0.044, 5.735, 25.0, 2.5, 1.0),
]


@needs_oracle
class TestRCCore(unittest.TestCase):
    stats = {}

    @classmethod
    def S(cls, name):
        st = cls.stats.get(name)
        if st is None:
            st = cls.stats[name] = compare.Stat(name)
        return st

    def report(self, section, prefixes, t0):
        mine = [s for n, s in sorted(self.stats.items()) if n.startswith(prefixes)]
        bad = compare.summary(f"test_rc_core [{section}] (Python vs Fortran, {time.time() - t0:.0f} s)", mine)
        self.assertEqual(bad, [])

    # ---- 1. QUADMO -----------------------------------------------------------------------
    def test_1_quadmo(self):
        t0 = time.time()
        S = self.S
        lib = fortran.lib()
        for fun in range(5):
            xs_f = []

            def ftest(x, dum, res, fun=fun, xs_f=xs_f):
                xs_f.append(x[0])
                res[0] = testf(fun, x[0])
            cb = FUNCT(ftest)
            for eps in (1e-3, 1e-4, 1e-6, 1e-9):
                lo = 2.0 if fun == 3 else 0.0
                hi = -1.0 if fun == 3 else (5.0 if fun == 0 else 1.0)
                if fun == 4:
                    lo = -1.0
                xs_f.clear()
                xs_c = []
                ans_f, nl_f = C.c_double(0.), C.c_int(0)
                lib.quadmo1_(C.byref(ans_f), cb, C.byref(C.c_double(lo)), C.byref(C.c_double(hi)),
                             C.byref(C.c_double(eps)), C.byref(nl_f))

                def fc(x, fun=fun, xs_c=xs_c):
                    xs_c.append(x)
                    return testf(fun, x)
                ans_c, nl_c = numerics.adaptive_simpson(fc, lo, hi, eps)
                where = f"fun={fun} eps={eps:g} nevals F={len(xs_f)} P={len(xs_c)}"
                S("QUADMO answer").add(ans_f.value, ans_c, where)
                S("QUADMO nlvl").add(float(nl_f.value), float(nl_c), where)
                S("QUADMO #evals").add(float(len(xs_f)), float(len(xs_c)), where)
                for a, b in zip(xs_f, xs_c):
                    S("QUADMO x sequence").add(a, b, where)
        self.report("QUADMO", "QUADMO", t0)

    # ---- 2. ODEINT_EX1 ---------------------------------------------------------------------
    def test_2_odeint(self):
        t0 = time.time()
        S = self.S
        lib = fortran.lib()
        ode = numerics.RungeKuttaQuadrature()
        for fun in range(5):
            cb = FUNCT(lambda x, dum, res, fun=fun: res.__setitem__(0, testf(fun, x[0])))
            for eps in (5e-5, 3e-6):
                lo = 2.0 if fun == 3 else 0.01
                hi = -1.0 if fun == 3 else (5.0 if fun == 0 else 1.0)
                y_f = C.c_double(0.)
                nok, nbad = C.c_int(), C.c_int()
                lib.odeint_ex1_(C.byref(y_f), C.byref(C.c_int(1)), C.byref(C.c_double(lo)), C.byref(C.c_double(hi)),
                                C.byref(C.c_double(eps)), C.byref(C.c_double(0.01)), C.byref(C.c_double(1e-30)),
                                C.byref(nok), C.byref(nbad), cb, lib.rkqc_ex1_)
                y_c = ode.integrate(lambda x, fun=fun: testf(fun, x), 0.0, lo, hi, eps, 0.01, 1e-30)
                S("ODEINT_EX1 answer").add(y_f.value, y_c, f"fun={fun} eps={eps:g}")
        self.report("ODEINT_EX1", "ODEINT", t0)

    # ---- 3. eloss_prob.f, SPENCE -------------------------------------------------------------
    def test_3_eloss_spence(self):
        t0 = time.time()
        S = self.S
        lib = fortran.lib()
        lib.brems_.restype = C.c_double
        lib.eloss_prob_.restype = C.c_double
        lib.depolarization_.restype = C.c_double
        lib.gamma_.restype = C.c_double
        lib.spence_.restype = C.c_double
        bel = fortran.common("b_eloss", fortran.BEloss)
        d = C.c_double
        for z in (1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 13.0, 14.0, 26.0):
            for i in range(60):
                y = 1e-6 * 1.3 ** i
                if y >= 1:
                    break
                fz_f, b_f = d(0.), d(0.)
                rf = lib.brems_(C.byref(d(y)), C.byref(d(z)), C.byref(fz_f), C.byref(b_f))
                rc, fz_c, b_c = eloss.bremsstrahlung_spectrum(y, z)
                where = f"Z={z:g} y={y:g}"
                S("ELOSS BREMS").add(rf, rc, where)
                S("ELOSS BREMS FZ").add(fz_f.value, fz_c, where)
                S("ELOSS BREMS B").add(b_f.value, b_c, where)
                for t in (1e-4, 0.01, 0.05):
                    e0 = 5.0
                    e = e0 * (1 - y)
                    pf = lib.eloss_prob_(C.byref(d(e0)), C.byref(d(e)), C.byref(d(t)), C.byref(d(z)),
                                         C.byref(C.c_int(0)))
                    bc = eloss.BremsstrahlungConstants()
                    pc = eloss.energy_loss_probability(e0, e, t, z, False, bc)
                    S("ELOSS ELOSS_PROB").add(pf, pc, where)
                    S("ELOSS ELOSS_PROB /B_ELOSS/ FZ").add(bel.FZ, bc.F_Z, where)
                    S("ELOSS ELOSS_PROB /B_ELOSS/ BZ").add(bel.BZ, bc.b, where)
                    S("ELOSS DEPOLARIZATION").add(
                        lib.depolarization_(C.byref(d(e0)), C.byref(d(e)), C.byref(d(z))),
                        eloss.bremsstrahlung_depolarization(e0, e, z), where)
        rcon = fortran.common("radconst", fortran.RadConst)
        rcon.PI2 = 3.141592654 * 3.141592654   # as set by GETREADY
        for i in range(200):
            x = -3.0 + 0.0301 * i
            S("ELOSS GAMMA (eloss_prob.f)").add(lib.gamma_(C.byref(d(x))), eloss.gamma_function_polynomial(x), f"x={x:g}")
            s = -50.0 + 0.5 * i
            if s == 0:
                continue
            for sx in (s, 1.0 / s, s / 51.0):
                S("ELOSS SPENCE").add(lib.spence_(C.byref(d(sx))), spence(sx, rcon.PI2), f"x={sx:g}")
        self.report("eloss_prob.f, SPENCE", "ELOSS", t0)

    # ---- 4./5. SIGMAR and the external RC ----------------------------------------------------
    def test_4_sigmar_extern(self):
        t0 = time.time()
        S = self.S
        oracle_run_dir()
        ctx = Context()
        fl, rcn = ctx.flags, ctx.run_constants
        fl.g2_model_code = 1
        fl.dis_A1_model_code = 4
        fl.unpolarized_sf_choice = 11
        fl.resonance_asymmetry_choice = 11
        fl.polarized_resonance_code = 1
        fl.form_factor_model_code = 20
        fl.beam_depolarization = True
        rcn.integration_tolerance = 1.0e-4
        rcn.ode_first_step = 0.01
        rcn.ode_min_step = 1.0e-30
        sf = StructureFunctions2012(ctx, os.getcwd())
        inrc = InternalRC(ctx, sf)
        ex = ExternalRC(ctx, inrc)
        inrc.point.lepton = "ELEC"
        inrc.point.lepton_polarization = -1.0
        inrc.point.target_polarization = 1.0
        pp = fortran.common("prinplot", fortran.PrinPlot)
        rcon = fortran.common("radconst", fortran.RadConst)
        insi = fortran.common("instructi", fortran.InstructI)
        r3 = fortran.common("radvarfix3", fortran.RadVarFix3)
        cfgs, kins, ecs = CONFIGS, KINS, EXT_CASES
        if QUICK:
            cfgs, kins, ecs = CONFIGS[:3], KINS[:2], EXT_CASES[:2]
        npt = 0
        for (name, targ, poltype, intpeak, ms, tail_on, fl_pol, fl_unpol, ipol, ipauli, pfermi, xcut) in cfgs:
            if name == "HE3  full ms" and not FULL:
                print(f"  config {name:<22s} skipped (set RCSLACPOL_FULL=1)", flush=True)
                continue
            tc = time.time()
            fl.internal_peaking, fl.multi_soft_photons, fl.tails_on = intpeak, ms, tail_on
            fl.do_polarized, fl.do_unpolarized = fl_pol, fl_unpol
            fl.g2_model_code, fl.pauli_suppression_code = ipol, ipauli
            rcn.fermi_momentum = pfermi
            inrc.point.target, inrc.point.polarization_type, inrc.point.x_cut = targ, poltype, xcut
            sync_commons(ctx)
            if ipauli == 4:
                F("q_e_vanorden_initnew", 1., 2., pfermi, 1)
                sf.van_orden_init(1.0, 2.0, pfermi, 1)
            slow = targ in ("ND3", "LID")   # deuteron models are slow: fewer points
            for (E, th) in kins:
                for w2 in W2S:
                    if slow and w2 not in (1.3, 3.0):
                        continue
                    EP = ep_of_w2(E, th, w2)
                    if EP < 0.3:
                        continue
                    npt += 1
                    inrc.slot = 1 + (npt % 499)
                    inrc.in_external_rc = False
                    sync_fix(inrc)
                    where = f"{name} E={E:g} th={th:g} W2={w2:g}"
                    rf, _ = F("sigmar", E, EP, th, restype=C.c_double)
                    rp = inrc.sigma_radiated(E, EP, th)
                    tag = f"SIGMAR[{targ}]"
                    S(tag + " return").add(rf, rp, where)
                    i, n = inrc.slot - 1, inrc.slot
                    for fname, pname in PP_MAP:
                        S(f"{tag} {fname}").add(getattr(pp, fname)[i], getattr(inrc.results, pname)[n], where)
                    S("/RADCONST/ M").add(rcon.M, rcn.target_mass, where)
                    S("/RADCONST/ MPITHR").add(rcon.MPITHR, rcn.pion_threshold_MX2, where)
                    S("/INSTRUCTi/ IFFMOD").add(float(insi.iffmod), float(fl.form_factor_model_code), where)
                    S("/RADVARFIX3/ W2").add(r3.W2, inrc.point.W2, where)
                    S("/RADVARFIX3/ TR").add(r3.TR, inrc.point.t_r, where)
            print(f"  config {name:<22s} done in {time.time() - tc:7.1f} s", flush=True)

        kl = fortran.common("kinlist", fortran.KinList)
        bel = fortran.common("b_eloss", fortran.BEloss)
        for (name, targ, extpeak, tail_on, fl_pol, fl_unpol, iext, tb, ta, E, th, w2, xcut) in ecs:
            tc = time.time()
            fl.internal_peaking, fl.multi_soft_photons = True, False
            fl.external_peaking, fl.tails_on = extpeak, tail_on
            fl.do_polarized, fl.do_unpolarized = fl_pol, fl_unpol
            fl.g2_model_code, fl.pauli_suppression_code, fl.external_code = 1, 2, iext
            inrc.point.target, inrc.point.polarization_type, inrc.point.x_cut = targ, "LONG", xcut
            inrc.slot = 500
            inrc.in_external_rc = True
            sync_commons(ctx)
            sync_fix(inrc)
            EP = ep_of_w2(E, th, w2)
            kl.E0, kl.EPFINAL, kl.THETA, kl.E, kl.Z, kl.XCUT = E, EP, th, 0.0, 7.0, xcut
            k = ex.kin
            k.E_beam, k.E_prime, k.theta_deg, k.E_vertex, k.Z_eff, k.x_cut = E, EP, th, 0.0, 7.0, xcut
            if iext == 2:
                if tb > 0:
                    _, v = F("extern2new", tb, ta, 0.)
                    ac = ex.sigma_external_new(tb, ta)
                else:
                    _, v = F("extern1new", ta, 0.)
                    ac = ex.sigma_external_new_after_only(ta)
            else:
                if tb > 0:
                    _, v = F("extern2", tb, ta, 0.)
                    ac = ex.sigma_external_old(tb, ta)
                else:
                    _, v = F("extern1", ta, 0.)
                    ac = ex.sigma_external_old_after_only(ta)
            af = v[-1]
            where = f"{name} E={E:g} th={th:g} W2={w2:g}"
            S("EXTERN answer").add(af, ac, where)
            S("EXTERN /KINLIST/ E").add(kl.E, ex.kin.E_vertex, where)
            S("EXTERN /B_ELOSS/ FZ").add(bel.FZ, ex.brems_constants.F_Z, where)
            print(f"  external {name:<22s} F={af:.10e} P={ac:.10e}  ({time.time() - tc:6.1f} s)", flush=True)
        self.report("SIGMAR, EXTERN", ("SIGMAR", "/", "EXTERN"), t0)


if __name__ == "__main__":
    unittest.main()
