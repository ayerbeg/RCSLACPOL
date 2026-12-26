"""Model figures of the Physics manual (kinematic plane, transition weight, F2, R, A1, g1
and g2, form factors and Pauli suppression, energy loss).

Written by: Carlos Ayerbe Gayoso <gayoso@jlab.org> / with Claude (Anthropic)
Version 0.3, December 2026.

All model curves are computed with the package itself (2021 model set, the default, with
the nominal choices).  Run from this directory:  python3 model_figures.py  (about 20 s);
the PDFs are written here.  make_figures.py makes the anatomy figures.
"""
import io, os, sys
from contextlib import redirect_stdout
from math import sin, cos, sqrt, pi, radians, atan, log
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))   # python/
sys.path.insert(0, PACKAGE_ROOT)
from rcslacpol.context import Context
from rcslacpol.models.sf2021 import StructureFunctions2021
from rcslacpol.models.sf2012 import StructureFunctions2012
from rcslacpol.models import form_factors as ff, r1998
from rcslacpol.models.allm07 import Allm07
from rcslacpol.rc import eloss

DATA = os.path.join(PACKAGE_ROOT, "rcslacpol", "data")
M = 0.938272
C = ["#1F5E73", "#B5651D", "#5E8C31", "#7A4F9A", "#B23A48", "#5E6B70"]
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7.5,
                     "figure.dpi": 150, "axes.grid": True, "grid.alpha": 0.25,
                     "lines.linewidth": 1.3})


def model(cls=StructureFunctions2021, sf=11, ia1=4, target="NH3"):
    ctx = Context()
    f = ctx.flags
    f.target, f.unpolarized_sf_choice, f.dis_A1_model_code = target, sf, ia1
    f.resonance_asymmetry_choice, f.g2_model_code, f.polarized_model_code = 11, 1, 1
    f.do_polarized = f.do_unpolarized = True
    with redirect_stdout(io.StringIO()):
        return ctx, cls(ctx, DATA)


def x_of(W2, Q2):
    return Q2 / (W2 - M * M + Q2)


def quiet(fn, *a):
    with redirect_stdout(io.StringIO()):
        return fn(*a)


def save(fig, name):
    fig.savefig(os.path.join(HERE, name), bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------- 1. kinematic plane
def fig_plane():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3))
    ax = axs[0]
    # model regions (2021 set, SFchoice <= 22; 2012 dashed)
    ax.fill_between([1.159, 6], 0.01, 8, color=C[1], alpha=0.13, lw=0)
    ax.fill_between([6, 10], 0.01, 12, color=C[0], alpha=0.10, lw=0)
    ax.fill_between([1.159, 6], 8, 12, color=C[0], alpha=0.10, lw=0)
    ax.plot([1.159, 10, 10], [12, 12, 0.01], color=C[0], lw=1.0)
    ax.plot([6, 6], [0.01, 8], color=C[0], lw=0.6); ax.plot([1.159, 6], [8, 8], color=C[0], lw=0.6)
    ax.plot([1.159, 9, 9], [10, 10, 0.01], color=C[5], lw=0.9, ls="--")
    for v in (M * M, 1.159, 4.0):
        ax.axvline(v, color=C[5], lw=0.6, ls=":")
    ax.text(0.83, 0.013, "elastic", rotation=90, fontsize=6, color=C[5])
    ax.text(4.1, 0.013, "W=2 GeV", rotation=90, fontsize=6, color=C[5])
    ax.text(1.6, 1.0, "resonance\nfit only", fontsize=6.5, color=C[1])
    ax.text(6.3, 0.03, "blend", fontsize=6.5, color=C[0], rotation=90)
    ax.text(20, 1.0, "DIS model\nonly", fontsize=6.5, color="k")
    ax.text(1.3, 14, "dashed: 2012 limits", fontsize=6, color=C[5])
    pts = {"E142": [(22.66, 12, 4.5), (22.66, 8, 7), (22.66, 16, 4.5)],
           "E143": [(29.1, 20, 4.5), (29.1, 12, 7), (29.1, 15, 4.5)],
           "E154": [(5.7, 2, 15.5), (5.7, 1.5, 18), (5.7, 1, 35), (5.7, 0.8, 45)],
           "E155": [(48.3, 20, 5.5), (48.3, 15, 2.75), (48.3, 10, 10.5)],
           "EG1b": [(5.735, 3, 20), (5.735, 2, 30), (5.735, 4, 12)]}
    for i, (lab, ps) in enumerate(pts.items()):
        q = [4 * E * Ep * sin(radians(t) / 2) ** 2 for E, Ep, t in ps]
        w = [M * M + 2 * M * (E - Ep) - qq for (E, Ep, t), qq in zip(ps, q)]
        ax.plot(w, q, "osD^v"[i], color=C[i], ms=4, label=lab, ls="none")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.8, 80); ax.set_ylim(0.01, 30)
    ax.set_xlabel(r"$W^2$ (GeV$^2$)"); ax.set_ylabel(r"$Q^2$ (GeV$^2$)")
    ax.legend(loc="lower right", fontsize=6.3, framealpha=0.9, title="test cases", title_fontsize=6.3)
    ax.set_title("(a) model regions and the package test kinematics", fontsize=8.5)
    # (b) the peaking-approximation lines of two measured points
    ax = axs[1]
    for i, (E, Ep, th, lab) in enumerate(((29.1, 12.0, 7.0, "E143: 29.1 GeV, E'=12 GeV, 7°"),
                                          (2.3, 1.2, 20.0, "EG1b: 2.3 GeV, E'=1.2 GeV, 20°"))):
        s2 = sin(radians(th) / 2) ** 2
        Q2m, W2m = 4 * E * Ep * s2, M * M + 2 * M * (E - Ep) - 4 * E * Ep * s2
        Es = np.linspace(E, Ep, 2000)          # s-peak: lower beam energy, E' fixed
        q = 4 * Es * Ep * s2; w = M * M + 2 * M * (Es - Ep) - q
        k = w >= M * M
        ax.plot(x_of(w[k], q[k]), q[k], color=C[i], ls="-", label=lab + " s-peak")
        Eps = np.linspace(Ep, E, 2000)          # p-peak: E fixed, higher E'
        q = 4 * E * Eps * s2; w = M * M + 2 * M * (E - Eps) - q
        k = w >= M * M
        ax.plot(x_of(w[k], q[k]), q[k], color=C[i], ls="--", label="  p-peak")
        ax.plot([x_of(W2m, Q2m)], [Q2m], "o", color=C[i], ms=4)
    xx = np.logspace(-3, 0, 300)
    for W, ls in ((1.2, ":"), (2.0, "-.")):
        ax.plot(xx, (W * W - M * M) * xx / (1 - xx + 1e-12), color=C[5], lw=0.7, ls=ls)
    ax.text(0.55, 0.06, "W=1.2", fontsize=6.5, color=C[5]); ax.text(0.2, 0.03, "W=2", fontsize=6.5, color=C[5])
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-2, 1.05); ax.set_ylim(1e-2, 20)
    ax.set_xlabel(r"$x$"); ax.set_ylabel(r"$Q^2$ (GeV$^2$)")
    ax.legend(loc="upper left", fontsize=6.3, framealpha=0.9)
    ax.set_title("(b) kinematics sampled by the tails", fontsize=8.5)
    fig.tight_layout(); save(fig, "fig_plane.pdf")


# ---------------------------------------------------------------- 2. blending weight
def blend_weight(W2, Q2, q2lo, q2hi, w2lo, w2hi):
    if Q2 >= q2hi or W2 >= w2hi:
        return 1.0
    a = (Q2 - q2lo) / (q2hi - q2lo) if Q2 > q2lo else 0.0
    if W2 > w2lo:
        a = a + (1 - a) * (W2 - w2lo) / (w2hi - w2lo)
    return sin(a * pi / 2) ** 2


def fig_blend():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    W2 = np.linspace(1, 14, 261); Q2 = np.linspace(0, 16, 321)
    for ax, lim, t in ((axs[0], (4, 10, 6, 9), "2012 set"), (axs[1], (8, 12, 6, 10), "2021 set (SFchoice 10–22)")):
        Z = np.array([[blend_weight(w, q, *lim) for w in W2] for q in Q2])
        cs = ax.contourf(W2, Q2, Z, levels=np.linspace(0, 1, 11), cmap="BuPu")
        ax.contour(W2, Q2, Z, levels=[0.5], colors="k", linewidths=0.6)
        ax.set_title(t, fontsize=8.5); ax.set_xlabel(r"$W^2$ (GeV$^2$)")
        ax.grid(False)
    axs[0].set_ylabel(r"$Q^2$ (GeV$^2$)")
    fig.colorbar(cs, ax=axs, label="weight of the DIS model", shrink=0.9)
    save(fig, "fig_blend.pdf")


# ---------------------------------------------------------------- 3. F2 proton, models
def fig_F2p():
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.7))
    ctx, sf = model()
    allm = Allm07(DATA)
    W = np.linspace(1.08, 3.2, 300)
    for ax, Q2 in zip(axs, (0.5, 2.0, 6.0)):
        for code, lab, c in ((11, "CB09 (default)", C[0]), (10, "CB07", C[5]),
                             (20, "CK14", C[1]), (23, "Christy21", C[2])):
            ctx.flags.unpolarized_sf_choice = code
            F2 = [quiet(sf.unpolarized_F1F2, x_of(w * w, Q2), Q2, 'P')[1] for w in W]
            ax.plot(W, F2, color=c, label=lab, lw=1.0 if code != 11 else 1.5)
        F2a = [allm.evaluate(x_of(w * w, Q2), Q2, w * w, 2).F2 for w in W]
        ax.plot(W, F2a, color="k", ls=":", lw=1.0, label="ALLM07 alone")
        ax.set_title(rf"$Q^2={Q2}$ GeV$^2$", fontsize=8.5); ax.set_xlabel(r"$W$ (GeV)")
    axs[0].set_ylabel(r"$F_2^p$"); axs[0].legend(fontsize=6.3)
    fig.tight_layout(); save(fig, "fig_F2p.pdf")


# ---------------------------------------------------------------- 4. targets and n/p
def fig_targets():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ctx, sf = model(target="ND3")
    Q2 = 1.5
    W = np.linspace(1.0, 3.0, 160)
    for tgt, lab, c, norm in (('P', "p", C[0], 1), ('N', "n", C[1], 1), ('3', r"$^3$He / 3", C[2], 3)):
        F2 = [quiet(sf.unpolarized_F1F2, x_of(w * w, Q2), Q2, tgt)[1] / norm for w in W]
        axs[0].plot(W, F2, color=c, label=lab)
    F2d = [quiet(sf.deuteron_structure_functions, x_of(w * w, Q2), Q2, 2)[1] / 2 for w in W]
    axs[0].plot(W, F2d, color=C[3], label="d (smeared p+n) / 2")
    axs[0].set_xlabel(r"$W$ (GeV)"); axs[0].set_ylabel(r"$F_2$ per nucleon")
    axs[0].set_title(rf"(a) $Q^2={Q2}$ GeV$^2$, 2021 set, CB09", fontsize=8.5)
    axs[0].legend(fontsize=6.5)
    x = np.linspace(0.02, 0.9, 120)
    for Q2, c in ((1.0, C[0]), (5.0, C[1]), (20.0, C[2])):
        r = []
        for xi in x:   # the parametrization of F1F2new (sf2012.py), Q2 >= 0.4 branch
            a = 0.979 - 1.692 * xi + 2.797 * xi ** 2 - 4.313 * xi ** 3 + 3.075 * xi ** 4
            b = -0.171 * xi ** 2 + 0.244 * xi ** 3
            r.append(min(1.0, max(0.0, a * (1 + xi ** 2 / Q2) * (Q2 / 20.0) ** b)))
        # check against the code where its DIS branch sets it (W2 > 10)
        for xi, ri in zip(x, r):
            if M * M + Q2 * (1 / xi - 1) > 10.5:
                code = quiet(sf.unpolarized_F1F2, xi, Q2, 'N')[2]
                assert abs(code - ri) < 1e-9, (xi, Q2, code, ri)
        axs[1].plot(x, r, color=c, label=rf"$Q^2={Q2:g}$")
    axs[1].set_xlabel(r"$x$"); axs[1].set_ylabel(r"$\sigma_n/\sigma_p$")
    axs[1].set_title(r"(b) $\sigma_n/\sigma_p$ of the DIS model", fontsize=8.5); axs[1].legend(fontsize=6.5)
    axs[1].set_ylim(0, 1.05)
    fig.tight_layout(); save(fig, "fig_targets.pdf")


# ---------------------------------------------------------------- 5. R
def fig_R():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8))
    x = np.logspace(-2.5, np.log10(0.85), 200)
    for Q2, c in ((0.5, C[0]), (2.0, C[1]), (10.0, C[2])):
        res = [r1998.r1998(xi, Q2) for xi in x]
        R = np.array([r.R for r in res]); dR = np.array([r.dR for r in res])
        axs[0].plot(x, R, color=c, label=rf"$Q^2={Q2:g}$")
        axs[0].fill_between(x, R - dR, R + dR, color=c, alpha=0.18, lw=0)
    axs[0].set_xscale("log"); axs[0].set_xlabel(r"$x$"); axs[0].set_ylabel(r"$R=\sigma_L/\sigma_T$")
    axs[0].set_title(r"(a) R1998 (DIS) with its $\delta R$", fontsize=8.5); axs[0].legend(fontsize=6.5)
    axs[0].set_ylim(0, 0.8)
    ctx, sf = model()
    W = np.linspace(1.1, 2.6, 200)
    for Q2, c in ((0.5, C[0]), (5.0, C[1])):
        for code, ls in ((11, "-"), (14, "--")):
            ctx.flags.unpolarized_sf_choice = code
            R = []
            for w in W:
                xx = x_of(w * w, Q2)
                F1, F2, _ = quiet(sf.unpolarized_F1F2, xx, Q2, 'P')
                g2 = 4 * M * M * xx * xx / Q2
                R.append(F2 * (1 + g2) / (2 * xx * F1) - 1 if F1 > 0 else np.nan)
            axs[1].plot(W, R, color=c, ls=ls,
                        label=rf"$Q^2={Q2:g}$, " + ("CB09 + R table" if code == 11 else "CB09 own R"))
    axs[1].set_xlabel(r"$W$ (GeV)"); axs[1].set_ylabel(r"$R$ (proton)")
    axs[1].set_title("(b) resonance region", fontsize=8.5); axs[1].legend(fontsize=6.3)
    fig.tight_layout(); save(fig, "fig_R.pdf")


# ---------------------------------------------------------------- 6. A1
def fig_A1():
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.7))
    ctx, sf = model()
    th = 10.0
    W = np.linspace(1.08, 2.8, 240)
    for Q2, c in ((0.3, C[0]), (1.0, C[1]), (3.0, C[2])):
        A1 = [quiet(sf.polarized_g1g2, x_of(w * w, Q2), Q2, th, 'P')[2] for w in W]
        axs[0].plot(W, A1, color=c, label=rf"$Q^2={Q2:g}$")
    axs[0].axvspan(2.005, 2.035, color=C[5], alpha=0.25, lw=0)
    axs[0].set_xlabel(r"$W$ (GeV)"); axs[0].set_ylabel(r"$A_1^p$")
    axs[0].set_title("(a) proton: tables → DIS fit", fontsize=8.5); axs[0].legend(fontsize=6.3)
    x = np.linspace(0.01, 0.9, 150)
    for Q2, c in ((1.0, C[0]), (5.0, C[1])):
        for ia1, ls, lab in ((4, "-", "sek_me"), (7, "--", "sek_2021")):
            ctx.flags.dis_A1_model_code = ia1
            v = [quiet(sf.dis_A1, xi, Q2, 'P', 0.0)[1] for xi in x]
            axs[1].plot(x, v, color=c, ls=ls, label=rf"$Q^2={Q2:g}$ {lab}")
        ctx.flags.dis_A1_model_code = 4
        sf.dis_A1(0.3, Q2, 'P', 0.0)
    # 1-sigma band of sek_me at Q2=5
    ctx.flags.dis_A1_model_code = 4
    v = []; e = []
    for xi in x:
        v.append(quiet(sf.dis_A1, xi, 5.0, 'P', 0.0)[1]); e.append(sf.last_delA1)
    v, e = np.array(v), np.array(e)
    axs[1].fill_between(x, v - e, v + e, color=C[1], alpha=0.15, lw=0)
    axs[1].set_xlabel(r"$x$"); axs[1].set_ylabel(r"$A_1^p$ (DIS fits)")
    axs[1].set_title("(b) proton DIS fits", fontsize=8.5); axs[1].legend(fontsize=6)
    axs[1].set_ylim(-0.1, 1.1)
    for Q2, c in ((1.0, C[0]), (5.0, C[1])):
        v = []; e = []
        for xi in x:
            v.append(quiet(sf.dis_A1, xi, Q2, 'N', 0.0)[1]); e.append(sf.last_delA1)
        v, e = np.array(v), np.array(e)
        axs[2].plot(x, v, color=c, label=rf"$Q^2={Q2:g}$")
        axs[2].fill_between(x, v - e, v + e, color=c, alpha=0.15, lw=0)
    axs[2].axhline(0, color="k", lw=0.5)
    axs[2].set_xlabel(r"$x$"); axs[2].set_ylabel(r"$A_1^n$ (sek_me)")
    axs[2].set_title("(c) neutron DIS fit", fontsize=8.5); axs[2].legend(fontsize=6.3)
    axs[2].set_ylim(-0.6, 1.0)
    fig.tight_layout(); save(fig, "fig_A1.pdf")


# ---------------------------------------------------------------- 7. g1, g2
def fig_g1g2():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ctx, sf = model()
    Q2, th = 3.0, 7.0
    x = np.linspace(0.03, 0.75, 120)
    for code, ls, lab in ((1, "-", "WW (default)"), (2, "--", "WW + twist-3"), (7, ":", "Soffer limit"), (4, "-.", r"$g_2=0$")):
        ctx.flags.g2_model_code = code
        r = [quiet(sf.polarized_g1g2, xi, Q2, th, 'P') for xi in x]
        g1 = np.array([t[0] for t in r]); g2 = np.array([t[1] for t in r])
        axs[0].plot(x, x * g1, color=C[0], ls=ls, lw=1.0)
        axs[1].plot(x, x * g2, color=C[1], ls=ls, label=lab)
    axs[0].set_xlabel(r"$x$"); axs[0].set_ylabel(r"$x\,g_1^p$")
    axs[0].set_title(rf"(a) $Q^2={Q2:g}$ GeV$^2$", fontsize=8.5)
    axs[1].set_xlabel(r"$x$"); axs[1].set_ylabel(r"$x\,g_2^p$")
    axs[1].set_title(r"(b) the $g_2$ options", fontsize=8.5); axs[1].legend(fontsize=6.3)
    axs[1].axhline(0, color="k", lw=0.5); axs[1].set_ylim(-0.03, 0.06)
    fig.tight_layout(); save(fig, "fig_g1g2.pdf")


# ---------------------------------------------------------------- 8. form factors + Pauli
def fig_ff():
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.6))
    Q2 = np.logspace(-2, 1, 200)
    dip = (1 + Q2 / 0.71) ** -2
    for mdl, ls in ((21, "-"), (22, "--")):
        f = [ff.nucleon_form_factors(mdl, q) for q in Q2]
        axs[0].plot(Q2, [t.GEp for t in f] / dip, color=C[0], ls=ls)
        axs[0].plot(Q2, [t.GMp / 2.7928 for t in f] / dip, color=C[1], ls=ls)
        axs[0].plot(Q2, [t.GMn / -1.9130 for t in f] / dip, color=C[2], ls=ls)
    axs[0].plot([], [], color=C[0], label=r"$G_E^p$"); axs[0].plot([], [], color=C[1], label=r"$G_M^p/\mu_p$")
    axs[0].plot([], [], color=C[2], label=r"$G_M^n/\mu_n$"); axs[0].plot([], [], "k--", lw=0.8, label="model 22")
    axs[0].set_xscale("log"); axs[0].set_xlabel(r"$Q^2$ (GeV$^2$)"); axs[0].set_ylabel("ratio to dipole")
    axs[0].set_title("(a) nucleon (model 21 solid)", fontsize=8.5); axs[0].legend(fontsize=6)
    q = np.logspace(-2, np.log10(2.0), 200)
    d = np.array([ff.deuteron_form_factors(t) for t in q]); h = np.array([ff.he3_form_factors(t) for t in q])
    axs[1].plot(q, np.abs(d[:, 0]), color=C[3], label=r"d: $|G_E|$")
    axs[1].plot(q, np.abs(d[:, 1]), color=C[3], ls="--", label=r"d: $|G_M|$")
    axs[1].plot(q, np.abs(h[:, 0]), color=C[4], label=r"$^3$He: $|G_E|$")
    axs[1].plot(q, np.abs(h[:, 1]), color=C[4], ls="--", label=r"$^3$He: $|G_M|$")
    axs[1].set_xscale("log"); axs[1].set_yscale("log"); axs[1].set_xlabel(r"$Q^2$ (GeV$^2$)")
    axs[1].set_title("(b) nuclear (as used in the code)", fontsize=8.5); axs[1].set_ylim(1e-6, 2); axs[1].legend(fontsize=6)
    ctx, sf = model(target="HE3")
    ctx.run_constants.fermi_momentum = 0.170
    q = np.logspace(-3, 0, 200)
    for mdl, lab, c in ((1, "Stein", C[0]), (2, "Tsai", C[1]), (3, "De Forest–Walecka", C[2])):
        axs[2].plot(q, [sf.pauli_suppression(mdl, 3, t, 5.0)[1] for t in q], color=c, label=lab)
    axs[2].set_xscale("log"); axs[2].set_xlabel(r"$Q^2$ (GeV$^2$)"); axs[2].set_ylabel(r"suppression of $W_2$")
    axs[2].set_title(r"(c) Pauli, $^3$He, $k_F=0.17$ GeV", fontsize=8.5); axs[2].legend(fontsize=6)
    fig.tight_layout(); save(fig, "fig_ff.pdf")


# ---------------------------------------------------------------- 9. energy loss
def fig_eloss():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7))
    consts = eloss.BremsstrahlungConstants()
    E0 = 10.0
    y = np.logspace(-4, np.log10(0.99), 400)
    for t, c, lab in ((0.009, C[0], "EG1b before"), (0.026, C[1], "E143 before"),
                      (0.047, C[2], "E143 after 4.5°")):
        p = [eloss.bremsstrahlung_probability(E0, E0 * (1 - yy), t, 7.0, consts) * E0 for yy in y]
        axs[0].plot(y, np.array(p) * y, color=c, label=rf"$t={t}$ ({lab})")
    axs[0].set_xscale("log"); axs[0].set_yscale("log")
    axs[0].set_xlabel(r"fraction of energy lost $y$"); axs[0].set_ylabel(r"$y\,\mathrm{d}P/\mathrm{d}y$")
    axs[0].set_title("(a) external bremsstrahlung, Z=7", fontsize=8.5); axs[0].legend(fontsize=6.3)
    Q2 = np.logspace(-1, 1.3, 100)
    me = 0.000511
    tr = 1 / pi / 137.036 * (np.log(Q2 / me ** 2) - 1)
    axs[1].plot(Q2, tr / (4 / 3), color=C[0], label=r"internal: $t_\mathrm{eq}=t_r/b$")
    for t, lab, c in ((0.0089, "EG1b $t_b$", C[1]), (0.0264, "E143 $t_b$", C[2]), (0.0473, "E143 $t_a$ (4.5°)", C[3])):
        axs[1].axhline(t, color=c, ls="--", lw=1.0, label=lab)
    axs[1].set_xscale("log"); axs[1].set_xlabel(r"$Q^2$ (GeV$^2$)"); axs[1].set_ylabel("radiation lengths")
    axs[1].set_title("(b) internal vs external", fontsize=8.5); axs[1].legend(fontsize=6.3)
    fig.tight_layout(); save(fig, "fig_eloss.pdf")


if __name__ == "__main__":
    which = sys.argv[1:] or ["plane", "blend", "F2p", "targets", "R", "A1", "g1g2", "ff", "eloss"]
    for w in which:
        globals()["fig_" + w]()
