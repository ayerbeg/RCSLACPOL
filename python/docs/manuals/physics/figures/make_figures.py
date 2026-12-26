#!/usr/bin/env python3
# make_figures.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Figures of the Physics manual, computed with the Python RCSLACPOL (matplotlib).

Reads the result tables of the four runs of this directory and writes
  fig_anatomy_res.pdf      (res_eg1b.toml: resonance region, versus W)
  fig_anatomy_dis.pdf      (dis_e155.toml: DIS region, versus x)
  fig_anatomy_nuclear.pdf  (res_eg1b_nd3.toml, dis_e142_he3.toml: deuteron and 3He)
The model figures are made by model_figures.py.

Usage (from this directory, with the package on the Python path):
  python -m rcslacpol res_eg1b.toml --force
  python -m rcslacpol dis_e155.toml --force
  python -m rcslacpol res_eg1b_nd3.toml --force    (about 1 h)
  python -m rcslacpol dis_e142_he3.toml --force    (about 1 h)
  python make_figures.py

Columns are taken by name from the '#point status ...' line of results.txt.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401

INDIGO, AMBER, GREY, GREEN = "#2B4C7E", "#B07A12", "#5E6B70", "#4E8F3A"


def read_results(path):
    """Columns of a results.txt as a dictionary name -> list of floats."""
    names, cols = None, None
    with open(path) as f:
        for line in f:
            if line.startswith("#point"):
                names = line[1:].split()
                cols = {n: [] for n in names}
            elif line.strip() and not line.startswith("#"):
                for n, v in zip(names, line.split()):
                    cols[n].append(float(v))
    return cols


def panels():
    fig, axs = plt.subplots(3, 1, figsize=(7.0, 9.0))
    for ax in axs:
        ax.tick_params(direction="in", top=True, right=True)
    return fig, axs


def label(ax, text):
    ax.text(0.03, 0.88, text, transform=ax.transAxes, fontsize=13)


def resonance():
    t = read_results("res_eg1b_out/results.txt")
    W = t["W_GeV"]
    fig, (a, b, c) = panels()
    a.plot(W, t["sigma_born_unpol"], color="black", lw=1.6, label=r"Born $\sigma_0$")
    a.plot(W, t["sigma_int_unpol"], color=INDIGO, ls="--", lw=1.6, label=r"internally radiated $\sigma_r$")
    a.plot(W, t["sigma_rad_unpol"], color=AMBER, lw=2.4, label=r"fully radiated $\sigma_R$")
    a.plot(W, t["tail_elastic_unpol"], color=GREEN, ls=":", lw=1.8, label="elastic tail (internal)")
    a.set(xlim=(1.08, 2.0), ylim=(0, 1350), xlabel="W (GeV)", ylabel=r"$\sigma^u$ (nb/sr/GeV)")
    a.legend(frameon=False, loc="upper right")
    label(a, "(a)")
    b.plot(W, t["A_born"], color="black", lw=1.6, label=r"$A_0$ (Born)")
    b.plot(W, t["A_int"], color=INDIGO, ls="--", lw=1.6, label=r"$A_r$ (internal)")
    b.plot(W, t["A_rad"], color=AMBER, lw=2.4, label=r"$A_R$ (full)")
    b.set(xlim=(1.08, 2.0), ylim=(-0.2, 0.42), xlabel="W (GeV)", ylabel=r"$A_\parallel$")
    b.legend(frameon=False, loc="upper right")
    label(b, "(b)")
    c.axhline(0.0, color=GREY, ls=":", lw=1)
    c.plot(W, t["f_rc"], color=INDIGO, lw=1.6, label=r"$f_{rc}$")
    c.plot(W, t["A_rc_additive"], color=AMBER, lw=2.4, label=r"$A_{rc} = A_0 - A_R$")
    c.set(xlim=(1.08, 2.0), ylim=(-0.2, 1.05), xlabel="W (GeV)", ylabel=r"$f_{rc}$,  $A_{rc}$")
    c.legend(frameon=False, loc="center right")
    label(c, "(c)")
    fig.tight_layout()
    fig.savefig("fig_anatomy_res.pdf")


def dis():
    t = read_results("dis_e155_out/results.txt")
    x = t["x"]
    fig, (a, b, c) = panels()
    a.axhline(0.0, color=GREY, ls=":", lw=1)
    a.plot(x, t["delta_unpol_int"], color=INDIGO, ls="--", lw=1.6, label="unpolarized, internal")
    a.plot(x, t["delta_unpol"], color=INDIGO, lw=2.4, label="unpolarized, internal + external")
    a.plot(x, t["delta_pol_int"], color=AMBER, ls="--", lw=1.6, label="polarized, internal")
    a.plot(x, t["delta_pol"], color=AMBER, lw=2.4, label="polarized, internal + external")
    a.set(xscale="log", xlim=(0.02, 0.8), ylim=(-0.5, 2.7), xlabel="x",
          ylabel=r"$\delta = \sigma/\sigma_0 - 1$")
    a.legend(frameon=False, loc="upper right")
    a.text(0.03, 0.06, "(a)", transform=a.transAxes, fontsize=13)   # the curves fill the upper left
    b.plot(x, t["A_born"], color="black", lw=1.6, label=r"$A_0$ (Born)")
    b.plot(x, t["A_int"], color=INDIGO, ls="--", lw=1.6, label=r"$A_r$ (internal)")
    b.plot(x, t["A_rad"], color=AMBER, lw=2.4, label=r"$A_R$ (full)")
    b.set(xscale="log", xlim=(0.02, 0.8), ylim=(0.0, 0.2), xlabel="x", ylabel=r"$A_\parallel$")
    b.legend(frameon=False, loc="lower right")
    label(b, "(b)")
    c.plot(x, t["f_rc"], color=INDIGO, lw=1.6, label=r"$f_{rc}$")
    c.plot(x, [10.0 * v for v in t["A_rc_additive"]], color=AMBER, lw=2.4, label=r"$10 \times A_{rc}$")
    c.set(xscale="log", xlim=(0.02, 0.8), ylim=(0.0, 1.05), xlabel="x", ylabel=r"$f_{rc}$,  $10\times A_{rc}$")
    c.legend(frameon=False, loc="center right")
    label(c, "(c)")
    for ax in (a, b, c):   # readable ticks on the logarithmic x axis
        ax.set_xticks([0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8])
        ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.tight_layout()
    fig.savefig("fig_anatomy_dis.pdf")


def nuclear():
    """Deuteron (ND3, resonance region, with the NH3 run for comparison) and 3He (E142, DIS)."""
    p = read_results("res_eg1b_out/results.txt")
    d = read_results("res_eg1b_nd3_out/results.txt")
    h = read_results("dis_e142_he3_out/results.txt")
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 6.4))
    (a, b), (c, e) = axs
    for ax in axs.flat:
        ax.tick_params(direction="in", top=True, right=True)
    a.plot(d["W_GeV"], d["sigma_born_unpol"], color="black", lw=1.6, label=r"Born $\sigma_0$")
    a.plot(d["W_GeV"], d["sigma_rad_unpol"], color=AMBER, lw=2.4, label=r"fully radiated $\sigma_R$")
    a.plot(d["W_GeV"], d["tail_elastic_unpol"], color=GREEN, ls=":", lw=1.6, label="deuteron elastic tail")
    a.set(yscale="log", xlim=(1.08, 2.0), ylim=(0.1, 3e4), xlabel="W (GeV)", ylabel=r"$\sigma^u$ (nb/sr/GeV)")
    a.legend(frameon=False, loc="lower right", fontsize=7)
    label(a, "(a) ND$_3$")
    b.axhline(0.0, color=GREY, ls=":", lw=1)
    b.plot(p["W_GeV"], p["f_rc"], color=INDIGO, lw=1.6, label=r"$f_{rc}$ NH$_3$")
    b.plot(d["W_GeV"], d["f_rc"], color=AMBER, lw=1.6, label=r"$f_{rc}$ ND$_3$")
    b.plot(p["W_GeV"], [5 * v for v in p["A_rc_additive"]], color=INDIGO, ls="--", lw=1.6, label=r"$5A_{rc}$ NH$_3$")
    b.plot(d["W_GeV"], [5 * v for v in d["A_rc_additive"]], color=AMBER, ls="--", lw=1.6, label=r"$5A_{rc}$ ND$_3$")
    b.set(xlim=(1.08, 2.0), ylim=(-0.9, 1.3), xlabel="W (GeV)", ylabel=r"$f_{rc}$,  $5\times A_{rc}$")
    b.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.5, 0.0), fontsize=7, ncol=2,
             columnspacing=0.8, handlelength=1.6)
    label(b, "(b)")
    x = h["x"]
    c.plot(x, h["sigma_born_unpol"], color="black", lw=1.6, label=r"Born $\sigma_0$")
    c.plot(x, h["sigma_rad_unpol"], color=AMBER, lw=2.4, label=r"fully radiated $\sigma_R$")
    c.plot(x, h["tail_elastic_unpol"], color=GREEN, ls=":", lw=1.6, label=r"$^3$He elastic tail")
    c.plot(x, h["tail_quasielastic_unpol"], color=INDIGO, ls="-.", lw=1.6, label="quasi-elastic tail")
    c.set(xscale="log", yscale="log", xlim=(0.014, 0.45), ylim=(1e-3, 3e5), xlabel="x",
          ylabel=r"$\sigma^u$ (nb/sr/GeV)")
    c.legend(frameon=False, loc="lower left", fontsize=7)
    label(c, r"(c) $^3$He")
    e.axhline(0.0, color=GREY, ls=":", lw=1)
    e.plot(x, h["f_rc"], color=INDIGO, lw=1.6, label=r"$f_{rc}$")
    e.plot(x, [100 * v for v in h["A_rc_additive"]], color=AMBER, lw=2.4, label=r"$100\times A_{rc}$")
    e.plot(x, [100 * v for v in h["A_born"]], color="black", lw=1.2, ls="--", label=r"$100\times A_0$")
    e.set(xscale="log", xlim=(0.014, 0.45), ylim=(-1.6, 1.3), xlabel="x", ylabel=r"$f_{rc}$,  $100\times A$")
    e.legend(frameon=False, loc="lower right", fontsize=7)
    label(e, "(d)")
    for ax in (c, e):
        ax.set_xticks([0.02, 0.05, 0.1, 0.2, 0.4])
        ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.tight_layout()
    fig.savefig("fig_anatomy_nuclear.pdf")


if __name__ == "__main__":
    resonance()
    dis()
    nuclear()
