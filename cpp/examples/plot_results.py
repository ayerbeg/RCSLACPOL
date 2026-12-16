#!/usr/bin/env python3
##########################################################
# Name: plot_results.py
# Written By: Darren W Upton (with Claude, Anthropic)
# Date: 16 December 2026
#
# Purpose: standard diagnostic plots of any rcslacpol_cpp run (results.txt), alone or with
#          several runs overlaid (e.g. model variations, a custom model against the nominal one).
#
#   Pages (one multipage PDF + one PNG per page):
#     1  kinematics: Q2 vs x, W per point
#     2  cross sections: Born and radiated, unpolarized and polarized
#     3  corrections delta_u, delta_p
#     4  internal and external parts of delta_u, delta_p
#     5  radiative tails as fractions of sigma_rad (elastic, quasi-elastic, inelastic)
#     6  radiative dilution f_rc
#     7  asymmetries A_Born, A_int, A_rad
#     8  asymmetry corrections A_rc (additive) and with f_rc
#     9  radiators t_before, t_after
#    10  (several runs) differences from the first run
#    11  summary: run titles, points, status bits, ranges
#
#   Curves: points of the same beam energy and angle are joined (one curve per (E, theta)),
#   along W (resonance region, all W < 2.1 GeV) or x; with several runs the color is the run.
#
# Run:  python3 plot_results.py OUT_DIR [OUT_DIR ...] [--labels a b ...] [--out plots]
#       (OUT_DIR = a run's output directory, or its results.txt)
##########################################################
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

plt.rcParams.update({"figure.titlesize": 11, "axes.titlesize": 10, "axes.labelsize": 10, "legend.fontsize": 7})

STATUS_BITS = {1: "no target integration", 2: "f_rc not computed (x_cut >= 1)", 4: "non-finite result",
               8: "polarized Born = 0"}
MARKERS = ["o", "s", "^", "v", "D", "P", "X", "<", ">", "*"]


# ---------------------------------------------------------------- input
def read_results(path):
    """results.txt -> (DataFrame, title, header comment lines)."""
    if os.path.isdir(path):
        path = os.path.join(path, "results.txt")
    names, rows, title, header = None, [], "", []
    with open(path) as f:
        for line in f:
            if line.startswith("#point"):
                names = line[1:].split()
            elif line.startswith("#"):
                if not header and ":" in line:
                    title = line.split(":", 1)[1].strip()
                if len(header) < 3:
                    header.append(line[1:].strip())
            elif line.strip() and names:
                rows.append([float(v) for v in line.split()])
    if names is None:
        raise SystemExit(f"{path}: no '#point' header line (not a results.txt of rcslacpol_cpp)")
    df = pd.DataFrame(rows, columns=names)
    df["point"] = df["point"].astype(int)
    df["status"] = df["status"].astype(int)
    return df, title, header


def add_derived(df):
    df["delta_unpol_ext"] = df["delta_unpol"] - df["delta_unpol_int"]
    df["delta_pol_ext"] = df["delta_pol"] - df["delta_pol_int"]
    with np.errstate(divide="ignore", invalid="ignore"):
        for t in ("elastic", "quasielastic", "inelastic"):
            df[f"frac_{t}"] = df[f"tail_{t}_unpol"] / df["sigma_rad_unpol"]
    df["group"] = [f"E={e:.4g}, $\\theta$={t:.4g}$^\\circ$" for e, t in zip(df["E_GeV"], df["theta_deg"])]
    return df


# ---------------------------------------------------------------- figures
class Report:
    def __init__(self, outdir):
        self.outdir = outdir
        os.makedirs(outdir, exist_ok=True)
        self.pdf = PdfPages(os.path.join(outdir, "diagnostics.pdf"))
        self.n = 0

    def save(self, fig, name):
        self.n += 1
        fig.savefig(os.path.join(self.outdir, f"{self.n:02d}_{name}.png"), dpi=130)
        self.pdf.savefig(fig)
        plt.close(fig)

    def close(self):
        self.pdf.close()


def figure(nrows=1, ncols=1, width=None, height=4.6, **kw):
    """Constrained layout keeps titles, legends and colorbars inside the figure."""
    width = width or max(7.5, 5.2 * ncols)
    return plt.subplots(nrows, ncols, figsize=(width, height), squeeze=False, constrained_layout=True, **kw)


def legend_outside(fig, ax):
    handles, labels = ax.get_legend_handles_labels()
    if not labels:
        return
    try:  # matplotlib >= 3.7
        fig.legend(handles, labels, loc="outside right center")
    except ValueError:
        ax.legend(handles, labels, loc="best", fontsize=6)


class Plotter:
    """Draws a column against the x-axis variable for every run and (E, theta) group."""

    def __init__(self, runs, labels, xvar):
        self.runs, self.labels, self.xvar = runs, labels, xvar
        self.multi = len(runs) > 1
        groups = sorted({g for df in runs for g in df["group"]})
        self.groups = groups
        self.too_many_groups = len(groups) > 10
        cmap = plt.get_cmap("tab10" if max(len(runs), len(groups)) <= 10 else "tab20")
        self.run_color = {k: cmap(k % cmap.N) for k in range(len(runs))}
        self.group_color = {g: cmap(i % cmap.N) for i, g in enumerate(groups)}
        self.group_marker = {g: MARKERS[i % len(MARKERS)] for i, g in enumerate(groups)}

    def xlabel(self):
        return {"W_GeV": "W [GeV]", "x": "x", "Q2_GeV2": "Q$^2$ [GeV$^2$]", "point": "point"}[self.xvar]

    def draw(self, ax, col, ls="-", label=True, marker=None):
        for k, (df, lab) in enumerate(zip(self.runs, self.labels)):
            if col not in df:
                continue
            for i, (g, d) in enumerate(df.groupby("group", sort=False)):
                d = d.sort_values(self.xvar)
                if self.multi:
                    color, mk = self.run_color[k], marker or self.group_marker[g]
                    name = lab if i == 0 else None
                else:
                    color, mk = self.group_color[g], marker or "o"
                    name = None if self.too_many_groups else g
                line = "none" if self.too_many_groups else ls
                ax.plot(d[self.xvar], d[col], ls=line, marker=mk, ms=3.5, lw=1.0, color=color,
                        label=name if label else None)

    def page(self, rep, panels, title, name, hline=None, note=None, logy=False, height=4.6):
        """panels: list of (ylabel, [(col, ls, marker), ...])."""
        fig, axs = figure(1, len(panels), height=height)
        for j, (ylab, cols) in enumerate(panels):
            ax = axs[0][j]
            for c, ls, mk in cols:
                self.draw(ax, c, ls=ls, marker=mk, label=(j == 0 and c == cols[0][0]))
            if hline is not None:
                ax.axhline(hline, color="gray", lw=0.8, ls="--")
            if logy:
                ax.set_yscale("log")
            ax.set_xlabel(self.xlabel())
            ax.set_ylabel(ylab)
            ax.grid(alpha=0.3)
        legend_outside(fig, axs[0][0])
        fig.suptitle(title + (f"\n{note}" if note else ""))
        rep.save(fig, name)


# ---------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description="Diagnostic plots of rcslacpol_cpp results")
    p.add_argument("runs", nargs="+", help="output directories (or results.txt files); the first is the reference")
    p.add_argument("--labels", nargs="+", help="one label per run (default: directory names)")
    p.add_argument("--out", default=None, help="plot directory (default: <first run>/plots)")
    p.add_argument("--xaxis", default="auto", choices=["auto", "W", "x", "Q2", "point"])
    p.add_argument("--title", default=None, help="overall title (default: the run title)")
    args = p.parse_args()

    runs, titles, headers = [], [], []
    for r in args.runs:
        df, title, header = read_results(r)
        runs.append(add_derived(df))
        titles.append(title)
        headers.append(header)
    labels = args.labels or [os.path.basename(os.path.normpath(r if os.path.isdir(r) else os.path.dirname(r)))
                             for r in args.runs]
    if len(labels) != len(runs):
        raise SystemExit("--labels needs one label per run")
    first_dir = args.runs[0] if os.path.isdir(args.runs[0]) else os.path.dirname(args.runs[0])
    rep = Report(args.out or os.path.join(first_dir, "plots"))
    main_title = args.title or titles[0] or labels[0]

    allw = pd.concat(runs)["W_GeV"]
    xvar = {"W": "W_GeV", "x": "x", "Q2": "Q2_GeV2", "point": "point"}.get(args.xaxis)
    if xvar is None:
        xvar = "W_GeV" if allw.max() < 2.1 else "x"
    pl = Plotter(runs, labels, xvar)

    # 1 kinematics
    fig, axs = figure(1, 2, width=11)
    for k, df in enumerate(runs):
        c = pl.run_color[k] if pl.multi else "tab:blue"
        axs[0][0].plot(df["x"], df["Q2_GeV2"], "o", ms=4, color=c, mfc="none" if k else c, label=labels[k])
        axs[0][1].plot(df["point"], df["W_GeV"], "o", ms=4, color=c, mfc="none" if k else c)
    axs[0][0].set_xlabel("x")
    axs[0][0].set_ylabel("Q$^2$ [GeV$^2$]")
    axs[0][1].set_xlabel("point")
    axs[0][1].set_ylabel("W [GeV]")
    for ax in axs[0]:
        ax.grid(alpha=0.3)
    if pl.multi:
        legend_outside(fig, axs[0][0])
    fig.suptitle(f"{main_title}\nkinematics ({len(runs[0])} points"
                 + (f", {len(pl.groups)} (E, $\\theta$) settings)" if len(pl.groups) > 1 else ")"))
    rep.save(fig, "kinematics")

    # 2-9
    pl.page(rep, [("$\\sigma$ unpolarized [nb/(sr GeV)]", [("sigma_born_unpol", "-", None),
                                                            ("sigma_rad_unpol", "--", None)]),
                  ("$\\Delta\\sigma$ polarized [nb/(sr GeV)]", [("sigma_born_pol", "-", None),
                                                                 ("sigma_rad_pol", "--", None)])],
            "Cross sections", "cross_sections", note="solid: Born; dashed: fully radiated")
    pl.page(rep, [("$\\delta_u = \\sigma_{rad}/\\sigma_{Born} - 1$", [("delta_unpol", "-", None)]),
                  ("$\\delta_p = \\Delta\\sigma_{rad}/\\Delta\\sigma_{Born} - 1$", [("delta_pol", "-", None)])],
            "Total radiative corrections", "delta", hline=0)
    pl.page(rep, [("parts of $\\delta_u$", [("delta_unpol_int", "-", None), ("delta_unpol_ext", "--", None)]),
                  ("parts of $\\delta_p$", [("delta_pol_int", "-", None), ("delta_pol_ext", "--", None)])],
            "Internal and external corrections", "delta_internal_external", hline=0,
            note="solid: internal; dashed: external (total - internal)")
    tails = [("frac_elastic", "-", None), ("frac_inelastic", "--", None)]
    if any((df["frac_quasielastic"].abs() > 0).any() for df in runs):
        tails.append(("frac_quasielastic", ":", None))
    pl.page(rep, [("tail / $\\sigma_{rad}$ (unpolarized)", tails)], "Radiative tails", "tail_fractions", hline=0,
            note="solid: elastic; dashed: inelastic (with the soft-photon subtraction); dotted: quasi-elastic")
    pl.page(rep, [("f$_{rc}$", [("f_rc", "-", None)])], "Radiative dilution f$_{rc}$", "f_rc", hline=1)
    pl.page(rep, [("A", [("A_born", "-", None), ("A_int", ":", None), ("A_rad", "--", None)])],
            "Asymmetries", "asymmetries", hline=0, note="solid: Born; dotted: internally radiated; dashed: fully radiated")
    pl.page(rep, [("A$_{Born}$ - A$_{rad}$", [("A_rc_additive", "-", None)]),
                  ("A$_{Born}$ - A$_{rad}$/f$_{rc}$", [("A_rc_with_frc", "-", None)])],
            "Asymmetry corrections", "A_rc", hline=0)
    pl.page(rep, [("radiator [X$_0$]", [("t_before_X0", "-", None), ("t_after_X0", "--", None)])],
            "Radiators passed to the external correction", "radiators", note="solid: before; dashed: after the vertex")

    # 10 differences from the first run
    if pl.multi:
        key = ["E_GeV", "Eprime_GeV", "theta_deg"]
        ref = runs[0].assign(**{k: runs[0][k].round(6) for k in key}).set_index(key)
        cols = [("delta_unpol", "$\\Delta\\delta_u$"), ("delta_pol", "$\\Delta\\delta_p$"),
                ("f_rc", "$\\Delta$f$_{rc}$"), ("A_rc_additive", "$\\Delta$A$_{rc}$ (additive)")]
        fig, axs = figure(2, 2, width=12, height=7.5, sharex=True)
        for k in range(1, len(runs)):
            other = runs[k].assign(**{c: runs[k][c].round(6) for c in key}).set_index(key)
            common = other.index.intersection(ref.index)
            if len(common) == 0:
                print(f"{labels[k]}: no points in common with {labels[0]}")
                continue
            a, b = other.loc[common], ref.loc[common]
            order = np.argsort(a[xvar].values)
            for j, (c, lab) in enumerate(cols):
                ax = axs.flat[j]
                ax.plot(a[xvar].values[order], (a[c] - b[c]).values[order], "o-", ms=3.5, lw=1,
                        color=pl.run_color[k], label=labels[k] if j == 0 else None)
        for j, (c, lab) in enumerate(cols):
            ax = axs.flat[j]
            ax.axhline(0, color="gray", lw=0.8)
            ax.set_ylabel(lab)
            ax.grid(alpha=0.3)
        for ax in axs[1]:
            ax.set_xlabel(pl.xlabel())
        legend_outside(fig, axs[0][0])
        fig.suptitle(f"Differences from {labels[0]} (same kinematic points)")
        rep.save(fig, "differences")

    # 11 summary
    fig, axs = figure(1, 1, width=9, height=max(4.0, 1.2 + 0.9 * len(runs)))
    ax = axs[0][0]
    ax.axis("off")
    lines = []
    for df, lab, title, header in zip(runs, labels, titles, headers):
        lines.append(f"{lab}: {title}")
        if len(header) > 1:
            lines.append(f"    {header[1][:110]}")
        bits = {b: int(((df['status'] & b) != 0).sum()) for b in STATUS_BITS}
        status = ", ".join(f"{n} {STATUS_BITS[b]}" for b, n in bits.items() if n) or "all status 0"
        lines.append(f"    {len(df)} points; {status}")
        lines.append(f"    delta_u {df['delta_unpol'].min():+.4g} .. {df['delta_unpol'].max():+.4g}, "
                     f"f_rc {df['f_rc'].min():.4g} .. {df['f_rc'].max():.4g}, "
                     f"A_rc {df['A_rc_additive'].min():+.4g} .. {df['A_rc_additive'].max():+.4g}")
        lines.append("")
    ax.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=7.5)
    fig.suptitle("Summary")
    rep.save(fig, "summary")

    rep.close()
    print(f"{rep.n} pages -> {os.path.join(rep.outdir, 'diagnostics.pdf')} (+ PNGs)")


if __name__ == "__main__":
    main()
