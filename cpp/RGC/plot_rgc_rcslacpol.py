#!/usr/bin/env python3
##########################################################
# Name: plot_rgc_rcslacpol.py
# Written By: Darren W Upton (with Claude, Anthropic)
# Date: 16 December 2026
#
# Purpose: standard diagnostic plots of the RCSLACPOL radiative corrections for the nominal
#          RG-C DIS bins, from the rcslacpol_cpp outputs (all calculations are done in C++):
#            out_<period><suffix>/results.txt   rcslacpol_cpp rgc_nh3_<period>.toml
#            RG-C_Afactors_New.csv              A-factor sheet: bin ids (matched by x, <Q2>) and
#                                               D, eta, A1, A2 for the model check
#          Bins with theta above --theta-max (default 35 deg) are dropped.
#          Writes plots<suffix>/rgc_rc_diagnostics.pdf, one PNG per page, and
#          plots<suffix>/rgc_rc_all_periods.csv (all periods merged, with the bin ids).
#
#   Pages:
#     1  bin coverage: x vs Q2, colored by theta
#     2  radiators t_before, t_after vs theta
#     3  delta_unpol vs x, per Q2 bin
#     4  delta_pol vs x
#     5  internal and external parts of delta_unpol
#     6  tail fractions: elastic, inelastic tail / sigma_rad (unpolarized)
#     7  f_rc vs x
#     8  A_Born, A_rad vs x
#     9  A_rc_additive and A_rc_with_frc vs x
#    10  A_rc_additive map in (x bin, Q2 bin)
#    11  period comparison (only with more than one period)
#    12  model check: A_Born vs D (A1 + eta A2) of the A-factor sheet (E = 10.54 GeV)
#    13  with --compare-suffix: this run minus another run (delta_u, delta_p, f_rc, A_rc), per period
#    14  status summary
#
# Run (in the directory with out_<period>/):
#       python3 plot_rgc_rcslacpol.py --periods summer22 --afactors RG-C_Afactors_New.csv
#       python3 plot_rgc_rcslacpol.py --periods summer22 --suffix _center --afactors RG-C_Afactors_New.csv
#       python3 plot_rgc_rcslacpol.py --periods summer22 --suffix _nosmear --compare-suffix _center
##########################################################
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

PERIOD_ORDER = ["summer22", "fall22", "spring23"]
PERIOD_COLOR = {"summer22": "tab:blue", "fall22": "tab:orange", "spring23": "tab:green"}
M_NUCLEON = 0.938272

SHEET_COLS = ["xbin", "Q2bin", "W2", "Q2", "x", "Q2min", "Q2max", "Q2avg", "W", "nu", "y", "Eprime", "theta",
              "eps", "D_p", "eta_p", "F1_p", "F2_p", "R_p", "A1_p", "A2_p", "g1_p", "g2_p",
              "D_d", "eta_d", "F1_d", "F2_d", "R_d", "A1_d", "A2_d", "g1_d", "g2_d"]

plt.rcParams.update({"figure.titlesize": 11, "axes.titlesize": 10, "axes.labelsize": 10, "legend.fontsize": 7})


# ---------------------------------------------------------------- input
def read_results(path):
    """rcslacpol_cpp results.txt -> DataFrame (column names from the '#point ...' line)."""
    names, rows = None, []
    with open(path) as f:
        for line in f:
            if line.startswith("#point"):
                names = line[1:].split()
            elif line.startswith("#") or not line.strip():
                continue
            elif names:
                rows.append([float(v) for v in line.split()])
    if names is None:
        raise SystemExit(f"{path}: no '#point' header line")
    df = pd.DataFrame(rows, columns=names)
    df["point"] = df["point"].astype(int)
    df["status"] = df["status"].astype(int)
    return df


def read_sheet(path):
    sheet = pd.read_csv(path, skiprows=3, header=None, names=SHEET_COLS)
    sheet = sheet.dropna(subset=["xbin"])
    sheet["xbin"], sheet["Q2bin"] = sheet["xbin"].astype(int), sheet["Q2bin"].astype(int)
    keep = {"x": "x_bin", "Q2": "Q2_bin", "Q2min": "Q2min", "Q2max": "Q2max"}
    for k in ("D_p", "eta_p", "A1_p", "A2_p", "R_p", "D_d", "eta_d", "A1_d", "A2_d", "R_d"):
        keep[k] = "sheet_" + k
    sheet = sheet[["xbin", "Q2bin"] + list(keep)].rename(columns=keep)
    sheet["_kx"], sheet["_kq"] = sheet["x_bin"].round(4), sheet["Q2_bin"].round(4)
    return sheet


def load(directory, periods, suffix, sheet_path):
    """Results of all periods, matched to the sheet bins by (x, Q2) rounded to 1e-4."""
    sheet = read_sheet(sheet_path)
    frames = []
    for period in periods:
        res = os.path.join(directory, f"out_{period}{suffix}", "results.txt")
        if not os.path.exists(res):
            print(f"missing {res}: {period} skipped")
            continue
        df = read_results(res)
        df["_kx"], df["_kq"] = df["x"].round(4), df["Q2_GeV2"].round(4)
        df = df.merge(sheet, on=["_kx", "_kq"], how="left").drop(columns=["_kx", "_kq"])
        n_unmatched = df["xbin"].isna().sum()
        if n_unmatched:
            print(f"{period}: {n_unmatched} points not matched to a sheet bin (dropped)")
            df = df.dropna(subset=["xbin"])
        df["xbin"], df["Q2bin"] = df["xbin"].astype(int), df["Q2bin"].astype(int)
        df["period"] = period
        frames.append(df)
    if not frames:
        raise SystemExit("no results found (run rcslacpol_cpp rgc_nh3_<period>.toml first)")
    df = pd.concat(frames, ignore_index=True)
    df["period"] = pd.Categorical(df["period"], [p for p in PERIOD_ORDER if p in set(df["period"])], ordered=True)
    return df.sort_values(["period", "Q2bin", "xbin"]).reset_index(drop=True)


# ---------------------------------------------------------------- figures
class Report:
    def __init__(self, outdir):
        self.outdir = outdir
        os.makedirs(outdir, exist_ok=True)
        self.pdf = PdfPages(os.path.join(outdir, "rgc_rc_diagnostics.pdf"))
        self.n = 0

    def save(self, fig, name):
        self.n += 1
        fig.savefig(os.path.join(self.outdir, f"{self.n:02d}_{name}.png"), dpi=130)
        self.pdf.savefig(fig)
        plt.close(fig)

    def close(self):
        self.pdf.close()


def periods_of(df):
    return [p for p in df["period"].cat.categories if (df["period"] == p).any()]


def figure(nrows=1, ncols=1, width=None, height=4.6, **kw):
    """Constrained layout: titles, legends and colorbars stay inside the figure."""
    width = width or max(7.5, 5.0 * ncols)
    return plt.subplots(nrows, ncols, figsize=(width, height), squeeze=False, constrained_layout=True, **kw)


def per_period_axes(df, sharey=True, height=4.6):
    periods = periods_of(df)
    fig, axes = figure(1, len(periods), height=height, sharey=sharey)
    return fig, list(zip(periods, axes[0]))


def q2_colors(df):
    q2bins = sorted(df["Q2bin"].unique())
    cmap = plt.get_cmap("viridis")
    return {q: cmap(i / max(1, len(q2bins) - 1)) for i, q in enumerate(q2bins)}


def plot_vs_x(ax, d, col, colors, ls="-", label_bins=True, marker="o"):
    """One curve per Q2 bin."""
    for q, g in d.groupby("Q2bin"):
        g = g.sort_values("x")
        lab = f"{g['Q2_bin'].iloc[0]:.2f}" if label_bins else None
        ax.plot(g["x"], g[col], ls=ls, marker=marker, ms=3, color=colors[q], lw=1.0, label=lab)


def q2_legend(fig, axes):
    """Q2-bin legend outside the panels, on the right."""
    handles, labels = axes[0].get_legend_handles_labels()
    opts = dict(title="Q$^2$ [GeV$^2$]", title_fontsize=7, ncol=1 if len(labels) <= 14 else 2)
    try:  # matplotlib >= 3.7: legend outside the axes, space reserved by the layout
        fig.legend(handles, labels, loc="outside right center", **opts)
    except ValueError:  # older matplotlib: inside the last panel
        axes[-1].legend(handles, labels, loc="best", fontsize=6, **opts)


def page_per_quantity(rep, df, col, ylabel, title, name, hline=None, extra=None, style_note=None):
    """col vs x per Q2 bin, one panel per period; extra = (col, ls, marker) drawn on top."""
    colors = q2_colors(df)
    fig, axs = per_period_axes(df)
    for k, (period, ax) in enumerate(axs):
        d = df[df["period"] == period]
        plot_vs_x(ax, d, col, colors, label_bins=(k == 0))
        if extra:
            for c, ls, m in extra:
                plot_vs_x(ax, d, c, colors, ls=ls, marker=m, label_bins=False)
        if hline is not None:
            ax.axhline(hline, color="gray", lw=0.8, ls="--")
        ax.set_title(period)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    axs[0][1].set_ylabel(ylabel)
    q2_legend(fig, [a for _, a in axs])
    fig.suptitle(title + (f"\n{style_note}" if style_note else ""))
    rep.save(fig, name)


# ---------------------------------------------------------------- main
def main():
    here = os.getcwd()
    p = argparse.ArgumentParser(description="Diagnostic plots of the RG-C RCSLACPOL results")
    p.add_argument("--dir", dest="directory", default=here,
                   help="directory with out_<period><suffix>/ (default: the current directory)")
    p.add_argument("--periods", nargs="+", default=PERIOD_ORDER)
    p.add_argument("--suffix", default="", help="output-directory suffix, e.g. _center for out_<period>_center")
    p.add_argument("--afactors", default="RG-C_Afactors_New.csv", help="A-factor sheet (RG-C_Afactors_New.csv)")
    p.add_argument("--target", default="NH3", choices=["NH3", "ND3"], help="selects the sheet species for the model check")
    p.add_argument("--pf", type=float, default=0.55, help="packing fraction of the runs (labels only)")
    p.add_argument("--theta-max", type=float, default=35.0, help="drop bins with theta above this [deg]")
    p.add_argument("--reference-period", default="summer22")
    p.add_argument("--good-only", action="store_true", help="drop rows with status != 0 before plotting")
    p.add_argument("--compare-suffix", default=None,
                   help="also plot (this run) - (run in out_<period><compare-suffix>), e.g. _center")
    args = p.parse_args()

    df = load(args.directory, args.periods, args.suffix, args.afactors)
    tm = args.theta_max
    n_dropped = {per: int(((df["period"] == per) & (df["theta_deg"] > tm)).sum()) for per in periods_of(df)}
    df = df[df["theta_deg"] <= tm].copy()
    if args.good_only:
        df = df[df["status"] == 0].copy()
    mode = "RGC, " + ("one vertex" if "center" in args.suffix else "vertex nodes")
    rep = Report(os.path.join(args.directory, "plots" + args.suffix))
    df.to_csv(os.path.join(rep.outdir, "rgc_rc_all_periods.csv"), index=False)
    periods = periods_of(df)
    sp = "p" if args.target == "NH3" else "d"
    run_label = f"{args.target}, PF {args.pf:g}, {mode}, $\\theta \\leq$ {tm:g}$^\\circ$"

    # derived columns
    df["ext_unpol"] = df["delta_unpol"] - df["delta_unpol_int"]
    df["frac_el"] = df["tail_elastic_unpol"] / df["sigma_rad_unpol"]
    df["frac_qe"] = df["tail_quasielastic_unpol"] / df["sigma_rad_unpol"]
    df["frac_inel"] = df["tail_inelastic_unpol"] / df["sigma_rad_unpol"]
    df["A_par_sheet"] = df[f"sheet_D_{sp}"] * (df[f"sheet_A1_{sp}"] + df[f"sheet_eta_{sp}"] * df[f"sheet_A2_{sp}"])
    colors = q2_colors(df)

    # 1 coverage
    fig, axs = per_period_axes(df)
    for period, ax in axs:
        d = df[df["period"] == period]
        sc = ax.scatter(d["x"], d["Q2_GeV2"], c=d["theta_deg"], cmap="plasma", s=22,
                        vmin=df["theta_deg"].min(), vmax=tm)
        xs = np.linspace(0.05, 0.85, 200)
        for w in (2.0, 2.5, 3.0):
            ax.plot(xs, (w ** 2 - M_NUCLEON ** 2) * xs / (1 - xs), color="gray", lw=0.7, ls=":")
        ax.set_yscale("log")
        ax.set_ylim(0.9 * df["Q2_GeV2"].min(), 1.15 * df["Q2_GeV2"].max())
        ax.set_xlabel("x")
        ax.set_title(f"{period}: {len(d)} bins ({n_dropped[period]} dropped)\nE = {d['E_GeV'].iloc[0]:.4f} GeV")
        ax.grid(alpha=0.3, which="both")
    axs[0][1].set_ylabel("Q$^2$ [GeV$^2$]")
    fig.colorbar(sc, ax=[a for _, a in axs], label="$\\theta$ [deg]")
    fig.suptitle(f"Nominal RG-C bins, {run_label}\ndotted: W = 2.0, 2.5, 3.0 GeV")
    rep.save(fig, "coverage")

    # 2 radiators
    fig, axs = figure(1, 1, width=7.5)
    ax = axs[0][0]
    for period in periods:
        d = df[df["period"] == period].sort_values("theta_deg")
        c = PERIOD_COLOR.get(period)
        ax.plot(d["theta_deg"], d["t_after_X0"], "o", ms=3, color=c, label=f"{period}: t$_{{after}}$")
        ax.axhline(d["t_before_X0"].iloc[0], color=c, ls="--", lw=1, label=f"{period}: t$_{{before}}$")
    ax.set_xlabel("$\\theta$ [deg]")
    ax.set_ylabel("radiator [X$_0$]")
    ax.set_title(f"Radiators passed to the external RC\n{run_label}")
    ax.grid(alpha=0.3)
    ax.legend()
    rep.save(fig, "radiators")

    # 3-9 quantities vs x
    page_per_quantity(rep, df, "delta_unpol", "$\\delta_u = \\sigma_{rad}/\\sigma_{Born} - 1$",
                      "Unpolarized correction (internal + external)", "delta_unpol", hline=0)
    page_per_quantity(rep, df, "delta_pol", "$\\delta_p = \\Delta\\sigma_{rad}/\\Delta\\sigma_{Born} - 1$",
                      "Polarized correction (internal + external)", "delta_pol", hline=0)
    page_per_quantity(rep, df, "delta_unpol_int", "part of $\\delta_u$",
                      "Internal and external parts of $\\delta_u$", "delta_internal_external", hline=0,
                      extra=[("ext_unpol", "--", "s")],
                      style_note="solid: internal; dashed: external (total - internal)")
    page_per_quantity(rep, df, "frac_el", "tail / $\\sigma_{rad}$ (unpolarized)",
                      "Radiative tails as fractions of $\\sigma_{rad}$", "tail_fractions", hline=0,
                      extra=[("frac_inel", "--", "s")] + ([("frac_qe", ":", "^")] if (df["frac_qe"].abs() > 0).any() else []),
                      style_note="solid: elastic; dashed: inelastic (includes the soft-photon subtraction)")
    page_per_quantity(rep, df, "f_rc", "f$_{rc}$", "Radiative dilution f$_{rc}$", "f_rc", hline=1,
                      style_note="radiation from x' > x$_{cut}$ = 0.99 counted as tail")
    page_per_quantity(rep, df, "A_born", "A$_\\parallel$", "Born and radiated asymmetries", "A_born_A_rad",
                      extra=[("A_rad", "--", "s")], style_note="solid: A$_{Born}$; dashed: A$_{rad}$")

    fig, axs = figure(2, len(periods), height=7.5, sharex=True, sharey="row")
    for k, period in enumerate(periods):
        d = df[df["period"] == period]
        for r, (col, lab) in enumerate([("A_rc_additive", "A$_{Born}$ - A$_{rad}$"),
                                         ("A_rc_with_frc", "A$_{Born}$ - A$_{rad}$/f$_{rc}$")]):
            ax = axs[r][k]
            plot_vs_x(ax, d, col, colors, label_bins=(k == 0 and r == 0))
            ax.axhline(0, color="gray", lw=0.8)
            ax.grid(alpha=0.3)
            if k == 0:
                ax.set_ylabel(lab)
            if r == 0:
                ax.set_title(period)
            else:
                ax.set_xlabel("x")
    q2_legend(fig, [axs[0][0]])
    fig.suptitle("Asymmetry corrections")
    rep.save(fig, "A_rc")

    # 10 map
    fig, axs = per_period_axes(df)
    vmax = np.nanpercentile(np.abs(df["A_rc_additive"]), 98)
    xr = range(int(df["xbin"].min()), int(df["xbin"].max()) + 1)
    qr = range(int(df["Q2bin"].min()), int(df["Q2bin"].max()) + 1)
    for period, ax in axs:
        d = df[df["period"] == period]
        grid = d.pivot_table(index="Q2bin", columns="xbin", values="A_rc_additive").reindex(index=qr, columns=xr)
        im = ax.imshow(grid.values, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                       extent=(xr.start - 0.5, xr.stop - 0.5, qr.start - 0.5, qr.stop - 0.5))
        ax.set_title(period)
        ax.set_xlabel("x bin")
    axs[0][1].set_ylabel("Q$^2$ bin")
    fig.colorbar(im, ax=[a for _, a in axs], label="A$_{Born}$ - A$_{rad}$")
    fig.suptitle("A$_{rc}$ (additive) by bin")
    rep.save(fig, "A_rc_map")

    # 11 period comparison
    ref = args.reference_period
    if ref in periods and len(periods) > 1:
        r = df[df["period"] == ref].set_index(["xbin", "Q2bin"])
        fig, axs = figure(1, 2, width=11)
        for period in periods:
            if period == ref:
                continue
            d = df[df["period"] == period].set_index(["xbin", "Q2bin"])
            common = d.index.intersection(r.index)
            dd, rr = d.loc[common], r.loc[common]
            c = PERIOD_COLOR.get(period)
            axs[0][0].plot(dd["x"], dd["A_rc_additive"] - rr["A_rc_additive"], "o", ms=3, color=c,
                           label=f"{period} - {ref}")
            axs[0][1].plot(dd["x"], dd["delta_unpol"] - rr["delta_unpol"], "o", ms=3, color=c,
                           label=f"{period} - {ref}")
        axs[0][0].set_ylabel("$\\Delta$ A$_{rc}$ (additive)")
        axs[0][1].set_ylabel("$\\Delta\\delta_u$")
        for ax in axs[0]:
            ax.axhline(0, color="gray", lw=0.8)
            ax.set_xlabel("x")
            ax.grid(alpha=0.3)
            ax.legend()
        fig.suptitle("Period dependence, same bins\n(beam energy; raster -> t$_{after}$)")
        rep.save(fig, "period_comparison")

    # 12 model check
    fig, axs = figure(1, 2, width=12)
    d = df[df["period"] == periods[0]]
    for q, g in d.groupby("Q2bin"):
        g = g.sort_values("x")
        axs[0][0].plot(g["x"], g["A_born"], "-", color=colors[q], lw=1, label=f"{g['Q2_bin'].iloc[0]:.2f}")
        axs[0][0].plot(g["x"], g["A_par_sheet"], "--", color=colors[q], lw=1)
        axs[0][1].plot(g["x"], g["A_born"] - g["A_par_sheet"], "o-", color=colors[q], ms=3, lw=0.8)
    axs[0][0].set_ylabel("A$_\\parallel$")
    axs[0][0].set_title("solid: RCSLACPOL A$_{Born}$\ndashed: sheet D(A$_1$ + $\\eta$A$_2$)")
    axs[0][1].set_ylabel("A$_{Born}$ - sheet")
    axs[0][1].set_title("difference")
    for ax in axs[0]:
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    q2_legend(fig, [axs[0][0]])
    fig.suptitle(f"Model check, {periods[0]} (sheet at E = 10.54 GeV)")
    rep.save(fig, "model_check")

    # 13 comparison with another run (e.g. all vertex nodes vs one vertex at the center)
    if args.compare_suffix is not None:
        other = load(args.directory, periods, args.compare_suffix, args.afactors)
        other = other[other["theta_deg"] <= tm]
        this_name = args.suffix.lstrip("_") or "this run"
        other_name = args.compare_suffix.lstrip("_") or "nominal"
        cols = [("delta_unpol", "$\\Delta\\delta_u$"), ("delta_pol", "$\\Delta\\delta_p$"),
                ("f_rc", "$\\Delta$f$_{rc}$"), ("A_rc_additive", "$\\Delta$A$_{rc}$ (additive)")]
        for period in periods:
            a = df[df["period"] == period].set_index(["xbin", "Q2bin"])
            b = other[other["period"] == period].set_index(["xbin", "Q2bin"])
            common = a.index.intersection(b.index)
            if len(common) == 0:
                print(f"compare: no common bins for {period}")
                continue
            a, b = a.loc[common], b.loc[common]
            diff = a[["x", "Q2_bin"]].copy()
            for c, _ in cols:
                diff[c] = a[c] - b[c]
            diff["A_rc_rel"] = np.where(b["A_rc_additive"].abs() > 1e-3,
                                        (a["A_rc_additive"] - b["A_rc_additive"]) / b["A_rc_additive"], np.nan)
            diff = diff.reset_index()
            fig, axs = figure(2, 3, width=14, height=7.5, sharex=True)
            panels = cols + [("A_rc_rel", "$\\Delta$A$_{rc}$ / A$_{rc}$  (|A$_{rc}$| > 10$^{-3}$)")]
            for k, (c, lab) in enumerate(panels):
                ax = axs.flat[k]
                plot_vs_x(ax, diff, c, colors, label_bins=(k == 0))
                ax.axhline(0, color="gray", lw=0.8)
                ax.set_ylabel(lab)
                ax.grid(alpha=0.3)
                vals = diff[c].abs()
                ax.set_title(f"max |diff| = {vals.max():.2g}" if vals.notna().any() else "")
            # last panel: A_rc of both runs
            ax = axs.flat[5]
            ax.plot(b["x"], b["A_rc_additive"], "o", ms=3, mfc="none", color="gray", label=other_name)
            ax.plot(a["x"], a["A_rc_additive"], ".", ms=4, color="k", label=this_name)
            ax.axhline(0, color="gray", lw=0.8)
            ax.set_ylabel("A$_{rc}$ (additive)")
            ax.set_title("both runs")
            ax.grid(alpha=0.3)
            ax.legend()
            for ax in axs[1]:
                ax.set_xlabel("x")
            q2_legend(fig, [axs[0][0]])
            fig.suptitle(f"{period}: {this_name} - {other_name}  ({len(common)} common bins)")
            rep.save(fig, f"compare_{period}")

    # 13 status summary
    fig, axs = figure(1, 1, width=8.5, height=5)
    ax = axs[0][0]
    ax.axis("off")
    lines = [f"Target {args.target}, PF {args.pf:g}, {mode}, theta <= {tm:g} deg", ""]
    for period in periods:
        d = df[df["period"] == period]
        bad = d[d["status"] != 0]
        lines.append(f"{period}: {len(d)} bins ({n_dropped[period]} above {tm:g} deg dropped), "
                     f"E = {d['E_GeV'].iloc[0]:.4f} GeV, {len(bad)} with status != 0")
        lines.append(f"    t_before = {d['t_before_X0'].iloc[0]:.5f} X0, "
                     f"t_after = {d['t_after_X0'].min():.5f} - {d['t_after_X0'].max():.5f} X0")
        lines.append(f"    delta_u {d['delta_unpol'].min():+.3f} .. {d['delta_unpol'].max():+.3f},  "
                     f"f_rc {d['f_rc'].min():.3f} .. {d['f_rc'].max():.3f}")
        lines.append(f"    A_rc {d['A_rc_additive'].min():+.4f} .. {d['A_rc_additive'].max():+.4f}")
        for _, row in bad.head(5).iterrows():
            lines.append(f"    status {int(row['status'])}: bin ({int(row['xbin'])},{int(row['Q2bin'])}) x={row['x']:.4f}")
        lines.append("")
    ax.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=8)
    rep.save(fig, "summary")

    rep.close()
    print(f"{rep.n} pages -> {os.path.join(rep.outdir, 'rgc_rc_diagnostics.pdf')} (+ PNGs)")


if __name__ == "__main__":
    main()
