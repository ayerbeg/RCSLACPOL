#!/usr/bin/env python3
##########################################################
# Name: plot_rgc_rcslacpol.py
# Written By: Darren W Upton (with Claude, Anthropic)
# Date: 16 December 2026
#
# Purpose: standard diagnostic plots of the RCSLACPOL radiative corrections for the nominal
#          RG-C DIS bins, from the rcslacpol_cpp outputs (all calculations are done in C++):
#            out_<period>/results.txt        rcslacpol_cpp rgc_nh3_<period>.toml
#            rgc_bins_<period>.dat           kinematics file of the run (point -> xbin, Q2bin)
#            RG-C_Afactors_New.csv           A-factor sheet (D, eta, A1, A2 for the model check)
#          Writes plots/rgc_rc_diagnostics.pdf, one PNG per page, and plots/rgc_rc_all_periods.csv
#          (all periods merged, with the bin ids and sheet columns).
#
#   Pages:
#     1  bin coverage: x vs Q2, colored by theta (open markers: theta > 40 deg)
#     2  radiators t_before, t_after vs theta
#     3  delta_unpol, delta_pol vs x (internal + external), per Q2 bin
#     4  internal vs external part of delta_unpol
#     5  tail fractions: elastic, inelastic tail / sigma_rad (unpolarized)
#     6  f_rc vs x
#     7  A_Born, A_rad vs x
#     8  A_rc_additive and A_rc_with_frc vs x
#     9  A_rc_additive map in (x, Q2)
#    10  period comparison: A_rc_additive(period) - A_rc_additive(reference period)
#    11  model check: A_Born vs D (A1 + eta A2) of the A-factor sheet (E = 10.54 GeV)
#    12  status summary
#
# Run (in Rad_Corr/RGC_RC, after the rcslacpol_cpp runs):
#       python3 plot_rgc_rcslacpol.py
#       python3 plot_rgc_rcslacpol.py --suffix _center      (the quick runs in out_<period>_center)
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


SHEET_COLS = ["xbin", "Q2bin", "W2", "Q2", "x", "Q2min", "Q2max", "Q2avg", "W", "nu", "y", "Eprime", "theta",
              "eps", "D_p", "eta_p", "F1_p", "F2_p", "R_p", "A1_p", "A2_p", "g1_p", "g2_p",
              "D_d", "eta_d", "F1_d", "F2_d", "R_d", "A1_d", "A2_d", "g1_d", "g2_d"]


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


def read_bin_map(path):
    """Kinematics file: data lines 'E x Q2  # xbin Q2bin', in point order."""
    rows = []
    with open(path) as f:
        for line in f:
            data, _, comment = line.partition("#")
            if not data.strip():
                continue
            xbin, q2bin = comment.split()[:2]
            rows.append((len(rows) + 1, int(xbin), int(q2bin)))
    return pd.DataFrame(rows, columns=["point", "xbin", "Q2bin"])


def read_sheet(path):
    sheet = pd.read_csv(path, skiprows=3, header=None, names=SHEET_COLS)
    sheet = sheet.dropna(subset=["xbin"])
    sheet["xbin"], sheet["Q2bin"] = sheet["xbin"].astype(int), sheet["Q2bin"].astype(int)
    keep = {"x": "x_bin", "Q2": "Q2_bin", "Q2min": "Q2min", "Q2max": "Q2max"}
    for k in ("D_p", "eta_p", "A1_p", "A2_p", "R_p", "D_d", "eta_d", "A1_d", "A2_d", "R_d"):
        keep[k] = "sheet_" + k
    return sheet[["xbin", "Q2bin"] + list(keep)].rename(columns=keep)


def load(directory, periods, suffix, sheet_path):
    sheet = read_sheet(sheet_path)
    frames = []
    for period in periods:
        res = os.path.join(directory, f"out_{period}{suffix}", "results.txt")
        kin = os.path.join(directory, f"rgc_bins_{period}.dat")
        if not os.path.exists(res):
            print(f"missing {res}: {period} skipped")
            continue
        df = read_results(res).merge(read_bin_map(kin), on="point", how="left")
        df = df.merge(sheet, on=["xbin", "Q2bin"], how="left")
        df["period"] = period
        frames.append(df)
    if not frames:
        raise SystemExit("no results found (run rcslacpol_cpp rgc_nh3_<period>.toml first)")
    df = pd.concat(frames, ignore_index=True)
    df["period"] = pd.Categorical(df["period"], [p for p in PERIOD_ORDER if p in set(df["period"])], ordered=True)
    return df.sort_values(["period", "Q2bin", "xbin"]).reset_index(drop=True)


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


def per_period_axes(df, ncols_max=3, sharey=True, height=4.2):
    periods = periods_of(df)
    fig, axes = plt.subplots(1, len(periods), figsize=(5.2 * len(periods), height), sharey=sharey, squeeze=False)
    return fig, list(zip(periods, axes[0]))


def q2_colors(df):
    q2bins = sorted(df["Q2bin"].unique())
    cmap = plt.get_cmap("viridis")
    return {q: cmap(i / max(1, len(q2bins) - 1)) for i, q in enumerate(q2bins)}


def plot_vs_x(ax, d, col, colors, theta_max, ls="-", label_bins=True, marker="o"):
    """One curve per Q2 bin; points with theta > theta_max drawn open."""
    for q, g in d.groupby("Q2bin"):
        g = g.sort_values("x")
        c = colors[q]
        lab = f"Q$^2$={g['Q2_bin'].iloc[0]:.2f}" if label_bins else None
        ax.plot(g["x"], g[col], ls=ls, color=c, lw=1.0, label=lab)
        inside = g["theta_deg"] <= theta_max
        ax.plot(g["x"][inside], g[col][inside], marker, color=c, ms=3.5, ls="none")
        ax.plot(g["x"][~inside], g[col][~inside], marker, mfc="none", mec=c, ms=4.5, ls="none")


def page_per_quantity(rep, df, col, ylabel, title, name, theta_max, hline=None, ylim=None):
    colors = q2_colors(df)
    fig, axs = per_period_axes(df)
    for k, (period, ax) in enumerate(axs):
        plot_vs_x(ax, df[df["period"] == period], col, colors, theta_max, label_bins=(k == 0))
        if hline is not None:
            ax.axhline(hline, color="gray", lw=0.8, ls="--")
        ax.set_title(period)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
        if ylim:
            ax.set_ylim(*ylim)
    axs[0][1].set_ylabel(ylabel)
    axs[0][1].legend(fontsize=6, ncol=2, title="Q$^2$ bin [GeV$^2$]", title_fontsize=7)
    fig.suptitle(f"{title}   (open markers: $\\theta$ > {theta_max:g}$^\\circ$)")
    fig.tight_layout()
    rep.save(fig, name)


def main():
    p = argparse.ArgumentParser(description="Diagnostic plots of the RG-C RCSLACPOL results")
    here = os.path.dirname(os.path.abspath(__file__))
    p.add_argument("--dir", dest="directory", default=here,
                   help="directory with out_<period>/ and rgc_bins_<period>.dat (default: this script's)")
    p.add_argument("--periods", nargs="+", default=PERIOD_ORDER)
    p.add_argument("--suffix", default="", help="output-directory suffix, e.g. _center for out_<period>_center")
    p.add_argument("--afactors", default=os.path.join(here, "..", "..", "CombineResults", "Files",
                                                      "RG-C_Afactors_New.csv"))
    p.add_argument("--target", default="NH3", choices=["NH3", "ND3"], help="selects the sheet species for the model check")
    p.add_argument("--pf", type=float, default=0.55, help="packing fraction of the runs (labels only)")
    p.add_argument("--theta-max", type=float, default=40.0, help="forward-detector limit for the markers [deg]")
    p.add_argument("--reference-period", default="summer22")
    p.add_argument("--good-only", action="store_true", help="drop rows with status != 0 before plotting")
    args = p.parse_args()

    df = load(args.directory, args.periods, args.suffix, args.afactors)
    df["mode"] = "RGC" + (args.suffix or "")
    df["pf"] = args.pf
    if args.good_only:
        df = df[df["status"] == 0]
    tm = args.theta_max
    rep = Report(os.path.join(args.directory, "plots" + args.suffix))
    df.to_csv(os.path.join(rep.outdir, "rgc_rc_all_periods.csv"), index=False)
    periods = periods_of(df)
    sp = "p" if args.target == "NH3" else "d"

    # derived columns
    df["ext_unpol"] = df["delta_unpol"] - df["delta_unpol_int"]
    df["frac_el"] = df["tail_elastic_unpol"] / df["sigma_rad_unpol"]
    df["frac_qe"] = df["tail_quasielastic_unpol"] / df["sigma_rad_unpol"]
    df["frac_inel"] = df["tail_inelastic_unpol"] / df["sigma_rad_unpol"]
    df["A_par_sheet"] = df[f"sheet_D_{sp}"] * (df[f"sheet_A1_{sp}"] + df[f"sheet_eta_{sp}"] * df[f"sheet_A2_{sp}"])

    # 1 coverage
    fig, axs = per_period_axes(df, sharey=True)
    for period, ax in axs:
        d = df[df["period"] == period]
        inside = d["theta_deg"] <= tm
        sc = ax.scatter(d["x"][inside], d["Q2_GeV2"][inside], c=d["theta_deg"][inside], cmap="plasma", s=22,
                        vmin=df["theta_deg"].min(), vmax=tm)
        ax.scatter(d["x"][~inside], d["Q2_GeV2"][~inside], facecolors="none", edgecolors="k", s=26,
                   label=f"$\\theta$ > {tm:g}$^\\circ$ ({(~inside).sum()})")
        for w in (2.0, 2.5, 3.0):
            xs = np.linspace(0.05, 0.85, 200)
            ax.plot(xs, (w ** 2 - 0.938272 ** 2) * xs / (1 - xs), color="gray", lw=0.7, ls=":")
        ax.set_yscale("log")
        ax.set_xlabel("x")
        ax.set_title(f"{period}: {len(d)} bins, E = {d['E_GeV'].iloc[0]:.4f} GeV")
        ax.legend(fontsize=7, loc="upper left")
        ax.grid(alpha=0.3, which="both")
    axs[0][1].set_ylabel("Q$^2$ [GeV$^2$]")
    fig.colorbar(sc, ax=[a for _, a in axs], label="$\\theta$ [deg]")
    fig.suptitle("Nominal RG-C bins (dotted: W = 2.0, 2.5, 3.0 GeV)")
    rep.save(fig, "coverage")

    # 2 radiators
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for period in periods:
        d = df[df["period"] == period].sort_values("theta_deg")
        c = PERIOD_COLOR.get(period)
        ax.plot(d["theta_deg"], d["t_after_X0"], "o", ms=3, color=c, label=f"{period}: t$_{{after}}$")
        ax.axhline(d["t_before_X0"].iloc[0], color=c, ls="--", lw=1, label=f"{period}: t$_{{before}}$")
    ax.axvline(tm, color="gray", lw=0.8, ls=":")
    ax.set_xlabel("$\\theta$ [deg]")
    ax.set_ylabel("radiator [X$_0$]")
    ax.set_title(f"Radiators used ({df['mode'].iloc[0]} mode, PF {df['pf'].iloc[0]:g})")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    fig.tight_layout()
    rep.save(fig, "radiators")

    # 3-8 per-quantity pages
    page_per_quantity(rep, df, "delta_unpol", "$\\delta_u$ = $\\sigma_{rad}/\\sigma_{Born}$ - 1",
                      "Unpolarized correction (internal + external)", "delta_unpol", tm, hline=0)
    page_per_quantity(rep, df, "delta_pol", "$\\delta_p$ = $\\Delta\\sigma_{rad}/\\Delta\\sigma_{Born}$ - 1",
                      "Polarized correction (internal + external)", "delta_pol", tm, hline=0)

    colors = q2_colors(df)
    fig, axs = per_period_axes(df)
    for k, (period, ax) in enumerate(axs):
        d = df[df["period"] == period]
        plot_vs_x(ax, d, "delta_unpol_int", colors, tm, label_bins=(k == 0))
        plot_vs_x(ax, d, "ext_unpol", colors, tm, ls="--", label_bins=False, marker="s")
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_title(period)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    axs[0][1].set_ylabel("$\\delta_u$ part")
    axs[0][1].legend(fontsize=6, ncol=2)
    fig.suptitle("Internal (solid) and external (dashed, total - internal) parts of $\\delta_u$")
    fig.tight_layout()
    rep.save(fig, "delta_internal_external")

    fig, axs = per_period_axes(df)
    for k, (period, ax) in enumerate(axs):
        d = df[df["period"] == period]
        plot_vs_x(ax, d, "frac_el", colors, tm, label_bins=(k == 0))
        plot_vs_x(ax, d, "frac_inel", colors, tm, ls="--", label_bins=False, marker="s")
        if (d["frac_qe"].abs() > 0).any():
            plot_vs_x(ax, d, "frac_qe", colors, tm, ls=":", label_bins=False, marker="^")
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_title(period)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    axs[0][1].set_ylabel("tail / $\\sigma_{rad}$ (unpolarized)")
    axs[0][1].legend(fontsize=6, ncol=2)
    fig.suptitle("Elastic (solid), inelastic (dashed; includes the soft-photon subtraction), QE (dotted) tails")
    fig.tight_layout()
    rep.save(fig, "tail_fractions")

    page_per_quantity(rep, df, "f_rc", "f$_{rc}$", "Radiative dilution f$_{rc}$ (x' > x$_{cut}$ = 0.99 counted as tail)",
                      "f_rc", tm, hline=1)

    fig, axs = per_period_axes(df)
    for k, (period, ax) in enumerate(axs):
        d = df[df["period"] == period]
        plot_vs_x(ax, d, "A_born", colors, tm, label_bins=(k == 0))
        plot_vs_x(ax, d, "A_rad", colors, tm, ls="--", label_bins=False, marker="s")
        ax.set_title(period)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    axs[0][1].set_ylabel("A$_\\parallel$")
    axs[0][1].legend(fontsize=6, ncol=2)
    fig.suptitle("A$_{Born}$ (solid) and A$_{rad}$ (dashed)")
    fig.tight_layout()
    rep.save(fig, "A_born_A_rad")

    fig, axs = plt.subplots(2, len(periods), figsize=(5.2 * len(periods), 7.5), sharex=True, sharey="row",
                            squeeze=False)
    for k, period in enumerate(periods):
        d = df[df["period"] == period]
        for r, (col, lab) in enumerate([("A_rc_additive", "A$_{Born}$ - A$_{rad}$"),
                                         ("A_rc_with_frc", "A$_{Born}$ - A$_{rad}$/f$_{rc}$")]):
            ax = axs[r][k]
            plot_vs_x(ax, d, col, colors, tm, label_bins=(k == 0 and r == 0))
            ax.axhline(0, color="gray", lw=0.8)
            ax.grid(alpha=0.3)
            if k == 0:
                ax.set_ylabel(lab)
            if r == 0:
                ax.set_title(period)
            else:
                ax.set_xlabel("x")
    axs[0][0].legend(fontsize=6, ncol=2)
    fig.suptitle(f"Asymmetry corrections (open markers: $\\theta$ > {tm:g}$^\\circ$)")
    fig.tight_layout()
    rep.save(fig, "A_rc")

    # 9 map
    fig, axs = per_period_axes(df, sharey=True)
    vmax = np.nanpercentile(np.abs(df["A_rc_additive"]), 98)
    xr = range(int(df["xbin"].min()), int(df["xbin"].max()) + 1)
    qr = range(int(df["Q2bin"].min()), int(df["Q2bin"].max()) + 1)
    for period, ax in axs:
        d = df[df["period"] == period]
        grid = d.pivot_table(index="Q2bin", columns="xbin", values="A_rc_additive").reindex(index=qr, columns=xr)
        im = ax.imshow(grid.values, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                       extent=(grid.columns.min() - 0.5, grid.columns.max() + 0.5,
                               grid.index.min() - 0.5, grid.index.max() + 0.5))
        ax.set_title(period)
        ax.set_xlabel("x bin")
    axs[0][1].set_ylabel("Q$^2$ bin")
    fig.colorbar(im, ax=[a for _, a in axs], label="A$_{Born}$ - A$_{rad}$")
    fig.suptitle("A$_{rc}$ (additive) by bin")
    rep.save(fig, "A_rc_map")

    # 10 period comparison
    ref = args.reference_period
    if ref in periods and len(periods) > 1:
        r = df[df["period"] == ref].set_index(["xbin", "Q2bin"])
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
        for period in periods:
            if period == ref:
                continue
            d = df[df["period"] == period].set_index(["xbin", "Q2bin"])
            common = d.index.intersection(r.index)
            dd, rr = d.loc[common], r.loc[common]
            c = PERIOD_COLOR.get(period)
            axs[0].plot(dd["x"], dd["A_rc_additive"] - rr["A_rc_additive"], "o", ms=3, color=c,
                        label=f"{period} - {ref}")
            axs[1].plot(dd["x"], dd["delta_unpol"] - rr["delta_unpol"], "o", ms=3, color=c,
                        label=f"{period} - {ref}")
        axs[0].set_ylabel("$\\Delta$ A$_{rc}$ (additive)")
        axs[1].set_ylabel("$\\Delta\\delta_u$")
        for ax in axs:
            ax.axhline(0, color="gray", lw=0.8)
            ax.set_xlabel("x")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7)
        fig.suptitle("Period dependence (beam energy, raster -> t$_{after}$), same bins")
        fig.tight_layout()
        rep.save(fig, "period_comparison")

    # 11 model check
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    d = df[df["period"] == periods[0]]
    for q, g in d.groupby("Q2bin"):
        g = g.sort_values("x")
        axs[0].plot(g["x"], g["A_born"], "-", color=colors[q], lw=1)
        axs[0].plot(g["x"], g["A_par_sheet"], "--", color=colors[q], lw=1)
        axs[1].plot(g["x"], g["A_born"] - g["A_par_sheet"], "o-", color=colors[q], ms=3, lw=0.8)
    axs[0].set_ylabel("A$_\\parallel$")
    axs[0].set_title(f"{periods[0]}: RCSLACPOL A$_{{Born}}$ (solid) vs sheet D(A$_1$+$\\eta$A$_2$) (dashed)")
    axs[1].set_ylabel("A$_{Born}$ - sheet")
    axs[1].set_title("difference (sheet at E = 10.54 GeV)")
    for ax in axs:
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    fig.tight_layout()
    rep.save(fig, "model_check")

    # 12 status summary
    fig, ax = plt.subplots(figsize=(8.5, 5))
    ax.axis("off")
    lines = [f"Target {args.target}, mode {df['mode'].iloc[0]}, PF {df['pf'].iloc[0]:g}", ""]
    for period in periods:
        d = df[df["period"] == period]
        bad = d[d["status"] != 0]
        lines.append(f"{period}: {len(d)} bins, E = {d['E_GeV'].iloc[0]:.4f} GeV, "
                     f"{(d['theta_deg'] > tm).sum()} with theta > {tm:g} deg, {len(bad)} with status != 0")
        lines.append(f"    t_before = {d['t_before_X0'].iloc[0]:.5f} X0, t_after = {d['t_after_X0'].min():.5f}"
                     f" - {d['t_after_X0'].max():.5f} X0")
        lines.append(f"    delta_u {d['delta_unpol'].min():+.3f} .. {d['delta_unpol'].max():+.3f},  "
                     f"f_rc {d['f_rc'].min():.3f} .. {d['f_rc'].max():.3f},  "
                     f"A_rc {d['A_rc_additive'].min():+.4f} .. {d['A_rc_additive'].max():+.4f}")
        for _, row in bad.head(5).iterrows():
            lines.append(f"    status {int(row['status'])}: bin ({int(row['xbin'])},{int(row['Q2bin'])}) x={row['x']:.4f}")
        lines.append("")
    ax.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=8)
    rep.save(fig, "summary")

    rep.close()
    print(f"{rep.n} pages -> {os.path.join(rep.outdir, 'rgc_rc_diagnostics.pdf')} (+ PNGs)")


if __name__ == "__main__":
    main()
