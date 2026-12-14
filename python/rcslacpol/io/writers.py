# writers.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: rcslacpol.f (output part) (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/io/writers.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Output writers: legacy (test.out/test.top, byte-compatible with the Fortran), aligned
text table, CSV, PDF plots (matplotlib), ROOT tree (optional, with uproot), and the run
record run_info.toml.

Every writer receives the same PointResult records (io/results.py); adding a format means
adding a ResultWriter subclass and naming it in make_writers().
"""
import math
import os

from .fortran_format import fmt_A, fmt_E, fmt_F
from .results import COLUMNS, COLUMN_NAMES, STATUS_LEGEND


class RunInfo:
    """Information about the run available to every writer."""

    def __init__(self):
        self.title = ""
        self.output_dir = "."
        self.overwrite = False
        self.config_toml = ""      # resolved configuration (TOML text)
        self.version = ""          # program version
        self.started = ""          # date/time of the start of the run
        self.data_dir_used = ""    # directory the model tables were read from
        # for the legacy footer
        self.internal_peaking = True
        self.external_peaking = True
        self.legacy_target = ""
        self.legacy_poltype = ""
        self.legacy_out_file = "test.out"
        self.legacy_top_file = "test.top"
        self.plot_x_axis = "auto"


def join_path(d, f):
    if not d or d == ".":
        return f
    return d + f if d.endswith("/") else d + "/" + f


def open_output(path, overwrite):
    """Opens ``path`` for writing; refuses an existing file unless ``overwrite``."""
    if not overwrite and os.path.exists(path):
        raise RuntimeError(f"output file {path} exists (set run.overwrite = true or use --force)")
    try:
        return open(path, "w")
    except OSError:
        raise RuntimeError(f"could not open output file {path}") from None


class ResultWriter:
    def begin(self, info):
        raise NotImplementedError

    def write(self, r):
        raise NotImplementedError

    def end(self):
        raise NotImplementedError

    def files(self):
        """Files produced (for the summary printed at the end)."""
        return []


# ------------------------------------------------------------------------------------------
# Legacy writer (rcslacpol.f FORMAT 4, 5, 11, 12, 15 and the footer)
# ------------------------------------------------------------------------------------------
def legacy_line(L):
    """FORMAT 11 (test.out and the console of the Fortran)."""
    return " ".join((fmt_F(L.x, 6, 3), fmt_F(L.Q2, 6, 2), fmt_F(L.theta_deg, 7, 3), fmt_F(L.A0, 7, 4),
                     fmt_F(L.ARAD_I, 8, 4), fmt_F(L.RAT1_I, 8, 3), fmt_F(L.ADIFF_I, 7, 3), fmt_F(L.DELTA_I, 8, 2),
                     fmt_F(L.DELTP_I, 9, 2), fmt_F(L.ARAD_E, 8, 4), fmt_F(L.RAT1_E, 8, 3), fmt_F(L.ADIFF_E, 8, 3),
                     fmt_F(L.FRC_E, 7, 3), fmt_F(L.ARC_E, 9, 3), fmt_F(L.DELTA_E, 8, 2), fmt_F(L.DELTP_E, 9, 2)))


class LegacyWriter(ResultWriter):
    """test.out + test.top (Fortran FORMAT 4/5/11/12 and footer), or with ``high`` the brief
    <legacy_out_file>.high (FORMAT 15)."""

    def __init__(self, high):
        self.high = high
        self._files = []
        self.last_E = 0.0
        self.out = self.top = None

    def begin(self, info):
        self.info = info
        dateline = " This file was created on Linux on " + fmt_A("   040315", 10) + " by RCSLACPOL"
        if not self.high:
            out_name = join_path(info.output_dir, info.legacy_out_file)
            top_name = join_path(info.output_dir, info.legacy_top_file)
            self.out = open_output(out_name, True)                # Fortran: replaced
            self.top = open_output(top_name, info.overwrite)      # STATUS='NEW'
            self.out.write(dateline + "\n\n\n" + " " + "  X      Q2    THETA    A0      A1_I    A0/A1_I"
                           + " ADIFF_I  DELU_I   DELP_I    A1_E    A0/A1_E"
                           + " ADIFF_E    FRC      ARC    DELU_E   DELP_E" + "\n")
            self.top.write(dateline + "\n\n\n" + " " + "  X     Q2   THETA   A  ELTAILA QTAILA"
                           + " INTAILA RADA RADANOTAIL P ELTAILP" + " QTAILP INTAILP RADP" + "\n")
            self._files = [out_name, top_name]
        else:
            name = join_path(info.output_dir, info.legacy_out_file + ".high")
            self.out = open_output(name, True)
            self.out.write(" " + "   xBj    Q2      A0        A1" + "\n")
            self._files = [name]

    def write(self, r):
        L = r.legacy
        self.last_E = L.E
        if not self.high:
            self.out.write(legacy_line(L) + "\n")
            # FORMAT 12: F6.3,1x,F6.3,1x,F7.3,1x,11(E12.5,1x)  (trailing 1X not written)
            top = fmt_F(L.x, 6, 3) + " " + fmt_F(L.Q2, 6, 3) + " " + fmt_F(L.theta_deg, 7, 3)
            for v in (L.SIGA, L.SIGELTAILA, L.SIGQTAILA, L.SIGINTAILA, L.SIGRADA, L.SIGRADANOTAIL,
                      L.SIGP, L.SIGELTAILP, L.SIGQTAILP, L.SIGINTAILP, L.SIGRADP):
                top += " " + fmt_E(v, 12, 5)
            self.top.write(top + "\n")
            self.out.flush()
            self.top.flush()
        else:
            # FORMAT 15: f7.4, f6.2, 2f10.7
            self.out.write(fmt_F(L.x, 7, 4) + fmt_F(L.Q2, 6, 2) + fmt_F(L.A0, 10, 7) + fmt_F(L.ARAD_E, 10, 7) + "\n")
            self.out.flush()

    def end(self):
        if self.high:
            self.out.close()
            return
        labels = {"NH3": "PROTON  ", "HE3": "3HELIUM ", "ND3": "ND3     ", "LID": "LiD     ", "NEU": "NEUTRON "}
        label = labels.get(self.info.legacy_target, "        ")
        o = self.out
        o.write("\n Peaking approximation used for INTERNAL.\n" if self.info.internal_peaking
                else "\n Peaking approximation was NOT used for INTERNAL.\n")
        o.write(" Peaking approximation used for EXTERNAL.\n" if self.info.external_peaking
                else " Peaking approximation was NOT used for EXTERNAL.\n")
        o.write(" E0 = " + fmt_F(self.last_E, 6, 2) + "\n")
        o.write(" " + label + " target\n")
        o.write(" " + fmt_A(self.info.legacy_poltype, 4) + " mode\n\n")
        o.write(" A0 is the Born asymmetry : either A_parr or A_perp\n")
        o.write(" A1 is the radiated asymmetry\n")
        o.write(" DELU is the unpolarized cross section correction: sigu = sigbornu*(1+DELU/100)\n")
        o.write(" DELP is the polarized cross section component correction: sigp = sigbornp*(1+DELP/100)\n")
        o.write(" ADIFF = (A0 - A1)*100.0\n")
        o.write(" FRC = RC tail dilution = Rate DIS/(Rate DIS + Rate tails)\n")
        o.write(" ARC = (A0 - A1/FRC)*100.0\n")
        o.write(" _I denotes internally radiated\n")
        o.write(" _E denotes fully radiated: internal and external\n")
        o.close()
        self.top.close()

    def files(self):
        return self._files


# ------------------------------------------------------------------------------------------
# Aligned text table and CSV
# ------------------------------------------------------------------------------------------
def _sci(v, width=0):
    """%.10e as C printf (NaN/Inf spelled nan/inf/-inf)."""
    s = "%.10e" % v
    return s.rjust(width) if width else s


class TextWriter(ResultWriter):
    """results.txt (aligned columns, '#' header with descriptions and units) or results.csv
    (one header row of column names, no comments)."""

    def __init__(self, csv):
        self.csv = csv

    def begin(self, info):
        self.file = join_path(info.output_dir, "results.csv" if self.csv else "results.txt")
        self.out = o = open_output(self.file, info.overwrite)
        if self.csv:
            o.write("point,status," + ",".join(COLUMN_NAMES) + "\n")
            return
        o.write(f"# RCSLACPOL radiative corrections: {info.title}\n")
        o.write(f"# {info.version}, run started {info.started}\n")
        o.write("# configuration: run_info.toml in the same directory\n")
        o.write("# cross sections in nb/(sr GeV); corrections are fractions (not %)\n")
        o.write(f"# status bits: {STATUS_LEGEND}\n")
        o.write("# columns:\n")
        o.write("#  %2d  %-26s %-12s %s\n" % (1, "point", "", "kinematic point (input order)"))
        o.write("#  %2d  %-26s %-12s %s\n" % (2, "status", "", "status bits (see above)"))
        for k, (name, unit, desc) in enumerate(COLUMNS, start=3):
            o.write("#  %2d  %-26s %-12s %s\n" % (k, name, unit, desc))
        o.write("#\n#point status" + "".join(" %17s" % n for n in COLUMN_NAMES) + "\n")

    def write(self, r):
        if self.csv:
            line = f"{r.point},{r.status}," + ",".join(_sci(getattr(r, n)) for n in COLUMN_NAMES)
        else:
            line = "%6d %6u" % (r.point, r.status) + "".join(" " + _sci(getattr(r, n), 17) for n in COLUMN_NAMES)
        self.out.write(line + "\n")
        self.out.flush()

    def end(self):
        self.out.close()

    def files(self):
        return [self.file]


# ------------------------------------------------------------------------------------------
# Plots (matplotlib) and ROOT tree (uproot)
# ------------------------------------------------------------------------------------------
def make_series(rows):
    """Groups the points into curves: same beam energy and same angle, or same Q2 (as the
    C++ ROOT writer); one series per beam energy if that is too fragmented.  Returns a list
    of (label, [row indices])."""
    def same(a, b, rel):
        return abs(a - b) <= rel * max(abs(a), 1e-12)
    out = []
    mode = 0   # 0 undefined, 1 constant angle, 2 constant Q2
    for i, r in enumerate(rows):
        join = False
        if out:
            f = rows[out[-1][0]]
            if same(r.E_GeV, f.E_GeV, 1e-6):
                th = abs(r.theta_deg - f.theta_deg) < 1e-3
                q2 = same(r.Q2_GeV2, f.Q2_GeV2, 0.01)
                if mode == 0 and len(out[-1]) == 1:
                    mode = 1 if th else (2 if q2 else 0)
                join = (mode == 1 and th) or (mode == 2 and q2)
        if join:
            out[-1].append(i)
        else:
            out.append([i])
            mode = 0
    singles = sum(len(s) == 1 for s in out)
    if len(out) > 1 and 2 * singles > len(rows):
        out = []
        for i, r in enumerate(rows):
            for s in out:
                if same(rows[s[0]].E_GeV, r.E_GeV, 1e-6):
                    s.append(i)
                    break
            else:
                out.append([i])
    series = []
    for idx in out:
        f = rows[idx[0]]
        const_th = all(abs(rows[i].theta_deg - f.theta_deg) < 1e-3 for i in idx)
        const_q2 = all(same(rows[i].Q2_GeV2, f.Q2_GeV2, 0.01) for i in idx)
        if const_th and len(idx) > 1:
            label = f"E = {f.E_GeV:.3f} GeV, $\\theta$ = {f.theta_deg:.2f}$^\\circ$"
        elif const_q2 and len(idx) > 1:
            label = f"E = {f.E_GeV:.3f} GeV, $Q^2$ = {f.Q2_GeV2:.3f} GeV$^2$"
        else:
            label = f"E = {f.E_GeV:.3f} GeV"
        series.append((label, idx))
    return series


class PlotWriter(ResultWriter):
    """rc_plots.pdf: an overview page (coverage, delta_u, A_rc, f_rc for all series) and one
    summary page per series (corrections, tails, asymmetries, f_rc), as the C++ ROOT writer.
    The vertical range of each panel shows the 5-95 % band (+50 %): near the pion threshold
    or the elastic peak the corrections diverge."""

    def begin(self, info):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot  # noqa: F401
        except ImportError:
            raise RuntimeError("output format pdf needs matplotlib") from None
        self.info = info
        self.file = join_path(info.output_dir, "rc_plots.pdf")
        if not info.overwrite and os.path.exists(self.file):
            raise RuntimeError(f"output file {self.file} exists (set run.overwrite = true or use --force)")
        self.rows = []

    def write(self, r):
        self.rows.append(r)

    def files(self):
        return [self.file]

    def _xval(self, r):
        return r.W_GeV if self.use_W else r.x

    def _curve(self, idx, f):
        xy = []
        for i in idx:
            r = self.rows[i]
            x, y = self._xval(r), f(r)
            if math.isfinite(x) and math.isfinite(y):
                xy.append((x, y))
        xy.sort()
        return [p[0] for p in xy], [p[1] for p in xy]

    @staticmethod
    def _panel(ax, title, xt, yt, curves, legend=True):
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(xt)
        ax.set_ylabel(yt)
        ax.grid(True, alpha=0.4)
        ys = []
        for (xs, vs), label, style in curves:
            if not xs:
                continue
            ax.plot(xs, vs, style.get("marker", "o") + "-", ms=3.5, lw=1.5, label=label,
                    color=style.get("color"), mfc=style.get("mfc"))
            ys += vs
        if not ys:
            return
        ys.sort()
        n = len(ys)
        lo, hi = ys[n * 5 // 100], ys[min(n * 95 // 100, n - 1)]
        span = hi - lo if hi > lo else max(abs(hi), 1e-6)
        ymin, ymax = max(ys[0], lo - 0.5 * span), min(ys[-1], hi + 0.5 * span)
        if ymax > ymin:
            pad = 0.05 * (ymax - ymin)
            ax.set_ylim(ymin - pad, ymax + pad)
        if legend and len(curves) > 1:
            ax.legend(fontsize=7, framealpha=0.8)

    def end(self):
        if not self.rows:
            return
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        rows = self.rows
        if self.info.plot_x_axis == "auto":
            self.use_W = 2 * sum(r.W_GeV < 2.0 for r in rows) > len(rows)
        else:
            self.use_W = self.info.plot_x_axis == "W"
        xt = "W [GeV]" if self.use_W else "x"
        series = make_series(rows)
        colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
        with PdfPages(self.file) as pdf:
            fig, axs = plt.subplots(2, 2, figsize=(14, 10))
            fig.suptitle("RCSLACPOL: " + self.info.title)
            ax = axs[0][0]
            for s, (label, idx) in enumerate(series):
                ax.plot([rows[i].x for i in idx], [rows[i].Q2_GeV2 for i in idx], "o", ms=3,
                        color=colors[s % len(colors)], label=label)
            ax.set_title("kinematic coverage", fontsize=10)
            ax.set_xlabel("x")
            ax.set_ylabel("$Q^2$ [GeV$^2$]")
            ax.grid(True, alpha=0.4)
            for ax, title, yt, f in (
                    (axs[0][1], r"$\delta_u = \sigma_{rad}/\sigma_{Born} - 1$ (unpolarized)", r"$\delta_u$ [%]",
                     lambda r: 100 * r.delta_unpol),
                    (axs[1][0], r"$A_{rc} = A_{Born} - A_{rad}$", r"$A_{rc}$", lambda r: r.A_rc_additive),
                    (axs[1][1], r"radiative dilution $f_{rc}$", r"$f_{rc}$", lambda r: r.f_rc)):
                self._panel(ax, title, xt, yt, [(self._curve(idx, f), label, {"color": colors[s % len(colors)]})
                                                for s, (label, idx) in enumerate(series)])
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
            c1, c2, c3 = "tab:blue", "tab:red", "tab:green"
            for label, idx in series:
                C = lambda f: self._curve(idx, f)   # noqa: E731
                fig, axs = plt.subplots(2, 3, figsize=(14, 10))
                fig.suptitle(label)
                self._panel(axs[0][0], "unpolarized correction", xt, r"$\delta_u$ [%]",
                            [(C(lambda r: 100 * r.delta_unpol_int), "internal", {"color": c1, "mfc": "none"}),
                             (C(lambda r: 100 * r.delta_unpol), "internal + external", {"color": c2})])
                self._panel(axs[0][1], "polarized correction", xt, r"$\delta_p$ [%]",
                            [(C(lambda r: 100 * r.delta_pol_int), "internal", {"color": c1, "mfc": "none"}),
                             (C(lambda r: 100 * r.delta_pol), "internal + external", {"color": c2})])
                frac = lambda t, s: 100 * t / s if s != 0 else math.nan   # noqa: E731
                self._panel(axs[0][2], r"internal tails / $\sigma_{int}$ (unpolarized)", xt, "fraction [%]",
                            [(C(lambda r: frac(r.tail_elastic_unpol, r.sigma_int_unpol)), "elastic", {"color": c1}),
                             (C(lambda r: frac(r.tail_quasielastic_unpol, r.sigma_int_unpol)), "quasi-elastic",
                              {"color": c3, "marker": "s"}),
                             (C(lambda r: frac(r.tail_inelastic_unpol, r.sigma_int_unpol)), "inelastic",
                              {"color": c2, "marker": "^"})])
                self._panel(axs[1][0], "asymmetries", xt, "A",
                            [(C(lambda r: r.A_born), "Born", {"color": "black"}),
                             (C(lambda r: r.A_int), "internal", {"color": c1, "mfc": "none"}),
                             (C(lambda r: r.A_rad), "internal + external", {"color": c2, "marker": "s"})])
                self._panel(axs[1][1], "asymmetry corrections", xt, r"$A_{rc}$",
                            [(C(lambda r: r.A_rc_additive), r"$A_{Born} - A_{rad}$", {"color": c1}),
                             (C(lambda r: r.A_rc_with_frc), r"$A_{Born} - A_{rad}/f_{rc}$",
                              {"color": c2, "mfc": "none"})])
                self._panel(axs[1][2], "radiative dilution", xt, r"$f_{rc}$",
                            [(C(lambda r: r.f_rc), r"$f_{rc}$", {"color": "black"})], legend=False)
                fig.tight_layout()
                pdf.savefig(fig)
                plt.close(fig)


class RootTreeWriter(ResultWriter):
    """results.root with the TTree "rc" (one branch per column, plus point and status), written
    with the uproot package (pip install uproot); the plots go to rc_plots.pdf ("pdf")."""

    def begin(self, info):
        try:
            import uproot  # noqa: F401
            import numpy  # noqa: F401
        except ImportError:
            raise RuntimeError("output format root needs the uproot package (pip install uproot); "
                               "use csv or pdf instead") from None
        self.file = join_path(info.output_dir, "results.root")
        if not info.overwrite and os.path.exists(self.file):
            raise RuntimeError(f"output file {self.file} exists (set run.overwrite = true or use --force)")
        self.rows = []

    def write(self, r):
        self.rows.append(r)

    def end(self):
        import numpy as np
        import uproot
        data = {"point": np.array([r.point for r in self.rows], dtype=np.int32),
                "status": np.array([r.status for r in self.rows], dtype=np.uint32)}
        for n in COLUMN_NAMES:
            data[n] = np.array([getattr(r, n) for r in self.rows], dtype=np.float64)
        with uproot.recreate(self.file) as f:
            # mktree: a TTree readable by every ROOT version (recent uproot writes a plain
            # dict assignment as an RNTuple, which TFile::Get<TTree> does not return)
            tree = f.mktree("rc", {n: v.dtype for n, v in data.items()}, title="RCSLACPOL results")
            tree.extend(data)

    def files(self):
        return [self.file]


def make_writers(formats):
    """Writers for the list of run.output_formats."""
    w = []
    for f in formats:
        if f == "legacy":
            w.append(LegacyWriter(False))
        elif f == "legacy_high":
            w.append(LegacyWriter(True))
        elif f == "table":
            w.append(TextWriter(False))
        elif f == "csv":
            w.append(TextWriter(True))
        elif f == "pdf":
            w.append(PlotWriter())
        elif f == "root":
            w.append(RootTreeWriter())
    return w


def write_run_info(path, info, warnings, extra=""):
    """run_info.toml: provenance as comments + the complete configuration (re-runnable)."""
    try:
        with open(path, "w") as o:
            o.write("# RCSLACPOL run record.  The settings below reproduce this run:\n"
                    "#   python -m rcslacpol run_info.toml     (set run.output_dir or run.overwrite first)\n"
                    f"# program : {info.version}\n"
                    f"# started : {info.started}\n"
                    f"# tables  : {info.data_dir_used}\n" + extra)
            for w in warnings:
                o.write(f"# warning : {w}\n")
            o.write(info.config_toml)
    except OSError:
        raise RuntimeError(f"could not write {path}") from None
