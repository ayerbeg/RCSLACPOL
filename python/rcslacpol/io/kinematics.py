# kinematics.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: rcslacpol.f (input part) (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/io/kinematics.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Kinematic points of a run: reading (legacy file, named-column table, inline list, grid)
and the derived inclusive variables.

The RC engine needs, per point, the beam energy E, the scattered energy E', the scattering
angle theta and x_cut (plus the electron azimuth phi for an arbitrarily polarized target).
Points given as (E, x, Q^2) or (E, W, Q^2), or on a grid in x or W, are converted to
(E, E', theta) with the nucleon mass M = 0.938272 GeV used by the code::

    nu = E - E',  Q^2 = 4 E E' sin^2(theta/2),  x = Q^2 / (2 M nu),  W^2 = M^2 + 2 M nu - Q^2.
"""
import math
from dataclasses import dataclass

from .. import constants
from ..fmath import div
from .fortran_format import field, read_D

kM = constants.nucleon_mass   # nucleon mass used throughout the code [GeV]
kDeg = math.pi / 180.0


@dataclass
class KinematicPoint:
    """One kinematic point, as given to the RC engine."""
    E_GeV: float = 0.0        # beam energy
    Eprime_GeV: float = 0.0   # scattered-electron energy
    theta_deg: float = 0.0    # scattering angle
    x_cut: float = 0.99       # definition of the radiative dilution f_rc (see the run file)
    phi_deg: float = 0.0      # azimuth of the scattered electron (arbitrary polarization only)


@dataclass
class DerivedKinematics:
    """Inclusive variables of a point (pure kinematics, nucleon mass M = 0.938272 GeV)."""
    nu_GeV: float
    Q2_GeV2: float
    x: float
    W_GeV: float
    y: float
    epsilon: float


def derive(p):
    s = math.sin(0.5 * p.theta_deg * kDeg)
    t2 = math.tan(0.5 * p.theta_deg * kDeg)
    nu = p.E_GeV - p.Eprime_GeV
    Q2 = 4.0 * p.E_GeV * p.Eprime_GeV * s * s
    x = div(Q2, 2.0 * kM * nu)
    W2 = kM * kM + 2.0 * kM * nu - Q2
    W = math.sqrt(W2) if W2 > 0.0 else math.nan
    y = nu / p.E_GeV
    eps = div(1.0, 1.0 + 2.0 * (1.0 + div(nu * nu, Q2)) * t2 * t2)
    return DerivedKinematics(nu, Q2, x, W, y, eps)


def eprime_from_x(E, theta_deg, x):
    """E' for beam energy E, angle and Bjorken x:
    x 2 M (E - E') = 4 E E' sin^2(theta/2)  =>  E' = M x E / (M x + 2 E sin^2(theta/2))."""
    s = math.sin(0.5 * theta_deg * kDeg)
    if not (x > 0.0):
        raise ValueError("x must be > 0")
    return kM * x * E / (kM * x + 2.0 * E * s * s)


def eprime_from_W(E, theta_deg, W):
    """E' for beam energy E, angle and W:
    W^2 = M^2 + 2 M (E - E') - 4 E E' sin^2(theta/2)  =>  E' = (M^2 + 2 M E - W^2)/(2 M + 4 E s^2)."""
    s = math.sin(0.5 * theta_deg * kDeg)
    ep = (kM * kM + 2.0 * kM * E - W * W) / (2.0 * kM + 4.0 * E * s * s)
    if not (ep > 0.0):
        raise ValueError("W too large for this beam energy and angle")
    return ep


def _read_lines(path):
    try:
        with open(path) as f:
            lines = f.read().split("\n")
    except OSError:
        raise RuntimeError(f"could not open kinematics file >{path}<") from None
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def _load_legacy(path, arbitrary):
    """Legacy kine.dat: two header records, then (3D10.3,D10.4[,D10.3]) per record until the
    end of the file (every record, even a blank one, is a point: Fortran READ semantics)."""
    pts = []
    for rec in _read_lines(path)[2:]:
        p = KinematicPoint()
        p.E_GeV = read_D(field(rec, 1, 10), 3)
        p.Eprime_GeV = read_D(field(rec, 11, 10), 3)
        p.theta_deg = read_D(field(rec, 21, 10), 3)
        p.x_cut = read_D(field(rec, 31, 10), 4)
        if arbitrary:
            p.phi_deg = read_D(field(rec, 41, 10), 3)
        pts.append(p)
    return pts


def _tokens(s):
    """Splits a data line at blanks, tabs and commas."""
    return s.replace("\t", " ").replace(",", " ").replace("\r", " ").split()


_ALIAS = {"e_gev": "E", "e": "E", "e0": "E", "eprime_gev": "Eprime", "eprime": "Eprime", "ep": "Eprime",
          "theta_deg": "theta", "theta": "theta", "th": "theta", "x_cut": "x_cut", "xcut": "x_cut",
          "phi_deg": "phi", "phi": "phi", "x": "x", "q2_gev2": "Q2", "q2": "Q2", "w_gev": "W", "w": "W"}


def _load_table(path, default_x_cut):
    """Named-column table: the first comment line whose tokens are all known column names
    defines the columns; '#' starts a comment; blank lines are ignored."""
    cols = []
    pts = []
    for n, line in enumerate(_read_lines(path), start=1):
        hash_pos = line.find("#")
        if hash_pos >= 0:
            if not cols:   # try to read the column header from this comment
                names = []
                for t in _tokens(line[hash_pos + 1:]):
                    if len(t) > 2 and t[0] == "[" and t[-1] == "]":
                        t = t[1:-1]
                    names.append(_ALIAS.get(t.lower(), ""))
                if names and all(names):
                    cols = names
            line = line[:hash_pos]
        tok = _tokens(line)
        if not tok:
            continue
        if not cols:
            raise RuntimeError(f"{path}:{n}: data before the column header (first comment line must name the "
                               "columns, e.g. '# E_GeV Eprime_GeV theta_deg')")
        if len(tok) != len(cols):
            raise RuntimeError(f"{path}:{n}: expected {len(cols)} values, found {len(tok)}")
        v = {}
        for c, t in zip(cols, tok):
            try:
                v[c] = float(t)
            except ValueError:
                raise RuntimeError(f"{path}:{n}: not a number: '{t}'") from None
        p = KinematicPoint(x_cut=v.get("x_cut", default_x_cut), phi_deg=v.get("phi", 0.0))
        if "E" not in v:
            raise RuntimeError(f"{path}:{n}: the beam energy column E_GeV is required")
        p.E_GeV = v["E"]
        try:
            if "Eprime" in v and "theta" in v:
                p.Eprime_GeV, p.theta_deg = v["Eprime"], v["theta"]
            elif "Q2" in v and ("x" in v or "W" in v):
                Q2 = v["Q2"]
                nu = Q2 / (2.0 * kM * v["x"]) if "x" in v else (v["W"] * v["W"] - kM * kM + Q2) / (2.0 * kM)
                p.Eprime_GeV = p.E_GeV - nu
                if not (p.Eprime_GeV > 0.0):
                    raise ValueError("E' <= 0")
                s2 = Q2 / (4.0 * p.E_GeV * p.Eprime_GeV)
                if not (0.0 < s2 < 1.0):
                    raise ValueError("no scattering angle for this Q2")
                p.theta_deg = 2.0 * math.asin(math.sqrt(s2)) / kDeg
            elif "theta" in v and ("x" in v or "W" in v):
                p.theta_deg = v["theta"]
                p.Eprime_GeV = (eprime_from_x(p.E_GeV, p.theta_deg, v["x"]) if "x" in v
                                else eprime_from_W(p.E_GeV, p.theta_deg, v["W"]))
            else:
                raise ValueError("columns must be (E, Eprime, theta), (E, x|W, Q2) or (E, theta, x|W)")
        except (ValueError, ZeroDivisionError) as e:
            raise RuntimeError(f"{path}:{n}: {e}") from None
        pts.append(p)
    if not pts:
        raise RuntimeError(f"{path}: no kinematic points")
    return pts


def load(k, default_x_cut, arbitrary_polarization):
    """All points of a run, in input order.  Raises RuntimeError with the file name and line
    number on any malformed input.  ``arbitrary_polarization`` selects whether the legacy file
    carries the 5th column (phi)."""
    if k.file:
        fmt = k.format
        if fmt == "auto":   # table if the first non-blank character is '#'
            try:
                with open(k.file) as f:
                    text = f.read()
            except OSError:
                raise RuntimeError(f"could not open kinematics file >{k.file}<") from None
            stripped = text.lstrip()
            fmt = "table" if stripped.startswith("#") else "legacy"
        return _load_legacy(k.file, arbitrary_polarization) if fmt == "legacy" else _load_table(k.file, default_x_cut)
    if k.points:
        return [KinematicPoint(p.E_GeV, p.Eprime_GeV, p.theta_deg, p.x_cut if p.x_cut >= 0 else default_x_cut, 0.0)
                for p in k.points]
    # grid: beam energy (outer) x angle x (E' | x | W) (inner)
    pts = []
    try:
        for E in k.grid_beam_energy_GeV:
            for th in k.grid_theta_deg:
                for ep in k.grid_Eprime_GeV:
                    pts.append(KinematicPoint(E, ep, th, default_x_cut, 0.0))
                for x in k.grid_x:
                    pts.append(KinematicPoint(E, eprime_from_x(E, th, x), th, default_x_cut, 0.0))
                for W in k.grid_W_GeV:
                    pts.append(KinematicPoint(E, eprime_from_W(E, th, W), th, default_x_cut, 0.0))
    except ValueError as e:
        raise RuntimeError(f"kinematics grid: {e}") from None
    for p in pts:
        if not (p.Eprime_GeV > 0.0) or not (p.Eprime_GeV < p.E_GeV):
            raise RuntimeError(f"kinematics grid: point with E' outside (0, E): E={p.E_GeV:f} theta={p.theta_deg:f}")
    return pts
