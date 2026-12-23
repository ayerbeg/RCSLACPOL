# legacy_control_file.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: rcslacpol.f (input part) (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (src/io/legacy_control_file.cpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Reader of the Fortran RCSLACPOL control file (rcslacpol.file).

Reproduces the Fortran READ statements of rcslacpol.f exactly (fixed record positions,
A3/A4/A6/I2/D5.3 edit descriptors, list-directed logicals, records skipped by count):

* 1-2    INTPEAKING, EXTPEAKING (list-directed LOGICAL)
* 3      TARG (1X,A3)          4  PFERMI (1X,D5.3)      5  POLTYPE (1X,A4)
* 6      EXPERIMENT (1X,A6)    7-12 IFFMOD, IPOL, IPOLRES, IPAULI, IA1, IEXTERNAL (1X,I2)
* 13     AsymChoice (1X,I2) + 9 comment records;  23  SFchoice (1X,I2) + 6 comment records
* 30-32  kinematics, output and top-output file names (A40, first column skipped)
* 33     comment;  34-42 NMC, NORES, BODEK1, ERROR, TARGNEG, TARGPOS, DELTEST, ZTEST,
         MULTISOFT (list-directed LOGICAL);  43-44 (ARBI only) TS_ALPHA, TS_BETA [deg]

The result is a RunConfig with ``legacy.from_control_file = True``: the engine then uses the
raw codes, so the Fortran is reproduced even for invalid codes.  Settings that have no valid
modern equivalent, or no effect, are reported in ``warnings`` (defect B47).
"""
from . import config as C
from .fortran_format import field, read_D, read_I, read_list_logical
from .list_directed import parse_fortran_real


class _RecordFile:
    """Sequential formatted file read record by record (Fortran unit semantics)."""

    def __init__(self, path):
        try:
            with open(path) as f:
                self.lines = f.read().split("\n")
        except OSError:
            raise RuntimeError(f"could not open input file >{path}<") from None
        if self.lines and self.lines[-1] == "":
            self.lines.pop()   # final newline: no extra record
        self.pos = 0

    def next(self, what):
        """Next record; raises at end of file (READ without END=)."""
        if self.pos >= len(self.lines):
            raise RuntimeError(f"end of file while reading {what}")
        self.pos += 1
        return self.lines[self.pos - 1]

    def skip(self, n, what):
        for _ in range(n):
            self.next(what)


def _read_logical(f, what):
    """READ(u,*) LOGICAL: blank records are skipped, the first token decides."""
    while True:
        rec = f.next(what)
        v, ok = read_list_logical(rec)
        if ok:
            return v
        if rec.strip(" \t"):
            raise RuntimeError(f"bad logical value for {what}: '{rec}'")


def _read_real(f, what):
    """READ(u,*) REAL*8 (first token of the next non-blank record)."""
    while True:
        rec = f.next(what)
        s = rec.lstrip(" \t,")
        if not s:
            continue
        end = len(s)
        for i, ch in enumerate(s):
            if ch in " \t,/":
                end = i
                break
        return parse_fortran_real(s[:end])


def _file_name(a40):
    """LEN = INDEX(NAME,'  ') - 1 (or LEN(NAME)); file = NAME(2:LEN), trailing blanks trimmed."""
    p = a40.find("  ")
    n = len(a40) if p < 0 else p
    return (a40[1:n] if n >= 2 else "").rstrip(" ")


def _read_i2(f, what):
    return read_I(field(f.next(what), 2, 2))


def is_toml_file(path):
    """True if the file looks like a TOML run file (extension .toml)."""
    return path.endswith(".toml")


def read_legacy_control_file(path, high_precision=False, warnings=None):
    """Reads a legacy control file.  ``high_precision`` selects the "high" output
    (legacy_high) instead of test.out/test.top, as the second command-line argument of the
    Fortran.  Raises RuntimeError if the file cannot be read."""
    if warnings is None:
        warnings = []
    c = C.RunConfig()
    L = c.legacy
    L.from_control_file = True
    ctl = _RecordFile(path)

    # ---- records 1-32 ----
    c.rc.internal = "peaking" if _read_logical(ctl, "INTPEAKING") else "exact"
    c.rc.external = "peaking" if _read_logical(ctl, "EXTPEAKING") else "full"
    L.targ = field(ctl.next("TARG"), 2, 3)
    c.target.fermi_momentum_GeV = read_D(field(ctl.next("PFERMI"), 2, 5), 3)
    L.poltype = field(ctl.next("POLTYPE"), 2, 4)
    L.experiment = field(ctl.next("EXPERIMENT"), 2, 6)
    L.iffmod = _read_i2(ctl, "IFFMOD")
    L.ipol = _read_i2(ctl, "IPOL")
    L.ipolres = _read_i2(ctl, "IPOLRES")
    L.ipauli = _read_i2(ctl, "IPAULI")
    L.ia1 = _read_i2(ctl, "IA1")
    L.iexternal = _read_i2(ctl, "IEXTERNAL")
    L.asym_choice = _read_i2(ctl, "AsymChoice")
    ctl.skip(9, "AsymChoice comments")    # (1X,I2,/////////)
    L.sf_choice = _read_i2(ctl, "SFchoice")
    ctl.skip(6, "SFchoice comments")      # (1X,I2,//////)
    c.kinematics.file = _file_name(field(ctl.next("FILENAME1"), 1, 40))
    c.kinematics.format = "legacy"
    c.run.legacy_out_file = _file_name(field(ctl.next("FILENAME2"), 1, 40))
    c.run.legacy_top_file = _file_name(field(ctl.next("FILENAME3"), 1, 40))
    ctl.skip(1, "model-flag header")      # (A40,/)
    # ---- records 34-42 ----
    L.nmc = _read_logical(ctl, "NMC")
    c.models.suppress_resonances = _read_logical(ctl, "NORES")
    L.bodek1 = _read_logical(ctl, "BODEK1")
    L.error = _read_logical(ctl, "ERROR")
    L.targneg = _read_logical(ctl, "TARGNEG")
    L.targpos = _read_logical(ctl, "TARGPOS")
    L.deltest = _read_logical(ctl, "DELTEST")
    L.ztest = _read_logical(ctl, "ZTEST")
    c.rc.multi_soft_photons = _read_logical(ctl, "MULTISOFT")
    if L.poltype == "ARBI":
        c.target.spin_polar_deg = _read_real(ctl, "TS_ALPHA")
        c.target.spin_azimuth_deg = _read_real(ctl, "TS_BETA")
    c.run.output_formats = ["legacy_high" if high_precision else "legacy"]

    # ---- typed equivalents (used by --convert and for the run record) ----
    warn = warnings.append
    m = C.parse_choice("material", L.targ)
    if m is None:
        if L.targ == "LID":
            c.target.material = "LiD"
        else:
            warn(f"TARG '{L.targ}' is not a known target")
    else:
        c.target.material = m
    p = C.parse_choice("polarization", L.poltype)
    if p is None:
        warn(f"POLTYPE '{L.poltype}' is not LONG, TRAN or ARBI")
    else:
        c.target.polarization = p

    exper4 = L.experiment[:4]

    def sampling():
        tmod = read_I(L.experiment[5:6])
        return ("center", "z_scan", "raster", "z_scan_raster")[(1 if tmod < 1 or tmod > 4 else tmod) - 1]

    models4 = {"E80 ": "E80", "E130": "E130", "E142": "E142", "E154": "E154"}
    sampled4 = {"E143": "E143", "E155": "E155", "EG1A": "EG1a", "EG1B": "EG1b"}
    if exper4 in models4:
        c.geometry.model = models4[exper4]
    elif exper4 in sampled4:
        c.geometry.model = sampled4[exper4]
        c.geometry.vertex_sampling = sampling()
    else:
        c.geometry.model = "none"
        warn(f"EXPERIMENT '{L.experiment}': no target integration, the Fortran computes nothing (B43)")

    if 1 <= L.ipol <= 7:
        c.models.g2 = C.canonical_values("g2")[L.ipol - 1]
    else:
        warn(f"IPOL={L.ipol} is not 1-7: the Fortran sets A1 = A2 = 0 in DIS")
    if 1 <= L.ipauli <= 5:
        c.models.quasielastic_suppression = C.canonical_values("quasielastic_suppression")[L.ipauli - 1]
    else:
        warn(f"IPAULI={L.ipauli} is not 1-5")
    if 4 <= L.ia1 <= 6:
        c.models.dis_A1_variation = C.canonical_values("dis_A1_variation")[L.ia1 - 4]
    elif 7 <= L.ia1 <= 9:   # 2021 code only
        c.models.model_set = "2021"
        c.models.dis_A1 = "sek_2021"
        c.models.dis_A1_variation = C.canonical_values("dis_A1_variation")[L.ia1 - 7]
        warn(f"IA1={L.ia1} exists only in the 2021 code: the 2021 model set is used")
    else:
        warn(f"IA1={L.ia1} is not 4-6: the Fortran sets the DIS A1 to 0 and prints an error at every call (B07)")
    if L.iexternal == 1:
        c.rc.external_code = "extern"
    elif L.iexternal != 2:
        warn(f"IEXTERNAL={L.iexternal} is not 1 or 2: the external RC result is undefined")
    if 11 <= L.sf_choice <= 19:
        k = L.sf_choice - 11
        c.models.unpolarized = C.canonical_values("unpolarized")[k // 3]
        c.models.unpolarized_variation = C.canonical_values("unpolarized_variation")[k % 3]
    elif L.sf_choice == 10 or 20 <= L.sf_choice <= 25:   # 2021 code only
        c.models.model_set = "2021"
        if L.sf_choice == 10:
            c.models.unpolarized = "CB07"
        else:
            k = L.sf_choice - 20
            c.models.unpolarized = "CK14" if k < 3 else "Christy21"
            c.models.unpolarized_variation = C.canonical_values("unpolarized_variation")[k % 3]
        warn(f"SFchoice={L.sf_choice} exists only in the 2021 code: the 2021 model set is used")
    else:
        warn(f"SFchoice={L.sf_choice} is not 11-19: the Fortran gives F1 = F2 = 0 (B05)")
    if 11 <= L.asym_choice <= 15:
        c.models.resonance_asymmetry = C.canonical_values("resonance_asymmetry")[L.asym_choice - 11]
    else:
        warn(f"AsymChoice={L.asym_choice} is not 11-15: the Fortran gives A1 = A2 = 0 (B06)")
    if L.iffmod != 22:
        warn(f"IFFMOD={L.iffmod} has no effect (overwritten by 22/21, B04)")
    if not L.nmc or L.bodek1 or L.error:
        warn("NMC, BODEK1 and ERROR have no effect in the 2012 code (B47)")
    if L.ipolres != 1:
        warn(f"IPOLRES={L.ipolres} has no effect (forced to 1, B47)")
    # generalised systematic switches
    if L.targneg:
        c.systematics.radiator_scale = 0.95
    if L.targpos:
        c.systematics.radiator_scale = 1.05
    if L.deltest:
        c.systematics.external_soft_cut_GeV = 0.05
    if L.ztest:
        c.systematics.external_Z = 1.0
    return c
