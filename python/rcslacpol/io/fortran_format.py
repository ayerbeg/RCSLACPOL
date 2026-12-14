# fortran_format.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Emulation of the Fortran edit descriptors used by the RCSLACPOL main program, with
gfortran's conventions, so that test.out / test.top are reproduced character for character.

Output (WRITE):

* Fw.d: fixed point; rounding from the exact binary value (Python's correctly rounded
  formatting = glibc printf = libgfortran); the optional leading zero of |x| < 1 is dropped
  if it does not fit; negative values that round to zero keep the sign (gfortran default
  -fsign-zero); NaN -> "NaN", +-Inf -> "Infinity"/"Inf" (right-justified); field overflow
  -> w asterisks.
* Ew.d: 0.dddddE+ee (exponent form +eee without the E for |e| > 99).
* Aw: right-justified (output) when w exceeds the string length, else leftmost w.

Input (READ, BLANK='NULL', PAD='YES' defaults):

* Fw.d/Dw.d/Ew.d: blanks ignored, implied decimal point if the field has none, exponent
  letters E/D/Q or a bare sign; empty field -> 0.
* Iw: blanks ignored, empty field -> 0.
* list-directed LOGICAL: first token, optional leading '.', T/F decides.
"""
import math


def _stars(w):
    return "*" * w


def _right(s, w):
    return _stars(w) if len(s) > w else " " * (w - len(s)) + s


def _nonfinite(x, w):
    """NaN / Inf representation of libgfortran (write_float.def, build_infnan_string);
    None for a finite x."""
    if math.isnan(x):
        return _stars(w) if w < 3 else _right("NaN", w)
    if math.isinf(x):
        if x < 0:
            return _right("-Infinity", w) if w >= 9 else (_right("-Inf", w) if w >= 4 else _stars(w))
        return _right("Infinity", w) if w >= 8 else (_right("Inf", w) if w >= 3 else _stars(w))
    return None


def fmt_F(x, w, d):
    """Fw.d"""
    s = _nonfinite(x, w)
    if s is not None:
        return s
    s = "%.*f" % (d, x)   # exact-value rounding, as libgfortran
    if d == 0:
        s += "."          # Fw.0 prints the decimal point
    if len(s) > w:
        # optional leading zero: "0.123" -> ".123", "-0.123" -> "-.123"
        if s.startswith("0."):
            s = s[1:]
        elif s.startswith("-0."):
            s = "-" + s[2:]
    return _right(s, w)


def fmt_E(x, w, d):
    """Ew.d"""
    s = _nonfinite(x, w)
    if s is not None:
        return s
    neg = math.copysign(1.0, x) < 0
    if x == 0.0:
        digits, e = "0" * d, 0
    else:
        t = "%.*e" % (d - 1, abs(x))   # "d.dddde+XX"
        mant, ex = t.split("e")
        digits = mant[0] + (mant[2:2 + d - 1] if d > 1 else "")
        e = int(ex) + 1                 # 0.d1d2... normalisation
    if abs(e) <= 99:
        ebuf = "E%c%02d" % ("-" if e < 0 else "+", abs(e))
    else:
        ebuf = "%c%03d" % ("-" if e < 0 else "+", abs(e))
    s = ("-" if neg else "") + "0." + digits + ebuf
    if len(s) > w:
        s = "-" + s[2:] if neg else s[1:]
    return _right(s, w)


def fmt_I(v, w):
    """Iw"""
    return _right(str(int(v)), w)


def fmt_A(s, w):
    """Aw (output)"""
    if len(s) >= w:
        return s[:w]
    return " " * (w - len(s)) + s


def field(record, col, w):
    """Field of width w starting at 1-based column ``col`` of ``record`` (blank padded)."""
    f = record[col - 1:col - 1 + w]
    return f + " " * (w - len(f))


def read_D(fld, d):
    """Dw.d / Fw.d / Ew.d input of one field."""
    s = "".join(c for c in fld if c not in " \t")   # BLANK='NULL': blanks are ignored
    if not s:
        return 0.0
    p = 0
    mant = ""
    if s[p] in "+-":
        mant += s[p]
        p += 1
    point = False
    digs = ""
    while p < len(s) and (s[p].isdigit() or s[p] == "."):
        if s[p] == ".":
            point = True
        digs += s[p]
        p += 1
    expo = 0
    if p < len(s):
        c = s[p].upper()
        if c in "EDQ":
            p += 1
        elif c not in "+-":
            raise ValueError(f"bad numeric input field '{fld}'")
        es = s[p:]
        if es in ("", "+", "-"):
            es += "0"
        try:
            expo = int(es, 10)
        except ValueError:
            raise ValueError(f"bad exponent in input field '{fld}'") from None
    if not point:
        expo -= d   # implied decimal point
    if digs in ("", "."):
        digs = "0"
    return float(f"{mant}{digs}e{expo}")


def read_I(fld):
    """Iw input of one field."""
    s = "".join(c for c in fld if c not in " \t")
    if not s:
        return 0
    try:
        return int(s, 10)
    except ValueError:
        raise ValueError(f"bad integer input field '{fld}'") from None


def read_list_logical(record):
    """READ(u,*) L: returns (value, ok); ok = False for a blank or unreadable record."""
    s = record.lstrip(" \t,")
    if not s:
        return False, False
    if s[0] == ".":
        s = s[1:]
    if not s:
        return False, False
    c = s[0].upper()
    if c == "T":
        return True, True
    if c == "F":
        return False, True
    return False, False
