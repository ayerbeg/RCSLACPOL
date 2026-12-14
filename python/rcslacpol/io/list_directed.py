# list_directed.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Minimal emulation of Fortran list-directed input, ``READ(unit,*) v1,...,vn``.

Semantics reproduced: values are separated by blanks, tabs or commas; a READ starts at the
next record and continues over as many records as needed; whatever is left in the last
record used is skipped; D/d exponents are accepted.  Not supported (not used by the
RCSLACPOL data files): repeat counts ``r*c``, null values, the ``/`` terminator, quoted
strings.
"""
import re

_SEP = re.compile(r"[ \t,\r]+")


def parse_fortran_real(tok, where=""):
    """One Fortran numeric token (accepts D exponents); ValueError on failure."""
    try:
        return float(tok.replace("D", "E").replace("d", "e"))
    except ValueError:
        raise ValueError(f"bad numeric token {tok!r} in {where}") from None


class ListDirectedReader:
    """Reads a text file record by record, as successive ``READ(u,*)`` statements do."""

    def __init__(self, path):
        self.path = str(path)
        try:
            with open(self.path) as f:
                self._lines = f.read().split("\n")
        except OSError:
            raise FileNotFoundError(f"cannot open data file '{self.path}'") from None
        if self._lines and self._lines[-1] == "":
            self._lines.pop()
        self._pos = 0

    def read(self, n):
        """``READ(u,*)`` of n values; returns the list, or None at end of file (END=)."""
        out = []
        while len(out) < n:
            if self._pos >= len(self._lines):
                return None
            line = self._lines[self._pos]
            self._pos += 1
            for tok in _SEP.split(line):
                if tok:
                    out.append(parse_fortran_real(tok, self.path))
                    if len(out) == n:
                        break
        return out
