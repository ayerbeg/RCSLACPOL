# fortran.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""ctypes access to the original Fortran routines (the "oracle" of the translation).

The library ``tests/oracle/build/liboracle.so`` is built by ``tests/oracle/build_oracle.sh``
from the Fortran reference package of the RCSLACPOL suite (or ``$RCSLACPOL_ORACLE_LIB``).
gfortran conventions: lower-case name with a trailing underscore, every argument by
reference, LOGICAL = int32, and each CHARACTER argument adds a hidden length (size_t) at
the end of the argument list.  COMMON blocks are global symbols with a trailing
underscore; their layouts below follow the include files of the Fortran.
"""
import ctypes as C
import os

HERE = os.path.dirname(os.path.abspath(__file__))
LIB_PATH = os.environ.get("RCSLACPOL_ORACLE_LIB", os.path.join(HERE, "build", "liboracle.so"))
# The 2021 model set: the Fortran 2021 working copy, same routine names (a separate library,
# loaded RTLD_LOCAL, so the two do not mix): build_oracle.sh <2021 src> liboracle2021.so
LIB2021_PATH = os.environ.get("RCSLACPOL_ORACLE_LIB_2021", os.path.join(HERE, "build", "liboracle2021.so"))


def available():
    """True if the Fortran library has been built."""
    return os.path.exists(LIB_PATH)


_lib = None
_lib2021 = None


def available_2021():
    """True if the Fortran 2021 library has been built."""
    return os.path.exists(LIB2021_PATH)


def lib2021():
    """The loaded Fortran 2021 library (loaded at the first use)."""
    global _lib2021
    if _lib2021 is None:
        _lib2021 = C.CDLL(LIB2021_PATH)
    return _lib2021


def lib():
    """The loaded Fortran library (loaded at the first use)."""
    global _lib
    if _lib is None:
        _lib = C.CDLL(LIB_PATH)
    return _lib


def call(name, *args, restype=None, library=None):
    """Calls the Fortran routine ``name`` (without the underscore).

    Arguments: float -> REAL*8, int -> INTEGER*4, bool -> LOGICAL, str -> CHARACTER
    (its length is appended as hidden argument), ctypes objects are passed as they are.
    Returns ``(result, values)``: the function result (or None) and the values of all
    arguments after the call (strings as str), so that output arguments can be read.
    ``library``: a loaded library (default lib(), the 2012 one; lib2021() for the 2021 set).
    """
    f = getattr(library or lib(), name.lower() + "_")
    f.restype = restype
    cargs, hidden = [], []
    for a in args:
        if isinstance(a, bool):
            cargs.append(C.c_int(1 if a else 0))
        elif isinstance(a, int):
            cargs.append(C.c_int(a))
        elif isinstance(a, float):
            cargs.append(C.c_double(a))
        elif isinstance(a, str):
            buf = C.create_string_buffer(a.encode(), len(a))
            cargs.append(buf)
            hidden.append(C.c_size_t(len(a)))
        else:
            cargs.append(a)
    res = f(*[C.byref(a) if not isinstance(a, C.Array) else a for a in cargs], *hidden)
    vals = []
    for a in cargs:
        if isinstance(a, C.Array) and a._type_ is C.c_char:
            vals.append(a.raw.decode())
        elif hasattr(a, "value"):
            vals.append(a.value)
        else:
            vals.append(a)
    return res, vals


def common(name, ctype, library=None):
    """The COMMON block ``/name/`` as an instance of the ctypes type ``ctype``."""
    return ctype.in_dll(library or lib(), name.lower() + "_")


# ---- COMMON blocks (instruct.inc, radcon.inc, radvarfix.inc, radvar.inc, prinplot.inc) ----
D, I = C.c_double, C.c_int


class InstructL(C.Structure):
    _fields_ = [(n, I) for n in ("intpeaking fl_pol fl_unpol nmc nores bodek1 error targneg targpos "
                                 "deltest ztest tail_on extpeaking depol multisoft").split()]


class InstructI(C.Structure):
    _fields_ = [(n, I) for n in "iunpol ipol iffmod ipauli ipolres ia1 iexternal asymchoice sfchoice".split()]


class InstructC(C.Structure):
    _fields_ = [("exper", C.c_char * 4)]


class RadConst(C.Structure):
    _fields_ = [(n, D) for n in "M ML AOP EU2 ED2 M2 ML2 MMU2 MTAU2 MPITHR PI2 EPS H1 HMIN PFERMI".split()]


class RadVarFix2(C.Structure):
    _fields_ = [("poltype", C.c_char * 4), ("lepton", C.c_char * 4), ("targ", C.c_char * 3)]


_RVF3 = ("E EP THETAD THETAR K1:4 K2:4 P1:4 XI:4 ETA:4 Q:4 QDOTXI QDOTETA XIDOTETA P1DOTETA P1DOTXI "
         "P1DOTQ K1DOTETA K2DOTETA K2DOTXI Q2 XS YS PL PN S X Y W2 SX LAMBDAS RTLAMBDAS LAMBDAX RTLAMBDAX "
         "NN LAMBDAM RTLAMBDAM YM LM LMTAU TR LITLM J0 SP XP NUMAX LAMBDASP LAMBDAXP RTLAMBDASP RTLAMBDAXP "
         "LSP LXP AZ SSP DELTA C1 C2 C1HAT C2HAT SIG0KIN SIG0KINA SIG0KINP XCUT TS_ALPHA TS_BETA SCAT_PHIR")


class RadVarFix3(C.Structure):
    _fields_ = [(n.split(":")[0], D * 4) if ":" in n else (n, D) for n in _RVF3.split()]


class Info(C.Structure):
    _fields_ = [("external", I), ("next", I)]


_PP = ("SIGA SIGELTAILA SIGQTAILA SIGINTAILA SIGRADA SIGRADANOTAIL DELTA_I DELTA_E SIGP SIGELTAILP "
       "SIGQTAILP SIGINTAILP SIGRADP DELTP_I DELTP_E X Y DVR A0 ARAD_I ARAD_E RAT1_I RAT1_E RAT2 RAT3 "
       "ADIFF_I ADIFF_E FRC_I ARC_I FRC_E ARC_E")


class PrinPlot(C.Structure):
    _fields_ = [(n, D * 500) for n in _PP.split()]


class KinList(C.Structure):
    _fields_ = [(n, D) for n in "E0 EPFINAL THETA E Z XCUT".split()]


class KinList2(C.Structure):
    _fields_ = [(n, D) for n in "DELTA W2 TB TA".split()]


class BEloss(C.Structure):
    _fields_ = [("FZ", D), ("BZ", D)]
