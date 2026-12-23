#!/bin/bash
# build_oracle.sh
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

# Builds tests/oracle/build/liboracle.so: the routines of the original Fortran program
# (2012 version), compiled as a shared library so that the Python tests can call each
# Fortran routine through ctypes and compare it with its Python translation.
#
#   tests/oracle/build_oracle.sh [FORTRAN_SRC [LIBRARY_NAME]]
#
# FORTRAN_SRC is the src/ folder of the Fortran reference package of the RCSLACPOL suite
# (default: ../fortran/src next to this python/ folder, or $RCSLACPOL_FORTRAN_SRC).
# The options are those of the original build, plus -fPIC for the shared library.
# LIBRARY_NAME (default liboracle.so): the 2021 model set is validated against the Fortran 2021
# working copy (newSFs.f of 1/19/2026 with the fixes of defects B55, B56), built with
#   tests/oracle/build_oracle.sh .../work/fortran_2021/src liboracle2021.so
# Only maintainers need this; the regression tests of the package do not.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
PY=$(cd "$HERE/../.." && pwd)
SRC=${1:-${RCSLACPOL_FORTRAN_SRC:-$PY/../fortran/src}}
[ -f "$SRC/rcslacpol.f" ] || { echo "no Fortran sources in $SRC (give the src/ folder of the Fortran package)"; exit 2; }
SRC=$(cd "$SRC" && pwd)
OUT=$HERE/build
LIBNAME=${2:-liboracle.so}
OBJ=$OUT/obj
[ "$LIBNAME" = liboracle.so ] || OBJ=$OUT/obj_${LIBNAME%.so}
mkdir -p "$OBJ"
FC=${FC:-gfortran}
FFLAGS="-ffixed-line-length-none -fno-automatic -std=legacy -O2 -funroll-loops -fPIC"
# OPENDATA (datafile.f) needs the default data folder: the tables of the Python package.
printf "      CHARACTER*(*) DEFDIR\n      PARAMETER (DEFDIR='%s')\n" "$PY/rcslacpol/data" > "$OBJ/datadir.inc"
for f in "$SRC"/*.f; do
  b=$(basename "$f" .f)
  "$FC" -c $FFLAGS -I"$SRC" -I"$OBJ" "$f" -o "$OBJ/$b.o" 2> "$OBJ/$b.log" || { cat "$OBJ/$b.log"; exit 1; }
done
# the main program's entry point is renamed so that it cannot clash with the host's main
objcopy --redefine-sym main=rcslacpol_fortran_main "$OBJ/rcslacpol.o"
"$FC" -shared -o "$OUT/$LIBNAME" "$OBJ"/*.o
echo "built $OUT/$LIBNAME from $SRC ($("$FC" --version | head -n 1))"
