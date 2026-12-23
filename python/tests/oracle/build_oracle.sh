#!/bin/bash
# build_oracle.sh
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.3 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

# Builds tests/oracle/build/liboracle.so: the routines of the Fortran program (2012 model
# set), compiled as a shared library so that the Python tests can call each
# Fortran routine through ctypes and compare it with its Python translation.
#
#   tests/oracle/build_oracle.sh [FORTRAN_SRC [LIBRARY_NAME]]
#
# FORTRAN_SRC is the src/ folder of the Fortran reference package of the RCSLACPOL suite
# (default: ../fortran/src next to this python/ folder, or $RCSLACPOL_FORTRAN_SRC).
# The options are those of the original build, plus -fPIC for the shared library.
# LIBRARY_NAME (default liboracle.so: the 2012 model set, newSFs_2012.f).  A name containing
# "2021" builds the 2021 model set (newSFs.f of 1/19/2026 with the fixes of defects B19, B55,
# B56, and the 2021-only files), as the Makefile of the package does with MODELS=2021:
#   tests/oracle/build_oracle.sh "" liboracle2021.so
# Only maintainers need this; the regression tests of the package do not.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
PY=$(cd "$HERE/../.." && pwd)
SRC=${1:-}
SRC=${SRC:-${RCSLACPOL_FORTRAN_SRC:-$PY/../fortran/src}}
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
# the file set of the model set (only if the source folder holds both versions of newSFs)
SKIP=""
if [ -f "$SRC/newSFs_2012.f" ]; then
  case "$LIBNAME" in
    *2021*) SKIP="newSFs_2012" ;;
    *)      SKIP="newSFs F1F207 f1f221redux sek_2021" ;;
  esac
fi
OBJS=()
for f in "$SRC"/*.f; do
  b=$(basename "$f" .f)
  case " $SKIP " in *" $b "*) continue ;; esac
  "$FC" -c $FFLAGS -I"$SRC" -I"$OBJ" "$f" -o "$OBJ/$b.o" 2> "$OBJ/$b.log" || { cat "$OBJ/$b.log"; exit 1; }
  OBJS+=("$OBJ/$b.o")
done
# the main program's entry point is renamed so that it cannot clash with the host's main
objcopy --redefine-sym main=rcslacpol_fortran_main "$OBJ/rcslacpol.o"
# only the objects of this file set (the folder may hold objects of an earlier build)
"$FC" -shared -o "$OUT/$LIBNAME" "${OBJS[@]}"
echo "built $OUT/$LIBNAME from $SRC ($("$FC" --version | head -n 1))"
