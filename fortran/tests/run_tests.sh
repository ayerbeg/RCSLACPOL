#!/bin/bash
# Runs RCSLACPOL on the test cases and compares its output files, byte by byte, with the
# reference outputs of the original 2012 code (see README.md, "Tests").
#
#   tests/run_tests.sh            quick set (about 3 minutes)
#   tests/run_tests.sh all        every case (about 1.5 hours; two cases take 16 and 43 minutes)
#   tests/run_tests.sh CASE ...   the named cases (file names in tests/cases without .file)
#
# Each case runs in a new directory tests/runs/<date-time>/<case>, which is kept.
# The program is build/rcslacpol unless RCSLACPOL_EXE names another one.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PKG=$(dirname "$HERE")
# RCSLACPOL_MODELS = 2021 (default: build/, tests/reference/) or 2012 (build-2012/,
# tests/reference_2012/: the outputs of the original 2012 code)
MODELS=${RCSLACPOL_MODELS:-2021}
case "$MODELS" in
  2021) REFDIR=$HERE/reference;      DEFEXE=$PKG/build/rcslacpol ;;
  2012) REFDIR=$HERE/reference_2012; DEFEXE=$PKG/build-2012/rcslacpol ;;
  *) echo "RCSLACPOL_MODELS must be 2021 or 2012"; exit 2 ;;
esac
EXE=${RCSLACPOL_EXE:-$DEFEXE}
[ -x "$EXE" ] || { echo "no executable $EXE: run 'make' first"; exit 2; }

QUICK="shipped eg1b_nh3 e155_nh3 e155_nh3_high nd3_short e143_1 e155_1_arbi e155_1_tran
       e155_1_tp_zt_ms e155_1_oldext e155_3 e80_xcut eg1a_1 eg1b_2 eg1b_3"
LONG="e143_2 e143_4 e155_2 e155_4 eg1b_4 e142_he3 e154_he3 eg1b_1_full nd3_eg1b"
case "${1:-quick}" in
  quick) CASES=$QUICK ;;
  all)   CASES="$QUICK $LONG" ;;
  *)     CASES="$*" ;;
esac

# Tables are read from the data folder compiled into the program, except the padded
# neutron A1 fit of tests/data, which is linked into each run directory (tests/data/README.md).
unset RCSLACPOL_DATA

RUNS=$HERE/runs/$(date +%Y%m%d-%H%M%S)-$MODELS
mkdir -p "$RUNS"
echo "runs in $RUNS (models $MODELS, references ${REFDIR##*/})"
n_fail=0
for c in $CASES; do
  ctl=$HERE/cases/$c.file
  [ -f "$ctl" ] || { echo "$c: no control file $ctl"; n_fail=$((n_fail+1)); continue; }
  d=$RUNS/$c
  mkdir "$d"
  ln -s "$HERE"/kin/* "$HERE"/data/*.dat "$d"/
  cp "$ctl" "$d"/
  opt=""; [[ $c == *_high ]] && opt=high
  start=$SECONDS
  (cd "$d" && "$EXE" "$c.file" $opt > stdout.log 2> stderr.log)
  status=$?
  t=$((SECONDS-start))
  result=""
  for ref in "$REFDIR"/"$c".*; do
    out=${ref##*/$c.}
    if cmp -s "$ref" "$d/$out"; then result="$result $out identical,"
    else result="$result $out DIFFERS,"; n_fail=$((n_fail+1)); fi
  done
  stray=$(cd "$d" && ls fort.* 2>/dev/null | tr '\n' ' ')
  [ -n "$stray" ] && { result="$result stray files: $stray"; n_fail=$((n_fail+1)); }
  [ $status -ne 0 ] && { result="$result exit code $status"; n_fail=$((n_fail+1)); }
  printf "%-16s %5d s %s\n" "$c" "$t" "${result%,}"
done
if [ $n_fail -eq 0 ]; then echo "ALL TESTS PASSED"; else echo "$n_fail PROBLEM(S)"; exit 1; fi
