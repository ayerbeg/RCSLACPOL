#!/usr/bin/env bash
##########################################################
# Name: run_examples.sh
# Written By: Darren W Upton (with Claude, Anthropic)
# Date: 16 December 2026
#
# Purpose: run the RCSLACPOL examples and make the diagnostic plots of each
#          (plot_results.py: <example>/<output_dir>/plots/diagnostics.pdf + PNGs).
#
#   01 quickstart            EG1b NH3, resonance region (writes ROOT/PDF output if built with ROOT)
#   02 proton_dis            E143-like NH3, DIS
#   03 deuteron_resonance    ND3, EG1b, resonance region (about 2 min)
#   04 fixed_radiator        3He transverse, fixed radiators (about 1 min)
#   05 legacy_control_file   control file -> TOML (--convert), run with table + legacy outputs
#   06 systematics           10 model variations; plots overlay all of them (about 6 min)
#   07 custom_model          builds rcslacpol_myA1, runs example 2 with it, plots it against example 2
#   08 rgc                   RG-C NH3 (60 vertex nodes) and ND3 smoke test
#
# Run (from anywhere):
#   bash run_examples.sh                    all examples, executable ../build/rcslacpol_cpp
#   bash run_examples.sh 01 02 08           only these
#   EXE=/path/to/rcslacpol_cpp PYTHON=python3 JOBS=8 bash run_examples.sh
##########################################################
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
EXE="$(readlink -f "${EXE:-$HERE/../build/rcslacpol_cpp}")"
PYTHON="${PYTHON:-python3}"
JOBS="${JOBS:-8}"
PLOT="$HERE/plot_results.py"
[ -x "$EXE" ] || { echo "rcslacpol_cpp not found: $EXE (set EXE=...)"; exit 1; }

if [ $# -gt 0 ]; then WHICH=("$@"); else WHICH=(01 02 03 04 05 06 07 08); fi
FAILED=()

banner() { printf '\n========== %s ==========\n' "$1"; }
plot() { "$PYTHON" "$PLOT" "$@" || FAILED+=("plot $1"); }
run() {  # run <dir> <log> <command...>: run in <dir>, log to <dir>/<log>
  local dir=$1 log=$2; shift 2
  ( cd "$HERE/$dir" && "$@" > "$log" 2>&1 ) || { echo "FAILED: $* (see $dir/$log)"; FAILED+=("$dir"); return 1; }
  tail -n 1 "$HERE/$dir/$log"
}

for ex in "${WHICH[@]}"; do
  case "$ex" in
  01)
    banner "01 quickstart"
    run 01_quickstart run.log "$EXE" quickstart.toml --force &&
      plot "$HERE/01_quickstart/quickstart_out"
    ;;
  02)
    banner "02 proton_dis"
    run 02_proton_dis run.log "$EXE" e143_nh3.toml --force &&
      plot "$HERE/02_proton_dis/e143_out"
    ;;
  03)
    banner "03 deuteron_resonance"
    run 03_deuteron_resonance run.log "$EXE" nd3_resonance.toml --force &&
      plot "$HERE/03_deuteron_resonance/nd3_out"
    ;;
  04)
    banner "04 fixed_radiator"
    run 04_fixed_radiator run.log "$EXE" he3_transverse.toml --force &&
      plot "$HERE/04_fixed_radiator/he3_out"
    ;;
  05)
    banner "05 legacy_control_file"
    rm -f "$HERE/05_legacy_control_file/eg1b_nh3_converted.toml"   # --convert does not replace a file
    run 05_legacy_control_file convert.log "$EXE" --convert eg1b_nh3.ctl eg1b_nh3_converted.toml &&
      run 05_legacy_control_file run.log "$EXE" eg1b_nh3_converted.toml --force \
        --set 'run.output_formats=["table","legacy"]' --set run.output_dir=legacy_out &&
      plot "$HERE/05_legacy_control_file/legacy_out"
    ;;
  06)
    banner "06 systematics (about 6 min)"
    if run 06_systematics run.log bash ./run_systematics.sh "$EXE"; then
      cat "$HERE/06_systematics/run.log"
      dirs=("$HERE/06_systematics/syst_out/nominal")
      labels=(nominal)
      for d in "$HERE"/06_systematics/syst_out/*/; do
        name=$(basename "$d")
        [ "$name" = nominal ] && continue
        dirs+=("${d%/}"); labels+=("$name")
      done
      plot "${dirs[@]}" --labels "${labels[@]}" --out "$HERE/06_systematics/syst_out/plots" \
        --title "RC systematics, E143-like NH3 at 7 deg"
    fi
    ;;
  07)
    banner "07 custom_model (build + run)"
    if run 07_custom_model build.log bash -c "cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j$JOBS"; then
      [ -f "$HERE/02_proton_dis/e143_out/results.txt" ] ||
        run 02_proton_dis run.log "$EXE" e143_nh3.toml --force || true
      run 02_proton_dis custom.log "$HERE/07_custom_model/build/rcslacpol_myA1" e143_nh3.toml --force \
        --set run.output_dir=custom_A1_out &&
        plot "$HERE/02_proton_dis/e143_out" "$HERE/02_proton_dis/custom_A1_out" \
          --labels "nominal A1" "custom A1" --out "$HERE/07_custom_model/plots" \
          --title "Example 7: custom DIS A1 vs nominal (E143-like NH3)"
    fi
    ;;
  08)
    banner "08 rgc"
    run 08_rgc run_nh3.log "$EXE" rgc_nh3_summer22.toml --force &&
      plot "$HERE/08_rgc/rgc_nh3_summer22_out"
    run 08_rgc run_nd3.log "$EXE" rgc_nd3_resonance_smoke.toml --force &&
      plot "$HERE/08_rgc/rgc_nd3_smoke_out"
    ;;
  *)
    echo "unknown example '$ex' (01 .. 08)"; FAILED+=("$ex")
    ;;
  esac
done

banner "done"
echo "plots: <example>/<output_dir>/plots/diagnostics.pdf (06: 06_systematics/syst_out/plots, 07: 07_custom_model/plots)"
if [ ${#FAILED[@]} -gt 0 ]; then echo "failed: ${FAILED[*]}"; exit 1; fi
