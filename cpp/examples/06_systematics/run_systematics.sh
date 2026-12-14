#!/bin/bash
# run_systematics.sh
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# C++ translation, version 0.2 (December 2026)
#
# New code of the C++ translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

# Example 6 -- systematic error of the radiative correction by model variation.
#
# Runs nominal.toml once with the nominal models and once per variation, then prints, for
# every kinematic point, the change of the additive asymmetry correction
# A_rc = A_born - A_rad (column 38 of results.txt) and of the radiative dilution f_rc
# (column 37) with respect to the nominal run.
#
# Usage:  ./run_systematics.sh [path/to/rcslacpol_cpp]       (about 30 s)
# The executable defaults to rcslacpol_cpp in the PATH.
set -euo pipefail
EXE=${1:-rcslacpol_cpp}
cd "$(dirname "$0")"

# name                 setting changed with respect to nominal.toml
VARIATIONS=(
  "F2_error            models.unpolarized_variation=F2_error"
  "R_error             models.unpolarized_variation=R_error"
  "A1_res_column2      models.resonance_asymmetry=A1_column2"
  "A2_res_column2      models.resonance_asymmetry=A2_column2"
  "A1_dis_plus_1sigma  models.dis_A1_variation=plus_1sigma"
  "A1_dis_minus_1sigma models.dis_A1_variation=minus_1sigma"
  "g2_zero             models.g2=zero"
  "radiators_plus_5pct systematics.radiator_scale=1.05"
  "radiators_minus_5pct systematics.radiator_scale=0.95"
  "internal_exact      radiative_correction.internal=exact"
)

echo "nominal"
"$EXE" nominal.toml --force > /dev/null
for v in "${VARIATIONS[@]}"; do
  read -r name setting <<< "$v"
  echo "$name ($setting)"
  "$EXE" nominal.toml --set "$setting" --set "run.output_dir=syst_out/$name" --force > /dev/null
done

# data rows of a results table: point, W, A_rc, f_rc
columns() { awk '!/^#/ && NF > 0 {print $1, $9, $38, $37}' "$1"; }

echo
printf "%-22s %5s %7s %12s %12s %10s\n" "variation" "point" "W_GeV" "A_rc" "dA_rc" "df_rc"
for v in "${VARIATIONS[@]}"; do
  read -r name setting <<< "$v"
  paste <(columns syst_out/nominal/results.txt) <(columns "syst_out/$name/results.txt") |
    awk -v n="$name" '{printf "%-22s %5d %7.3f %12.5f %12.5f %10.5f\n", n, $1, $2, $3, $7 - $3, $8 - $4}'
done
