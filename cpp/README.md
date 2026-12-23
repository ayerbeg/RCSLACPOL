# RCSLACPOL (C++)

Radiative corrections for inclusive scattering of polarized electrons on polarized
proton, deuteron and ³He targets, from the quasi-elastic peak through the resonance
region to deep-inelastic scattering. C++17 translation of the Fortran program RCSLACPOL
written for the SLAC experiments E142/E143/E154/E155 and the Jefferson Lab CLAS EG1
experiments (L. Stuart, D. Reyna, S. Kuhn, F. Wesselmann, K. Griffioen), in its 2012
version, with S. Kuhn's 2021 update of the structure-function models.

For every kinematic point (E, E′, θ) the program computes the Born and the radiated
cross sections and asymmetries, the elastic, quasi-elastic and inelastic radiative tails,
and the corrections to apply to a measured asymmetry (radiative dilution f_rc and
additive correction A_rc):

- internal corrections after Kukhto and Shumeiko, Nucl. Phys. B219 (1983) 412, exact or
  in the peaking approximation;
- external corrections (bremsstrahlung in the target and windows) after Mo and Tsai and
  Tsai, for the built-in target geometries of E80, E130, E142, E143, E154, E155, EG1a,
  EG1b, or radiator thicknesses given by the user;
- the structure-function models of the 2021 set (default) or of the 2012 version
  (Christy–Bosted 2009, in 2021 also 2007, Christy–Kalantarians 2014, Christy 2021; ALLM07, R1998,
  resonance A1/A2 tables, a DIS A1 fit, Wandzura–Wilczek g2, Fermi smearing for the
  deuteron).

## Build and test

Requirements: a C++17 compiler and CMake ≥ 3.20; ROOT 6 optionally (ROOT and PDF
output). No other library is needed.

```
cmake -S . -B build
cmake --build build -j8
ctest --test-dir build -j4          # 15 regression cases, about 1.5 minutes
```

The executable is `build/rcslacpol_cpp`. `cmake --install build` (with
`-DCMAKE_INSTALL_PREFIX=...` at configuration) installs it with the model tables.

## Run

```
cd examples/01_quickstart
../../build/rcslacpol_cpp quickstart.toml
```

```
rcslacpol_cpp --template run.toml          # commented run file with every setting
rcslacpol_cpp run.toml                     # run it
rcslacpol_cpp run.toml --set models.g2=zero --set run.output_dir=g2zero
rcslacpol_cpp --print-config run.toml      # every setting, defaults included
rcslacpol_cpp old_control.file             # control file of the Fortran program
rcslacpol_cpp --convert old_control.file run.toml
```

Output: `results.txt` (39 columns, described in its header), `results.csv`,
`results.root` and `rc_plots.pdf` (with ROOT), the tables `test.out`/`test.top` of the
original program, and `run_info.toml`, a complete re-runnable record of the run.

## Contents

| Path | Content |
|---|---|
| `main.cpp` | the executable (command line in `src/driver/`) |
| `include/rcslacpol/`, `src/` | headers and sources, in the same module folders: |
| &nbsp;&nbsp;`driver/` | run loop, calculation of one point |
| &nbsp;&nbsp;`io/` | run file (TOML), legacy control file, kinematics input, output writers |
| &nbsp;&nbsp;`models/` | structure functions, form factors, asymmetries |
| &nbsp;&nbsp;`rc/` | internal and external radiative corrections |
| &nbsp;&nbsp;`target/` | radiator geometries of the experiments, averaging over the vertex |
| &nbsp;&nbsp;`numerics/` | integrators (adaptive Simpson, Runge–Kutta) |
| &nbsp;&nbsp;`core/` | constants and shared run settings |
| `data/` | model tables read at run time (see `data/README.md`) |
| `examples/` | seven complete examples (see `examples/README.md`) |
| `tests/` | regression cases with reference results; unit tests against the original Fortran (maintainers) |
| `docs/manuals/` | User manual, Physics manual, Developer manual, Translation guide (LaTeX) |
| `third_party/` | toml++ 3.4 (header-only, MIT licence) |

## Model sets

The default is S. Kuhn's 2021 structure-function model set (newer F1/F2 fits, a wider
resonance region, a 2021 proton A1 fit), the same as the default build of `fortran/`. The
2012 set is selected with `models.model_set = "2012"` or `--model-set=2012` (User manual,
`[models]`).
The neutron DIS A1 fit in `data/` is the complete fit supplied by S. Kuhn in 2026 (the
archived one was incomplete, defect B21; `data/README.md`).

## Documentation

The manuals are built with `make` in each directory of `docs/manuals/` (pdflatex and
bibtex). The User manual explains installation, input, output and the use of the
results; the Physics manual the formalism and the models; the Developer manual the code
and how to add models; the Translation guide the translation, its validation and the
defects found in the original code.
