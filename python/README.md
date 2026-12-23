# RCSLACPOL (Python)

Radiative corrections for inclusive scattering of polarized electrons on polarized
proton, deuteron and ³He targets, from the quasi-elastic peak through the resonance
region to deep-inelastic scattering. Pure-Python translation of the Fortran program
RCSLACPOL written for the SLAC experiments E142/E143/E154/E155 and the Jefferson Lab CLAS
EG1 experiments (L. Stuart, D. Reyna, S. Kuhn, F. Wesselmann, K. Griffioen), in its 2012
version, with S. Kuhn's 2021 update of the structure-function models. It is a sibling of the C++ translation: same physics, same run-file format, same
outputs, same numbers.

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

## Requirements and installation

Python ≥ 3.11 and NumPy. Optional: matplotlib (output format `pdf`), uproot (output
format `root`). Nothing is compiled.

Either use the folder in place,

```
export PYTHONPATH=/path/to/python          # the folder that contains rcslacpol/
python -m rcslacpol --help
```

or install it (the model tables are installed with the package):

```
pip install /path/to/python                # or: pip install -e /path/to/python
rcslacpol-py --help                        # same as python -m rcslacpol
```

## Run

```
cd examples
python -m rcslacpol quickstart.toml
```

```
python -m rcslacpol --template run.toml       # commented run file with every setting
python -m rcslacpol run.toml                  # run it
python -m rcslacpol run.toml --set models.g2=zero --set run.output_dir=g2zero
python -m rcslacpol --print-config run.toml   # every setting, defaults included
python -m rcslacpol old_control.file          # control file of the Fortran program
python -m rcslacpol --convert old_control.file run.toml
```

Output: `results.txt` (39 columns, described in its header), `results.csv`,
`rc_plots.pdf` (matplotlib), `results.root` (uproot), the tables `test.out`/`test.top` of
the original program, and `run_info.toml`, a complete re-runnable record of the run.

Library use, one point at a time:

```python
from rcslacpol.io.run_file import read_run_file
from rcslacpol.io.kinematics import KinematicPoint
from rcslacpol.engine import Engine

cfg = read_run_file("examples/quickstart.toml")
engine = Engine(cfg, data_dir="rcslacpol/data")
r = engine.compute(KinematicPoint(E_GeV=2.3, Eprime_GeV=1.4, theta_deg=20.0))
print(r.delta_unpol, r.f_rc, r.A_rc_additive)
```

## Speed

The Python needs 13 to 25 times the computing time of the C++, which computes the same
numbers (40 times with the full external integration, 4 times for the deuteron): a proton
point in the peaking approximation takes 10–40 s, a deuteron point in the resonance region
a few minutes, and the exact internal correction or the full external integration multiply
this by 10–100 (table of times in the User manual, chapter "What to expect"). Independent runs can
be started in parallel (one per core); see `examples/run_systematics.py`.

## Contents

| Path | Content |
|---|---|
| `rcslacpol/program.py`, `__main__.py` | command line, run loop |
| `rcslacpol/engine.py` | set-up of the models and the RC, calculation of one point |
| `rcslacpol/io/` | run file (TOML), legacy control file, kinematics input, output writers |
| `rcslacpol/models/` | structure functions, form factors, asymmetries |
| `rcslacpol/rc/` | internal and external radiative corrections |
| `rcslacpol/target/` | radiator geometries of the experiments, averaging over the vertex |
| `rcslacpol/numerics.py`, `fmath.py` | integrators; IEEE (Fortran-like) elementary functions |
| `rcslacpol/constants.py`, `context.py` | constants and shared run settings |
| `rcslacpol/data/` | model tables read at run time (see `rcslacpol/data/README.md`) |
| `examples/` | seven complete examples (see `examples/README.md`) |
| `tests/` | regression against the Fortran outputs; unit tests against the Fortran routines (maintainers) |
| `docs/manuals/` | User manual, Physics manual, Developer manual, Translation guide (PDF and LaTeX) |

## Tests

```
python3 tests/regression/run_legacy_cases.py --jobs 4      # 15 cases against the Fortran, ~20 min on 4 cores
python3 tests/regression/run_toml_cases.py --jobs 4        # 15 run files against the C++ results, ~45 min
python3 -m unittest discover -s tests -v                   # unit tests: need the Fortran oracle library
```

The first regression runs the legacy control files of the Fortran reference package and
compares `test.out`/`test.top` with the outputs of the original Fortran; the second runs
the regression run files of the C++ translation and compares every number of
`results.txt` with the C++ results. The unit tests call the
Fortran routines through `tests/oracle/` (build it with `tests/oracle/build_oracle.sh`;
needs gfortran and the Fortran package `../fortran`).

## Model sets

The default is S. Kuhn's 2021 structure-function model set (newer F1/F2 fits, a wider
resonance region, a 2021 proton A1 fit), the same as the default build of `fortran/`. The
2012 set is selected with `models.model_set = "2012"` or `--model-set=2012` (User manual,
`[models]`).
The neutron DIS A1 fit in `rcslacpol/data/` is the complete fit supplied by S. Kuhn in 2026 (the
archived one was incomplete, defect B21; `rcslacpol/data/README.md`).

## Documentation

`docs/manuals/` holds the four manuals as PDF (sources in LaTeX, `make` in each
directory). The User manual explains installation, input, output and the use of the
results; the Physics manual the formalism and the models; the Developer manual the code
and how to add models; the Translation guide the translation, its validation and the
defects found in the original code.
