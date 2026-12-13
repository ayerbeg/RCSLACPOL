# Model tables

These files are read at run time by the structure-function models of the 2012 configuration
(`rcslacpol/models/sf2012.py`, `rcslacpol/models/allm07.py`). They are plain text and are read
once, at the first point that needs them. The program looks for them in the directory given by
`run.data_dir` in the run file, then in `$RCSLACPOL_DATA`, then in the working directory (if
it contains `F2ALLM07.inp1`), and finally in this directory (installed with the package).
The files are byte-identical copies of the tables of the Fortran reference package.

| File | Used by | Content |
|---|---|---|
| `F2ALLM07.inp1` | ALLM07 F2 of the proton (DIS) | 23 lines `value error`, the fit parameters and their errors |
| `F2ALLM07.inp2` | ALLM07 F2 error | 23 x 23 covariance matrix, one number per line (529 lines) |
| `resaR_fit_final.dat` | R = sigma_L/sigma_T in the resonance region (`models.unpolarized = "CB09"`) | 3840 rows `iQ2 iW R_alt R` (R: nominal; the difference gives its uncertainty) |
| `resa1p_fit_final.dat`, `resa1n_fit_final.dat` | A1 of proton, neutron in the resonance region | 3840 rows `iQ2 iW A1_col1 A1_col2 A1_col3` |
| `resa2p_fit_final.dat`, `resa2n_fit_final.dat` | A2 of proton, neutron in the resonance region | 3840 rows `iQ2 iW A2_col1 A2_col2 A2_col3` |
| `disa1p_fit_param.dat`, `disa1p_fit_error.dat` | DIS A1 fit of the proton | 7 parameters; 7 x 7 error matrix |
| `disa1n_fit_param.dat`, `disa1n_fit_error.dat` | DIS A1 fit of the neutron | **6** parameters; 6 x 6 error matrix (see below) |
| `f00.ful`, `f90.ful`, `f99.ful` | deuteron smearing of F2 and F_L | 21 x 1000 rows `gamma_bin y f(y)` |
| `f11.ful`, `f12.ful`, `f21.ful`, `f22.ful` | deuteron smearing of g1 and g2 | same layout |
| `yelas.dat` | deuteron quasi-elastic peak position y(x, Q^2) | 40 rows; first row: x grid |

Grids of the resonance tables: `iQ2 = 1..40` is a logarithmic Q^2 grid with 13 bins per
decade starting at Q^2 = 0.0100786 GeV^2; `iW = 108..203` labels W in 10 MeV steps
(`iW = int(100 W - 0.5)`). The three model columns of the A1/A2 tables are alternative
parametrizations used for systematic studies (`models.resonance_asymmetry`); column 3 is the
nominal one.

## Known problem: neutron DIS A1 fit

The DIS A1 parametrization has 7 parameters,
`A1 = xi^(p1 + p2 atan(p3^2 Q^2)) [1 + (p4 + p5 atan(p6^2 Q^2)) sin(pi xi^p7)]`.
The archived neutron files contain only 6 parameters and a 6 x 6 matrix (defect B21 of the
Translation guide). Consequences:

* **Proton target (NH3):** no effect. The program prints a warning and continues; the
  neutron fit is evaluated in the DIS region but never enters proton results (checked:
  identical results with two different 7-parameter neutron fits).
* **Deuteron (ND3, LiD), 3He and neutron targets:** the run stops with
  "End of file reading .../disa1n_fit_param.dat" at the first point that needs the DIS
  spin structure functions of the neutron, i.e. a nucleon with W > 2.005 GeV or
  Q^2 > 10 GeV^2. For the deuteron, Fermi smearing samples the nucleon at W above the
  W of the point, so points from about W = 1.85 GeV on are already affected (example:
  E = 2.3 GeV, theta = 20 deg: W = 1.82 GeV runs, W = 1.90 GeV stops).

A valid 7-parameter neutron fit (and its 7 x 7 error matrix) must be supplied to run DIS
kinematics on these targets. `tests/data/` contains a *padded* version used only by the
regression tests; it is not a physics fit.
