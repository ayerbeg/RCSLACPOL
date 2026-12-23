# Model tables

These files are read at run time by the structure-function models of both model sets
(`rcslacpol/models/sf2012.py`, `rcslacpol/models/sf2021.py`, `rcslacpol/models/allm07.py`). They are plain text and are read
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
| `disa1n_fit_param.dat`, `disa1n_fit_error.dat` | DIS A1 fit of the neutron | 7 parameters; 7 x 7 error matrix (complete fit, S. E. Kuhn 2026; see below) |
| `disa1p_2021.dat`, `disa1p_err_2021.dat` | DIS A1 fit of the proton, 2021 model set (`models.dis_A1 = "sek_2021"`) | 9 parameters; 9 x 9 error matrix |
| `f00.ful`, `f90.ful`, `f99.ful` | deuteron smearing of F2 and F_L | 21 x 1000 rows `gamma_bin y f(y)` |
| `f11.ful`, `f12.ful`, `f21.ful`, `f22.ful` | deuteron smearing of g1 and g2 | same layout |
| `yelas.dat` | deuteron quasi-elastic peak position y(x, Q^2) | 40 rows; first row: x grid |

Grids of the resonance tables: `iQ2 = 1..40` is a logarithmic Q^2 grid with 13 bins per
decade starting at Q^2 = 0.0100786 GeV^2; `iW = 108..203` labels W in 10 MeV steps
(`iW = int(100 W - 0.5)`). The three model columns of the A1/A2 tables are alternative
parametrizations used for systematic studies (`models.resonance_asymmetry`); column 3 is the
nominal one.

## Neutron DIS A1 fit (defect B21, solved)

The DIS A1 parametrization has 7 parameters,
`A1 = xi^(p1 + p2 atan(p3^2 Q^2)) [1 + (p4 + p5 atan(p6^2 Q^2)) sin(pi xi^p7)]`.
The neutron files of the 2012 archive contained only 6 parameters and a 6 x 6 matrix (defect B21
of the Translation guide): deuteron, 3He and neutron runs stopped with "End of file reading
.../disa1n_fit_param.dat" at the first point that needed the neutron DIS fit (proton runs only
printed a warning). The files here are the complete fit supplied by S. E. Kuhn in December 2026
(7 parameters, 7 x 7 matrix; originals with MD5 sums kept outside the repository).

Note on the parameters: p4 = 58467, p5 = 22731 and p7 = -5.7e-6, so (p4 + p5 atan) sin(pi xi^p7)
is a product of a large and a small number. It is harmless in double precision.

If an incomplete file is placed in the data directory, the program warns (proton targets) or
stops (other targets). `tests/data/` contains a *padded* 7-parameter version of the archived fit (p7 = 0) with which the
regression references were made; it is not a physics fit.
