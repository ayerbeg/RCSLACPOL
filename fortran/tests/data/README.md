# Test data (not physics data)

`disa1n_fit_param.dat` and `disa1n_fit_error.dat` replace, for the tests only, the neutron
DIS A1 fit of `data/`. The files in `data/` hold a 6-parameter fit, but `sek_me.f` (the DIS A1
model of the 2012 code, IA1 = 4, 5, 6) reads 7 parameters and a 7x7 error matrix, at its first
call, for every target. With the files of `data/`, every run that reaches the DIS A1 model
(W > 2 GeV) stops with "End of file". No 7-parameter neutron fit exists in the original
distribution.

These copies add p7 = 0 and a zero 7th row and column of the error matrix. With p7 = 0 the
sine term of the fit vanishes and A1n = xi^(p1 + p2 atan(p3^2 Q^2)).

The test script links them into every run directory, where they take precedence over
`data/` (see "Data tables" in ../../README.md). Proton results do not depend on the neutron
fit. **Neutron, deuteron and 3He DIS results obtained with these files are not physics.**
