# Test data (not physics data)

`disa1n_fit_param.dat` and `disa1n_fit_error.dat` replace the archived 6-parameter neutron
DIS A1 fit of `data/` (see `data/README.md`) by a padded 7-parameter version: p7 = 0 and a
zero 7th row and column of the error matrix. With p7 = 0 the sine term vanishes and
A1n = xi^(p1 + p2 atan(p3^2 Q^2)).

They exist only so that the regression tests can run DIS kinematics. Proton results do not
depend on the neutron fit; **neutron, deuteron and 3He DIS results obtained with these files
are not physics.**
