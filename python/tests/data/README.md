# Test data (not physics data)

`disa1n_fit_param.dat` and `disa1n_fit_error.dat` replace the neutron
DIS A1 fit of `data/` (see `data/README.md`) by a padded 7-parameter version: p7 = 0 and a
zero 7th row and column of the error matrix. With p7 = 0 the sine term vanishes and
A1n = xi^(p1 + p2 atan(p3^2 Q^2)).

They were needed while the archived neutron fit was incomplete (B21); since December 2026
`data/` carries the complete fit supplied by S. E. Kuhn. The regression references were made
with these padded files, and the tests keep using them so that the references stay valid. Proton results do not
depend on the neutron fit; **neutron, deuteron and 3He DIS results obtained with these files
are not physics.**
