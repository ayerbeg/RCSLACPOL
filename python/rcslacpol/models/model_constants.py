# model_constants.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the translation (no Fortran counterpart),
#                  through the C++ translation (include/rcslacpol/models/model_constants.hpp)
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Constants used by more than one file of the models package.

Constants used by a single model are at the top of that model's module; program-wide
physical constants are in ``rcslacpol.constants``.  Values are those of the Fortran, which
writes them out in each routine (newSFs.f NewFORM, F1F209.f F1F2QE09).
"""

PROTON_MAGNETIC_MOMENT = 2.792782    # mu_p [nuclear magnetons]
NEUTRON_MAGNETIC_MOMENT = -1.913148  # mu_n [nuclear magnetons]
DIPOLE_MASS2 = 0.71                  # Lambda^2 of the dipole form factor [GeV^2]
