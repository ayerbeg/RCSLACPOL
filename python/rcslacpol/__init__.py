# __init__.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""RCSLACPOL in Python: radiative corrections for polarized and unpolarized deep-inelastic
electron scattering (SLAC E142/E143/E154/E155, JLab EG1), translated from the 2012 Fortran
code (L. Stuart, D. Reyna, S. Kuhn, F. Wesselmann, K. Griffioen et al.) by way of the C++
translation, and validated against the Fortran.

Main entry points: ``python -m rcslacpol`` (command line, :mod:`rcslacpol.program`) and
:class:`rcslacpol.engine.Engine` (library use, one point at a time).  See the User manual.
"""
__version__ = "0.2.1"
