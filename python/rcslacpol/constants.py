# constants.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: radcon.inc (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (include/rcslacpol/core/constants.hpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Physical constants of RCSLACPOL (the PARAMETERs of the Fortran ``radcon.inc``).

The values are those of the original code, kept on purpose so that the results do not
change: some are dated or rounded (pi = 3.141592654, alpha = 0.00729735, the "nucleon"
mass is the proton mass 0.938272 GeV, tau mass 1.7841 GeV).  Changing one of them changes
the radiative corrections at the level of the change.

Units: GeV for masses, GeV^2 microbarn for (hbar c)^2.  The Fortran name of each
constant is given in brackets.
"""

electron_mass = 0.000511          #: [ME] electron mass [GeV]
electron_mass2 = 2.61121e-07      #: [ME2] electron mass squared [GeV^2] (rounded value of ME*ME)
nucleon_mass = 0.938272           #: [MN] nucleon mass = proton mass [GeV]
nucleon_mass2 = 0.880354345984    #: [MN2] nucleon_mass squared [GeV^2]
muon_mass = 0.105658              #: [MMU] muon mass [GeV]
tau_mass = 1.7841                 #: [MTAU] tau mass [GeV] (old value; PDG today 1.77686)
pi = 3.141592654                  #: [PI] pi, truncated as in the Fortran
alpha = 0.00729735                #: [ALPHA] fine-structure constant
charge_u = 0.66666667             #: [EU] u-quark charge (units of e)
charge_d = -0.33333333            #: [ED] d-quark charge (units of e)
deuteron_mass = 1.87561339        #: [MD] deuteron mass [GeV]
pi0_mass = 0.1349739              #: [MPI] neutral-pion mass [GeV] (pion threshold)
he3_mass = 2.80841                #: [MHE3] 3He nucleus mass [GeV]
deg_to_rad = 1.745329252e-2       #: [RADCON] pi/180
hbarc2 = 389.379                  #: [HC2] (hbar c)^2 [GeV^2 microbarn]
