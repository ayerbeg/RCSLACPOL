# structure_function_model.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Interface between the radiative-correction integrators and the hadronic structure-function
models.  This is the plug-in point for new models.

The internal RC (``rc/internal_rc.py``) needs the hadronic tensor at the Born point and
inside the radiative-tail integrals: for the inelastic continuum (any W) and for the elastic
or quasi-elastic peak.  In the Fortran, sigmarNEW.f calls exactly two model entry points,
INELnew and ELASnew, and the main program calls Q_E_VANORDEN_INITnew.  Any class that
implements this interface can be plugged into the calculation (``Engine(...,
model_factory=...)``); :class:`rcslacpol.models.sf2012.StructureFunctions2012` is the 2012
model set.

Conventions (Kukhto & Shumeiko, Nucl. Phys. B219 (1983) 412), per nucleus:

* W1 = F1/M, W2 = F2/nu                  [GeV^-1]
* G1 = g1/(M^2 nu), G2 = g2/(M nu^2)     [GeV^-3]

with M the nucleon mass (0.938272 GeV) and nu = E - E' (the 2012 code uses the nucleon mass
also for nuclear targets).
"""
from abc import ABC, abstractmethod


class StructureFunctionModel(ABC):
    """Abstract model: derive from it (or from StructureFunctions2012) to plug in a new model."""

    @abstractmethod
    def inelastic_structure_functions(self, E_beam, E_prime, theta_deg, target):
        """[INELnew] inelastic (continuum) structure functions per nucleus.

        Parameters: incident and scattered energies [GeV], scattering angle [deg], target
        'P' proton, 'N' neutron, 'D' deuteron, '3' helium-3.  Which outputs are needed is
        signalled by ``context.flags.do_polarized`` / ``do_unpolarized``.
        Returns (W1, W2, G1, G2).
        """

    @abstractmethod
    def elastic_structure_functions(self, form_factor_model, pauli_model, Q2, E_beam, target, tail_type, M,
                                    W1, W2, G1, G2):
        """[ELASnew] structure functions of the elastic peak (delta function in W^2 removed).

        tail_type 1 = coherent elastic scattering on the nucleus (d, 3He); 2 = elastic proton
        or quasi-elastic scattering on the nucleons (incoherent sum, Pauli-suppressed).
        W1..G2 are returned unchanged for any other tail_type.  ``form_factor_model`` is
        in/out (the 2012 code overwrites it, defect B04).  ``target`` is the 2012 target
        code "NH3", "ND3", "LID", "HE3", "NEU"; M the mass of the struck object [GeV].
        Returns (form_factor_model, W1, W2, G1, G2).
        """

    def van_orden_init(self, Z, A, k_fermi_GeV, option):
        """[Q_E_VANORDEN_INITnew] set up the Van Orden Fermi-gas Pauli suppression
        (only called for pauli_model 4)."""
