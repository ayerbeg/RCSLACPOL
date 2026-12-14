# context.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# Translated from: the COMMON blocks of instruct.inc, radcon.inc (Fortran RCSLACPOL, 2012 version)
#                  (L. M. Stuart; D. Reyna, S. E. Kuhn, F. R. Wesselmann, K. A. Griffioen)
#                  through the C++ translation (include/rcslacpol/core/context.hpp)
# Translated by:   Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Run-time state shared by the models, the radiative-correction integrators and the target
integrations.

The Fortran passes this state through COMMON blocks; here it is one :class:`Context` object,
created by the engine (``engine.py``) from the run configuration and passed to every
component (no module-level mutable state):

* :class:`Flags`         model choices and switches   (Fortran /INSTRUCTL/, /INSTRUCTi/, /INSTRUCTc/)
* :class:`RunConstants`  target/lepton constants and integration settings (Fortran /RADCONST/)
* :class:`Fixes`         optional corrections of documented defects (see the Translation guide)

Integer "codes" are the numbers of the original control file (documented in
``io/config.py`` and ``engine.py``, where the typed, named options of the run file are translated into
them).  Fortran names are given in [brackets].

A few components also *write* to this state during a calculation, exactly as the Fortran
does (e.g. the internal RC sets the target mass for the elastic or quasi-elastic tail).
That is part of the faithful behaviour and is documented where it happens.
"""
from dataclasses import dataclass, field, fields


@dataclass
class Flags:
    """Model choices and switches of the calculation."""
    # --- what to calculate [/INSTRUCTL/] ---
    internal_peaking: bool = False      #: [INTPEAKING] internal RC in the peaking approximation (else exact)
    external_peaking: bool = False      #: [EXTPEAKING] external RC in the peaking approximation (else full)
    do_polarized: bool = False          #: [FL_POL] compute the polarized cross sections
    do_unpolarized: bool = False        #: [FL_UNPOL] compute the unpolarized cross sections
    tails_on: bool = False              #: [TAIL_ON] include the elastic and quasi-elastic radiative tails
    beam_depolarization: bool = False   #: [DEPOL] depolarization of the beam by bremsstrahlung
    multi_soft_photons: bool = False    #: [MULTISOFT] exponentiate the soft-photon correction
    suppress_resonances: bool = False   #: [NORES] remove the resonances from the unpolarized model
    # --- systematic-study switches (control-file names) ---
    radiators_minus_5pct: bool = False  #: [TARGNEG] all radiator thicknesses x 0.95
    radiators_plus_5pct: bool = False   #: [TARGPOS] all radiator thicknesses x 1.05
    external_cut_test: bool = False     #: [DELTEST] soft cut of the external RC = 0.05 GeV instead of 0.01
    external_Z_test: bool = False       #: [ZTEST] Z = 1 in the external RC
    # generalised versions (not in the Fortran; the switches above take precedence)
    radiator_scale: float = 1.0         #: factor on t_b and t_a (TARGNEG = 0.95, TARGPOS = 1.05)
    external_soft_cut: float = 0.01     #: soft-photon cut Delta of the external RC [GeV] (DELTEST = 0.05)
    # --- model codes [/INSTRUCTi/]; meaning of each value: io/config.py ---
    unpolarized_model_code: int = 0     #: [IUNPOL] set to 12 by the internal RC
    g2_model_code: int = 0              #: [IPOL] g2/A2 in the DIS region: 1 WW ... 7 Soffer limit
    form_factor_model_code: int = 0     #: [IFFMOD] nucleon form factors (overwritten to 21/22, defect B04)
    pauli_suppression_code: int = 0     #: [IPAULI] quasi-elastic Pauli suppression: 1 Stein ... 5 none
    polarized_resonance_code: int = 0   #: [IPOLRES] polarized resonance model (forced to 1 in 2012)
    dis_A1_model_code: int = 0          #: [IA1] DIS A1 fit: 4 nominal, 5 +1 sigma, 6 -1 sigma
    external_code: int = 0              #: [IEXTERNAL] external RC code: 1 extern.f, 2 externnew.f
    resonance_asymmetry_choice: int = 0  #: [AsymChoice] resonance A1/A2 tables: 11 nominal, 12-15 variations
    unpolarized_sf_choice: int = 0      #: [SFchoice] F1/F2 model: 11-19 (CB09 variants and errors)
    # control-file settings without effect in the 2012 code (kept for the record, defect B47)
    legacy_nmc: bool = False
    legacy_bodek1: bool = False
    legacy_error: bool = False
    # --- [/INSTRUCTc/] ---
    experiment: str = ""   #: [EXPER] 4-character experiment name used by the target integration
    target: str = ""       #: [TARG] target of the run: NH3, ND3, LID, HE3 or NEU


@dataclass
class RunConstants:
    """Target and lepton constants, set per kinematic point by the internal RC, and the
    integration settings set once by the engine."""
    target_mass: float = 0.0        #: [M] mass of the target for the current tail [GeV]
    target_mass2: float = 0.0       #: [M2]
    lepton_mass: float = 0.0        #: [ML] incident lepton mass [GeV]
    lepton_mass2: float = 0.0       #: [ML2]
    muon_mass2: float = 0.0         #: [MMU2] (vacuum polarization)
    tau_mass2: float = 0.0          #: [MTAU2] (vacuum polarization)
    alpha_over_pi: float = 0.0      #: [AOP]
    charge_u_squared: float = 0.0   #: [EU2]
    charge_d_squared: float = 0.0   #: [ED2]
    pi_squared: float = 0.0         #: [PI2]
    pion_threshold_MX2: float = 0.0  #: [MPITHR] lowest M_X^2 of the inelastic tail [GeV^2]
    fermi_momentum: float = 0.0     #: [PFERMI] k_F for the Pauli suppression models 2-4 [GeV]
    integration_tolerance: float = 0.0  #: [EPS] relative accuracy of the internal-RC integrals (1e-4)
    ode_first_step: float = 0.0     #: [H1] read but unused
    ode_min_step: float = 0.0       #: [HMIN] read but unused


@dataclass
class Fixes:
    """Optional corrections of defects of the 2012 code (each name starts with the defect ID
    of the Translation guide).  All False = the behaviour of the original code."""
    b02_a2n_lowq2_scaling: bool = False    #: G1G2new: scale A2p and A2n once each below Q2_0
    b03_ipol6_angle: bool = False          #: G1G2DIS IPOL=6: use deg_to_rad instead of 25.0
    b18_he3_rr_weighting: bool = False     #: G1G2new 3He in the resonance region: weight with F1n, F1p
    b22_b23_sekme_errors: bool = False     #: sek_me: propagate standard deviations, not variances
    b25_yoni_f90sum: bool = False          #: Yoni: accumulate f90sum (F2 -> F_L kernel)
    b26_signp_xeff: bool = False           #: F1F2new: use Xeff consistently in sigma_n/sigma_p
    b28_sekme_he3_signp: bool = False      #: sek_me 3He: use F1n/F1p
    b32_b33_extern_ep_weight: bool = False  #: EXTERNI5NEW: E'-side weight brems(y)/(1-y)
    b38_eg1_exit_angle: bool = False       #: INTEG1(B): evaluate RLEG1(B) at the scattering angle

    @classmethod
    def names(cls):
        return [f.name for f in fields(cls)]


@dataclass
class Context:
    """Everything a model or integrator may read (and, as in the Fortran, sometimes write)."""
    flags: Flags = field(default_factory=Flags)
    run_constants: RunConstants = field(default_factory=RunConstants)
    fixes: Fixes = field(default_factory=Fixes)
