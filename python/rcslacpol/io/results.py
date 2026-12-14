# results.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""The result of the radiative-correction calculation for one kinematic point, and the
column schema shared by all output writers.

Cross sections are d^2 sigma / (dOmega dE') in nb/(sr GeV) as computed by the code;
"unpol" is the spin-averaged cross section sigma_u, "pol" the polarized component sigma_p
(sigma = sigma_u -/+ sigma_p for the two helicity states), so A = sigma_p/sigma_u.  Born =
one-photon exchange; int = internally radiated (vertex, vacuum polarization, bremsstrahlung
in the scattering, tails); rad = fully radiated (internal + external straggling /
bremsstrahlung in the target materials).  Corrections are fractions.

Asymmetry corrections (E143, Phys. Rev. D 58, 112003 (1998), Eq. 54 and text)::

    A_rc_additive = A_born - A_rad              (add to the measured asymmetry)
    f_rc          = sigma_rad_unpol(no tails) / sigma_rad_unpol   (radiative dilution)
    A_rc_with_frc = A_born - A_rad / f_rc        (when the data are divided by f_rc)
"""

# Bits of PointResult.status
NO_TARGET_INTEGRATION = 1   # geometry none: nothing computed (defect B43)
FRC_NOT_COMPUTED = 2        # x_cut >= 1: f_rc and A_rc_with_frc not computed
NON_FINITE = 4              # a main result is NaN or infinite
POLARIZED_BORN_ZERO = 8     # sigma_born_pol = 0: delta_pol undefined

STATUS_LEGEND = ("1 = no target integration (nothing computed), 2 = f_rc not computed (x_cut >= 1), "
                 "4 = non-finite result, 8 = polarized Born cross section is 0")

#: legacy columns (test.out FORMAT 11, test.top FORMAT 12), values exactly as the Fortran
#: computes them (percentages, stale values included)
LEGACY_FIELDS = ("x", "Q2", "theta_deg", "E", "A0", "ARAD_I", "RAT1_I", "ADIFF_I", "DELTA_I", "DELTP_I",
                 "ARAD_E", "RAT1_E", "ADIFF_E", "FRC_E", "ARC_E", "DELTA_E", "DELTP_E",
                 "SIGA", "SIGELTAILA", "SIGQTAILA", "SIGINTAILA", "SIGRADA", "SIGRADANOTAIL",
                 "SIGP", "SIGELTAILP", "SIGQTAILP", "SIGINTAILP", "SIGRADP")


class LegacyRow:
    """One row of the legacy outputs (attributes LEGACY_FIELDS)."""
    __slots__ = LEGACY_FIELDS

    def __init__(self):
        for f in LEGACY_FIELDS:
            setattr(self, f, 0.0)


#: (name, unit, description) of every double-valued output column, in output order
COLUMNS = (
    ("E_GeV", "GeV", "beam energy"),
    ("Eprime_GeV", "GeV", "scattered-electron energy"),
    ("theta_deg", "deg", "scattering angle"),
    ("phi_deg", "deg", "azimuth of the scattered electron (arbitrary polarization)"),
    ("x", "", "Bjorken x"),
    ("Q2_GeV2", "GeV^2", "four-momentum transfer squared"),
    ("W_GeV", "GeV", "invariant mass of the hadronic final state"),
    ("nu_GeV", "GeV", "energy transfer E - E'"),
    ("y", "", "nu / E"),
    ("epsilon", "", "virtual-photon polarization parameter"),
    ("x_cut", "", "x_cut used for f_rc"),
    ("t_before_X0", "X0", "radiator before the vertex (mean over vertices, scaled)"),
    ("t_after_X0", "X0", "radiator after the vertex (mean over vertices, scaled)"),
    ("sigma_born_unpol", "nb/(sr GeV)", "Born cross section, unpolarized"),
    ("sigma_born_pol", "nb/(sr GeV)", "Born cross section, polarized component"),
    ("A_born", "", "Born asymmetry sigma_born_pol / sigma_born_unpol"),
    ("delta_vertex_vacuum", "", "vertex + vacuum-polarization correction delta_VR (KS83 Eq. 33)"),
    ("tail_elastic_unpol", "nb/(sr GeV)", "elastic radiative tail (internal), unpolarized"),
    ("tail_elastic_pol", "nb/(sr GeV)", "elastic radiative tail (internal), polarized"),
    ("tail_quasielastic_unpol", "nb/(sr GeV)", "quasi-elastic radiative tail (internal), unpolarized"),
    ("tail_quasielastic_pol", "nb/(sr GeV)", "quasi-elastic radiative tail (internal), polarized"),
    ("tail_inelastic_unpol", "nb/(sr GeV)", "inelastic radiative tail (internal), unpolarized"),
    ("tail_inelastic_pol", "nb/(sr GeV)", "inelastic radiative tail (internal), polarized"),
    ("sigma_int_unpol", "nb/(sr GeV)", "internally radiated cross section, unpolarized"),
    ("sigma_int_pol", "nb/(sr GeV)", "internally radiated cross section, polarized"),
    ("A_int", "", "internally radiated asymmetry"),
    ("sigma_rad_unpol", "nb/(sr GeV)", "fully radiated cross section, unpolarized"),
    ("sigma_rad_unpol_no_tails", "nb/(sr GeV)", "fully radiated, unpolarized, without tails (for f_rc)"),
    ("sigma_rad_pol", "nb/(sr GeV)", "fully radiated cross section, polarized"),
    ("A_rad", "", "fully radiated asymmetry"),
    ("delta_unpol_int", "", "sigma_int_unpol / sigma_born_unpol - 1"),
    ("delta_pol_int", "", "sigma_int_pol / sigma_born_pol - 1"),
    ("delta_unpol", "", "sigma_rad_unpol / sigma_born_unpol - 1"),
    ("delta_pol", "", "sigma_rad_pol / sigma_born_pol - 1"),
    ("f_rc", "", "radiative dilution sigma_rad_unpol_no_tails / sigma_rad_unpol"),
    ("A_rc_additive", "", "A_born - A_rad (E143 Eq. 54)"),
    ("A_rc_with_frc", "", "A_born - A_rad / f_rc"),
)
COLUMN_NAMES = tuple(c[0] for c in COLUMNS)


class PointResult:
    """Result of one point: ``point`` (1-based input order), ``status`` (bits above), one
    attribute per entry of COLUMNS, and ``legacy`` (LegacyRow, for the byte-compatible
    legacy writer)."""
    __slots__ = ("point", "status", "legacy") + COLUMN_NAMES

    def __init__(self):
        self.point = 0
        self.status = 0
        self.legacy = LegacyRow()
        for n in COLUMN_NAMES:
            setattr(self, n, 0.0)

    def as_dict(self):
        """{"point": .., "status": .., column: value, ...}"""
        d = {"point": self.point, "status": self.status}
        d.update((n, getattr(self, n)) for n in COLUMN_NAMES)
        return d
