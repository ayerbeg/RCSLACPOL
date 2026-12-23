#!/usr/bin/env python3
# custom_A1_model.py
# RCSLACPOL -- radiative corrections for polarized inclusive electron scattering
# Python translation, version 0.2.1 (December 2026)
#
# New code of the Python translation (no Fortran counterpart).
# Written by:      Carlos Ayerbe Gayoso <gayoso@jlab.org>
#                  with Claude (Anthropic)

"""Example 7 (Developer manual, "Adding a model"): the RCSLACPOL program with a different
DIS A1 for the proton, everything else from the 2021 model set (the default).

The A1 used here, A1p = x^0.7, is an illustration of the mechanism, not a fit.
Run exactly like ``python -m rcslacpol``, e.g.

    python custom_A1_model.py e143_nh3.toml --set run.output_dir=myA1_out
"""
import sys

from rcslacpol.models.sf2021 import StructureFunctions2021
from rcslacpol.program import command_line


class MyA1Model(StructureFunctions2021):
    """The 2021 model set with a user-defined DIS A1 of the proton."""

    def dis_A1(self, x, Q2, target, sigma_n_over_p):
        """Called wherever the code needs the DIS A1 (W > 2 GeV, or Q2 > 10 GeV^2).
        Returns (sigma_n_over_p, A1)."""
        # the fit of the model set first: it also sets sigma_n/sigma_p and handles n, d, 3He
        sigma_n_over_p, A1 = super().dis_A1(x, Q2, target, sigma_n_over_p)
        if target == "P":
            A1 = x ** 0.7   # the new proton A1
        return sigma_n_over_p, A1


if __name__ == "__main__":
    # same command line as python -m rcslacpol; the factory receives (context, data_dir)
    sys.exit(command_line(model_factory=lambda ctx, data_dir: MyA1Model(ctx, data_dir)))
