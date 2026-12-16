#!/usr/bin/env python3
##########################################################
# Name: make_rgc_reference.py
# Written By: Darren W Upton (with Claude, Anthropic)
# Date: 15 December 2026
#
# Purpose: reference table for tests/rgc/test_rgc_radiator.cpp (RCSLACPOL RG-C target profile,
#          geometry "RGC"): the vertex nodes of the polarizable species (H in NH3, D in ND3) of the
#          layered model of DF_Calc/AuxTarget_RadModel.py, with
#            z, dz            node position [cm] and length (Gauss-Legendre weight) [cm]
#            vz, a(vz)        lab vertex [cm] and vz-window acceptance (AuxTarget_RadModel_v2, sigma 0.4 cm)
#            bt_before        b t before the vertex (AuxTarget.bt_before)
#            bt_after         b t after the vertex at theta (AuxTarget.bt_after, mean wall distance R_eff)
#            R_eff            mean wall distance [cm]
#          for NH3 and ND3, several packing fractions, the three run periods and several angles,
#          with the nominal geometry of RGC_Targets.py (contracted, side wall, no outside material).
#
# Run:  python3 make_rgc_reference.py --df-calc /path/to/DF_Calc
#       (writes reference/rgc_radiators.txt next to this script; needs what AuxTarget_RadModel_v2.py
#        needs: numpy, scipy, pandas, matplotlib)
#       then:  ctest -R rgc_radiator --output-on-failure   (in the RCSLACPOL build directory)
##########################################################
import argparse
import os
import sys

import numpy as np


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    p = argparse.ArgumentParser(description="Reference radiators of the RG-C targets for test_rgc_radiator")
    p.add_argument("--df-calc", required=True, help="directory with AuxTarget_RadModel.py, RGC_Targets.py, ...")
    p.add_argument("--out", default=os.path.join(here, "reference", "rgc_radiators.txt"))
    p.add_argument("--pf", type=float, nargs="+", default=[0.55, 0.65], help="bath packing fractions")
    p.add_argument("--theta", type=float, nargs="+", default=[7.0, 10.0, 20.0, 30.0, 40.0], help="angles [deg]")
    args = p.parse_args()

    sys.path.insert(0, os.path.abspath(args.df_calc))
    from AuxTarget_RadModel import AuxTarget, GEO_AUX, SP, vz_lab
    from AuxTarget_RadModel_v2 import vz_acceptance, DVZ_CM
    from RGC_Targets import PERIODS

    def g(x):
        return f"{float(x):.17g}"

    lines = ["# reference radiators of the RG-C targets (make_rgc_reference.py, AuxTarget_RadModel.py)",
             f"# geometry: {GEO_AUX}",
             f"# sigma_vz = {DVZ_CM} cm; periods: {PERIODS}",
             "# target pf period theta_deg node z_cm dz_cm vz_cm acceptance bt_before bt_after R_eff_cm"]
    for T, species in (("NH3", "H"), ("ND3", "D")):
        s = SP.index(species)
        for pf in args.pf:
            for period, cfg in PERIODS.items():
                t = AuxTarget(T, pf, GEO_AUX, shrink=True, raster=cfg["raster"])
                acc = vz_acceptance(t, period, tuple(cfg["vz_cut"]), DVZ_CM)
                vz = vz_lab(t, t.zn, period)
                sel = np.nonzero(t.N[:, s] > 0)[0]          # nodes of the bead column, in z order
                z = t.zn[sel]
                bb = t.bt_before(z)
                for th in args.theta:
                    ba = t.bt_after(np.deg2rad(th), z)
                    for k, n in enumerate(sel):
                        lines.append(" ".join([T, g(pf), period, g(th), str(k), g(t.zn[n]), g(t.dzn[n]), g(vz[n]),
                                               g(acc[n]), g(bb[k]), g(ba[k]), g(t.R_eff)]))
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {len(lines) - 4} rows to {args.out}")


if __name__ == "__main__":
    main()
