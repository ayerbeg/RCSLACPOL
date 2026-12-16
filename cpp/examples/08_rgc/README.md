# RG-C target profile (geometry `"RGC"`)

The RG-C target profile is Phase 1 of merging the CLAS12 Run Group C radiative-correction
chain into RCSLACPOL. The plan is in `Rad_Corr/RGC_RCSLACPOL_Merge_Plan.tex` of the RG-C
analysis repository.

The profile is an extension of the C++ translation. It has no Fortran counterpart and is not
in the Python translation. Every legacy run file, output and regression number stays
unchanged: the new keys are written to `run_info.toml` only for `model = "RGC"`, and the new
fix B55 is not part of `"all"`.

## What it does

`geometry.model = "RGC"` describes the polarized NH3/ND3 target of RG-C as in
`DF_Calc/RGC_Targets.py` and `DF_Calc/AuxTarget_RadModel.py`:

- **Layers along the beam**, from upstream to downstream:
  - Al bath window;
  - LHe;
  - Al cell window;
  - beads + LHe, split into vertex slices of 0.25 cm;
  - Al cell window;
  - LHe;
  - Al bath window.
- **Lengths:** bath 5.86 cm and cell 5.00 cm, contracted by -1.9 % when cold. The four Al
  foils hold 0.027 g/cm² in total. The bead fraction in the cell is PF L / l_cell, with PF the
  bath packing fraction of the DF note.
- **Radiators per material:** b and X0 from the DF note's Table III. Before the vertex:
  material from the upstream end. After the vertex: the straight track through the
  downstream window, or through the side wall (radius 1 cm) when it reaches the radius first.
- **Vertex weights:** each Gauss-Legendre node of the bead column is weighted by
  n_P dz a(vz). Here n_P is the density of H (NH3) or D (ND3), and
  a(vz) = Φ((vz_max - vz)/σ) - Φ((vz_min - vz)/σ) is the probability that the vertex is
  reconstructed inside the period's vz window (σ = 0.4 cm). With the DIS windows, a ≈ 1.
- **Radiator given to the external RC**, which has one effective Z = 7:
  - `radiator_b = "per_material"` (default): t = Σ bᵢtᵢ / b(Z_eff). This is DF note Eq. 14
    and the Python chain.
  - `radiator_b = "z_eff"`: t = Σ tᵢ, the convention of the legacy geometries.

  The F(Z) term of Tsai's spectrum stays at Z_eff = 7. The Python chain drops it, which is a
  ~1 % effect on the soft end of the spectrum.

Keys of `[geometry]`. All except `model` and `packing_fraction` have defaults.

| key | default | meaning |
|---|---|---|
| `model` | | `"RGC"` |
| `vertex_sampling` | | `"layers"` (Gauss-Legendre nodes per slice) or `"center"` (one vertex) |
| `period` | `"summer22"` | `summer22`, `fall22`, `spring23`: vz window, raster radius, bath position in vz |
| `packing_fraction` | required | bath packing fraction PF of the DF note |
| `shrink` | `true` | cold (contracted) bath and cell lengths |
| `raster_sampling` | `"mean_wall_distance"` | side-wall exit at R_eff (Python chain), or `"uniform_disk"`: 3 rings × 4 azimuths |
| `raster_radius_cm` | `-1` | < 0: the period's raster (0.60 FTon, 0.85 FTout) |
| `vz_window_cm` | `[]` | [vz_min, vz_max] of a(vz); [] = the period's DIS window |
| `vz_resolution_cm` | `0.4` | σ of a(vz); 0 = sharp window |
| `slice_cm`, `nodes_per_slice` | `0.25`, `3` | vertex slices of the bead column and nodes per slice |
| `side_wall_X0` | `0.000635` | side wall (placeholder: 0.2 mm PEEK), **CHECK** |
| `extra_before_X0`, `extra_after_X0` | `0`, `0` | material outside the bath, **CHECK** |
| `radiator_b` | `"per_material"` | see above |

Fix **B55** (`fixes.enable = ["B55"]` or `--fix=B55`) uses the target nucleus mass (d for
ND3) instead of the proton mass for the elastic limits of the external RC. For NH3 it changes
nothing. For ND3 it is not validated yet, with the 2012 deuteron model above the proton
elastic peak. It is not included in `"all"`.

The output columns `t_before_X0`, `t_after_X0` of an RGC run are the **weighted** means of the
thicknesses passed to the external RC. With `per_material` these are the equivalent
thicknesses Σ bᵢtᵢ / b(7).

Each RGC run prints its target summary first: layers, R_eff, bead fraction, whole-bath
thickness and number of vertex nodes.

## Build and validate on the ifarm

```sh
cd RCSLACPOL-main/cpp
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
cd build && ctest --output-on-failure          # legacy regression + rgc_radiator
```

1. **Legacy regression unchanged.** All `regression_*` tests must pass with the existing
   references.
2. **Radiators against the Python chain.** `rgc_radiator` runs the self-checks and reports
   *skipped* until the reference table exists. To make the table (numpy, scipy, pandas,
   matplotlib, as `AuxTarget_RadModel_v2.py`):

   ```sh
   python3 ../tests/rgc/make_rgc_reference.py --df-calc /path/to/rgc-inclusive-data-analysis/DF_Calc
   ctest -R rgc_radiator --output-on-failure
   ```

   This compares node positions, lengths, vz, a(vz), R_eff and the b-weighted radiators at the
   same nodes, for NH3/ND3, PF 0.55 and 0.65, all periods, and θ = 7-40°. The radiators must
   agree to 1e-6.
3. **NH3 run.** Run `rcslacpol_cpp ../examples/08_rgc/rgc_nh3_summer22.toml`.
4. **ND3 smoke test.** Run `rcslacpol_cpp ../examples/08_rgc/rgc_nd3_resonance_smoke.toml`.
5. **Promote to regression cases.** Once 3 and 4 look right, copy the two run files into
   `tests/regression/`, and their `results.txt` into `tests/regression/reference/<case>.txt`.

## Not in Phase 1

These come in the later phases of the plan:

- the RG-C structure-function model (Phase 2: ND3 in DIS);
- the ND3 QE tail (B30) and the external elastic-peak check (Phase 3);
- the factorized engine (Phase 4);
- resolution and bin folding (Phase 5);
- the unpolarized species and auxiliary targets (Phase 6);
- nuclear effects (Phase 7).
