# RCSLACPOL

Radiative corrections for inclusive scattering of polarized electrons on polarized targets
(NH₃, ND₃, ⁶LiD, ³He), from the quasi-elastic peak through the resonance region to
deep-inelastic scattering. For every kinematic point the program gives the Born, internally
radiated and fully radiated cross sections and asymmetries, the elastic, quasi-elastic and
inelastic radiative tails, and the two corrections applied to a measured asymmetry: the
radiative dilution `f_rc` and the additive correction `A_rc`.

- Internal corrections: Kukhto and Shumeiko, exact or in the peaking approximation.
- External corrections: Mo and Tsai, for the target geometries of SLAC E142, E143, E154 and
  E155 and Jefferson Lab CLAS EG1, or for radiator thicknesses given by the user.

RCSLACPOL is the radiative-correction code of the SLAC polarized-DIS program and of CLAS
EG1. This repository holds its Fortran program (the 2012 version, and S. Kuhn's 2021 update
of its structure-function models, the default) and two independent translations, in C++
and in Python. Both translations were validated against the Fortran.

## Contents

| Folder | What you will find |
|---|---|
| `fortran/` | The Fortran program, packaged to build with a current gfortran: `make` builds it with the 2021 structure-function models (S. Kuhn, with three agreed fixes), `make MODELS=2012` the 2012 program, whose physics code is unchanged (outputs byte-identical to the original on 24 test cases; only data paths and a few input/output bugs were fixed). `make test` for either. Short manual in `doc/`. |
| `cpp/` | C++17 translation (CMake, optional ROOT). TOML run files; table, CSV and ROOT outputs and plots; pluggable structure-function models; selectable fixes of the defects found in the original. |
| `python/` | Pure-Python translation (NumPy), with the same structure, run files, outputs and numbers as the C++. About 13–25 times slower than the C++. |
| `docs/BUGS.md` | Catalogue of the defects found in the original code (B01–B56) and how each is treated. |

`cpp/` and `python/` each contain four PDF manuals in `docs/manuals/`:
- **User manual:** installation, input, output, examples, RC systematics.
- **Physics manual:** the formalism and the models as the code implements them: what the correction has to handle, each model with its data, range of validity and use, and the size of the correction for proton, deuteron and ³He targets.
- **Developer manual:** code structure; adding models and targets.
- **Translation guide:** how the translation was done, its validation, and the defects in detail.

Every folder has its own README with a quick start.

## Credits

- **Original program:** L. M. Stuart (SLAC, E143). Extended by D. Reyna, S. E. Kuhn,
  F. R. Wesselmann and K. A. Griffioen for E154, E155, E155x and the Jefferson Lab EG1
  experiments; the history is in `fortran/README.original`.
- **Physics:**
  - T. V. Kukhto and N. M. Shumeiko, Nucl. Phys. B219 (1983) 412;
  - L. W. Mo and Y. S. Tsai, Rev. Mod. Phys. 41 (1969) 205;
  - Y. S. Tsai, SLAC-PUB-848 (1971).
- **Models:**
  - M. E. Christy and P. E. Bosted, Phys. Rev. C 81 (2010) 055213;
  - ALLM: Abramowicz et al., Phys. Lett. B 269 (1991) 465; Gabbert and De Nardo, arXiv:0708.3196 (2007);
  - R1998: E143, Phys. Lett. B 452 (1999) 194.

  The complete list of references is in the manuals.
- **Packaging, translations, validation and manuals (2026):** Carlos Ayerbe Gayoso
  (gayoso@jlab.org), with Claude (Anthropic).
- **Third-party:** `cpp/third_party/` contains toml++ (M. Gillard, MIT licence).

The original code was distributed without a licence statement, and none is added here.
Please cite the original authors and the papers above when you use the program.
