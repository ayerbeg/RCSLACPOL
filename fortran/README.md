# RCSLACPOL — Fortran program (2021 and 2012 model sets), packaged

RCSLACPOL computes radiative corrections for inclusive polarized (and unpolarized) electron
scattering on polarized targets (NH3, ND3, LiD, 3He, neutron), in the resonance and
deep-inelastic regions. It writes the Born, internally radiated and fully radiated cross
sections and asymmetries. From these it derives the additive correction to the asymmetry
and the dilution factor `f_rc` from the radiative tails.

The program was written at SLAC by L. M. Stuart (E143), then extended by D. Reyna,
S. E. Kuhn, F. R. Wesselmann and K. A. Griffioen (E155, E155x, JLab EG1); see
`README.original`. This folder contains the version of 2012 and S. E. Kuhn's update of its
structure-function code (`newSFs.f` of 1/19/2026, received in December 2026, with three new
files). It is packaged here so that it builds and runs anywhere with a current gfortran.
Two programs can be built from it:
- **2021 model set (the default build):** the 2012 program with the 2021 `newSFs.f`, with
  three corrections agreed with S. E. Kuhn (B19, B55, B56; change 8 below);
- **2012 model set** (`make MODELS=2012`): the 2012 program. **Its physics code is unchanged:**
  1. it gives output files byte-identical to the original on 24 test cases;
  2. the only changes are where the data tables are found, three output bugs and one argument
     of the wrong precision (listed below).

**Full documentation: `doc/rcslacpol_fortran.pdf`** (this file is its short version).

A C++ translation of this program exists. Its *Translation guide* (chapter 8) is the
complete catalogue of the defects of this code. The identifiers `Bnn` used below refer to
that catalogue.

## Contents

| Folder / file | Content |
|---|---|
| `src/` | the 22 Fortran files and 5 include files of the 2012 program (its `newSFs.f` as `newSFs_2012.f`); the 2021 `newSFs.f` and its new files `F1F207.f`, `f1f221redux.f`, `sek_2021.f`; `datafile.f` and `stubs.f` (new, see below) |
| `data/` | the 22 data tables the program can read (structure-function fits, resonance asymmetries, deuteron smearing tables) |
| `examples/` | control files and a kinematics file to start from |
| `tests/` | test cases, reference outputs of both builds and the script that compares them |
| `doc/` | the documentation (PDF) and its LaTeX source |
| `Makefile` | build |
| `README.original` | the README of the original distribution (2000) |

## Build

Requirements: gfortran and make (tested with GNU Fortran 16.2.1 on Fedora 44).

```
make                 # builds build/rcslacpol (2021 model set)
make test            # quick tests, about 3 minutes
make MODELS=2012     # builds build-2012/rcslacpol (2012 model set)
make test MODELS=2012
```

The compiler options are those of the original build:
`-ffixed-line-length-none -fno-automatic -std=legacy -O2 -funroll-loops`.
Do not remove `-fno-automatic`: the code relies on local variables keeping their values
between calls. The compiler prints a few warnings (argument rank mismatch, unused labels)
about the original code; they are expected.

The location of `data/` is compiled into the program (see "Data tables"). If you move the
folder, rebuild or set `RCSLACPOL_DATA`. To compile another data folder in:
`make DATADIR=/path/to/tables`.

## Run

```
mkdir myrun && cd myrun
cp ../examples/eg1b_nh3.file ../examples/kine.dat .
../build/rcslacpol eg1b_nh3.file          # add "high" after the file name for the brief format
```

The example computes 82 points of the EG1b NH3 resonance region in about 10 seconds.

**Control file.** The program reads its settings from the control file named on the command
line (default `rcslacpol.file`). Values are read **by line position**, starting in column 2;
the text after `!` is only a comment. The comment lines 14–22, 24–29 and 33 are skipped by
counting. Edit values in place. Never add or remove lines: every later value would be read
from the wrong line, without an error.

**Kinematics file.** Named on line 30 of the control file. It has two header lines, then one
line per point: E, E′ (GeV), θ (degrees), x_cut, in fixed columns of 10 characters (see
`examples/kine.dat`); with ARBI a fifth column gives the azimuth of the scattered electron
(degrees). At most 499 points per run (B45).

**Settings that matter.** The comments in the control files of the original distribution
describe older versions for several settings. The values that work are (both builds unless
noted):

| Line in the file | Setting | Values |
|---|---|---|
| 1, 2 | INTPEAKING, EXTPEAKING | T: peaking approximation; F: exact internal / full external integration (much slower) |
| 3 | TARG | NH3, ND3, LID, HE3, NEU |
| 4 | PFERMI | Fermi momentum (GeV), used only with IPAULI = 4 |
| 5 | POLTYPE | LONG, TRAN, ARBI (ARBI: target-spin angles on lines 43 and 44, degrees) |
| 6 | EXPERIMENT | target geometry: E80, E130, E142, E143_n, E154, E155_n, EG1A_n, EG1B_n (n = 1–4: vertex sampling); any other name computes nothing (B43) |
| 7 | IFFMOD | no effect (B04) |
| 8 | IPOL | g2 in DIS: 1 Wandzura–Wilczek, 4 g2 = 0, 5 A2 = 0, 6 A⊥ = 0 (6 is wrong: B03) |
| 9 | IPOLRES | no effect |
| 10 | IPAULI | quasi-elastic Pauli suppression: 1 Stein, 2 Tsai, 3 de Forest, 4 Van Orden, 5 none |
| 11 | IA1 | DIS A1 fit: 4 nominal, 5 +1σ, 6 −1σ; 2021 build also 7, 8, 9: the 2021 proton fit (nominal, +1σ, −1σ; neutron A1 = 0, so for proton targets only) (other values: A1 = 0, B07) |
| 12 | IEXTERNAL | 2 (nominal) or 1 (old external code) |
| 13 | AsymChoice | resonance A1, A2 tables: 11 nominal, 12–15 variations (values below 11: A = 0 without warning, B06) |
| 23 | SFchoice | F1, F2: Christy–Bosted 2009, 11–19; 2021 build also 10 (Christy–Bosted 2007), 20–22 (Christy–Kalantarians 2014) and 23–25 (Christy 2021), the last two for p and n only (other values: F1 = F2 = 0 without warning, B05) |
| 30–32 | file names | kinematics file, main output (`test.out`), cross-section output (`test.top`) |
| 34, 36, 37 | NMC, BODEK1, ERROR | no effect |
| 35 | NORES | T: no resonances (DIS extrapolated) |
| 38, 39 | TARGNEG, TARGPOS | radiator thicknesses × 0.95 / × 1.05 |
| 40 | DELTEST | external-correction soft cut 0.05 instead of 0.01 |
| 41 | ZTEST | Z = 1 in the external correction |
| 42 | MULTISOFT | multi-soft-photon correction |

`examples/eg1b_nh3.file` uses working values. `examples/rcslacpol.file` is the control
file of the original distribution: it uses old codes (SFchoice = 1, AsymChoice = 1, IA1 = 3),
so it computes only the elastic tail. It is kept for reference.

**Output files** (all in the working directory):
- the two files named in the control file:
  - `test.out`: asymmetries and corrections;
  - `test.top`: cross sections and tails, in nb/(sr GeV);
  - with `high`, only the brief file `test.out.high` is written;
- for deuteron targets, the smearing model also writes `Yoni.out`;
- the Christy–Bosted model writes `nhd.tbl1` and `nhd.tbl2` (diagnostics).

`test.top` and `Yoni.out` are opened as new files, so the program stops if they already
exist: use a new directory for each run, or delete them first.

## Data tables

The program looks for each table:
1. in the folder named by the environment variable `RCSLACPOL_DATA`, if it is set;
2. otherwise in the working directory, if the file is there (the original behaviour);
3. otherwise in the `data/` folder of this package (compiled in).

If a table is missing, the program stops with a message naming it.

**Neutron DIS A1 fit (B21, solved).** The original distribution had an incomplete neutron
fit (6 parameters where `sek_me.f` reads 7): every run reaching W ≳ 2 GeV stopped with "End
of file". `disa1n_fit_param.dat` and `disa1n_fit_error.dat` in `data/` are now the complete
7-parameter fit supplied by S. E. Kuhn in December 2026. The tests still use the padded copy
of `tests/data/` (not physics data, `tests/data/README.md`), so that their references are
those of the original code.

## Changes from the original distribution

Every changed line ends with a comment `! pkg: ...` (`grep -n "pkg:" src/*.f` lists them).
Line numbers are unchanged, except in `Yoni.f` lines 38–53 (one line moved, change 3). All other lines are identical to the 2012
distribution.

1. **Data-table location.** The 21 `OPEN` statements that read data tables became
   `CALL OPENDATA(unit,'name')`, on the same line. The new subroutine `OPENDATA`
   (`src/datafile.f`) searches the table as described above and opens it with
   `STATUS='OLD'`. Lines changed:
   - `newSFs_2012.f` (the 2012 `newSFs.f`) 386, 823–826;
   - `sek_me.f` 50, 55, 62, 67;
   - `F1F209.f` 897;
   - `f1f209_dr.f` 993;
   - `f2allm.f` 93–94;
   - `Yoni.f` 44–51.

   Before, `F2ALLM07.inp1/2` and `F1F207D2emat.dat` were opened without a status: a missing
   file was created empty and the read failed later.
2. **B24, deuteron runs lost their results.** At its first call, the deuteron smearing
   closed units 2, 3, 4, 5, 7, 8, 9 and 10 instead of its own units 62–70. Unit 10 is the main
   output file and unit 5 the standard input. The result lines of every ND3 or LiD run
   therefore went to a stray file `fort.10`, and `test.out` kept only its header.
   - Now it closes units 62–65, 67–69 and 70 (`Yoni.f` 130–136, 191).
   - `test.out` now contains what the original wrote into `test.out` + `fort.10`.
3. **Stray `fort.66`.** `Yoni.f` wrote its first line to unit 66 before opening `Yoni.out`
   on that unit. The write now follows the `OPEN` (line 52), as in the 2021 version of
   `Yoni.f` by the same authors.
4. **B14, stray `fort.10` in `high` mode.** The date header was written to unit 10, which
   is not open in that mode (`rcslacpol.f` 208–209). The two lines are now comments; the
   brief output file is unchanged.
5. **B20, argument of the wrong precision (E155 target).** `inte155.f` passed the
   single-precision constant `0.` for the double-precision angle `PHIA` of `RLE155`, which
   then read 4 undefined bytes. The executable of the original distribution read garbage
   (5×10^58 rad), and its E155 radiated cross sections were off by up to 10 %; the gfortran-16
   build of the original sources happens to read 0, the intended value. Now `0.D0`
   (`inte155.f` 107, 119, 153), so every build reads 0. The outputs of all test cases are
   unchanged.
6. **New files.**
   - `src/datafile.f` (`OPENDATA`);
   - `src/stubs.f`: empty `DATE` and `CLOCK_`, which `rcslacpol.f` declares but never calls;
     they used to come from a system library;
   - `Makefile`, `tests/`, `examples/`, `doc/`, this file.
   - `data/disa1p_2021.dat`, `data/disa1p_err_2021.dat` (2021 proton A1 fit) and the complete
     neutron A1 fit (B21), from S. E. Kuhn (December 2026).
7. **Files left out.** Never called by the 2012 program:
   - model files: older models and fits, and their data tables (`models.f`,
     `Asym_gen.f`, `christy.f`, `F1F2IN06.f`, `H2HallC.f`, `h2model_thia.f`, `i_d2_model.f`,
     `resmod.f`, `RRicco.f`, `frw_fit.f`, `sek_fit.f`, `sek_nce.f`, `dynamic_model.f`);
   - old versions: `sigmar.f`, `externnewSEK.f`, `DSFs_old.f`, `Yoni_old.f`;
   - `plotrad.f`, `rcslacint.f`, `radlentest.f`;
   - scripts and files of the original machines, and the 2011 `test.out`/`test.top`, which
     an older state of the code produced.

   The program links and runs without them. They remain in the original distribution
   (`rcslacpol.tar`).
8. **The 2021 files** (2021 build only; originals from S. E. Kuhn, December 2026). The
   Makefile selects the file set: the 2021 build compiles `newSFs.f`, `F1F207.f`,
   `f1f221redux.f`, `sek_2021.f` and leaves out `newSFs_2012.f`; the 2012 build does the
   opposite. Changes, each marked `pkg:`:
   - `newSFs.f` 436, 995–998: tables opened through `OPENDATA` on units 77–80, as in 2012.
     The received file used units 7–10, and unit 10 is the main output file (**B19**).
   - `newSFs.f` 504–508: the 2007/2009 deuteron resonance fits return zero above
     Q² = 11 GeV², inside the resonance region of the 2021 code (Q² < 12); for SFchoice ≤ 19
     the DIS model alone is used there (**B55**, fix proposed by S. E. Kuhn).
   - `newSFs.f` 1283, 1312–1313: the deuteron goes through `DSFs`/`Yoni` again, as in 2012.
     The 2021 `INELnew` had dropped this hook and gave NaN cross sections (**B56**).
   - `F1F207.f`: `christy507` and `RESMOD507` removed (754, 756), code-identical duplicates
     of the routines in `F1F209.f` that stop the link.
   - `sek_2021.f` 53, 58: tables opened through `OPENDATA`.
   - `f1f221redux.f`: unchanged.

   All other files are shared by the two builds.

## Tests

```
make test                # 15 cases, about 3 minutes (2021 build)
make test-all            # 24 cases, about 1.5 hours (one ND3 case alone takes 43 minutes)
make test MODELS=2012    # the same for the 2012 build (also test-all)
tests/run_tests.sh e143_1 nd3_short      # chosen cases (RCSLACPOL_MODELS=2012 for the 2012 build)
```

Each case:
1. runs in a new folder `tests/runs/<date-time>-<model set>/<case>`;
2. has its `test.out`, `test.top` (or `test.out.high`) compared byte by byte with
   `tests/reference/` (2021 build) or `tests/reference_2012/` (2012 build);
3. is also checked for stray `fort.*` files.

The 2012 references are outputs of the original 2012 code built with the original options.
For the deuteron cases, the original's `fort.10` is appended to `test.out` (change 2). The
2021 references are outputs of the 2021 build of this package (2026-12-23), for which no
independent original exists; they guard against unintended changes. The cases cover:
- all target geometries;
- vertex-sampling modes;
- LONG, TRAN and ARBI polarization;
- the old and new external codes, and the exact internal and full external integration;
- NH3, ND3 and 3He;
- the systematic switches (TARGPOS, ZTEST, MULTISOFT);
- x_cut = 1;
- the `high` format.

Result of the 2026-12-12 build (gfortran 16.2.1): all 24 cases identical, no stray files.
After change 5 the 15 quick cases and the long E155, E154 and E142 cases (every E155 case
among them) were run again: all identical.
The routines of `make lib` were also compared, routine by routine on grids of kinematics,
through the comparison tests of the C++ version (about 1.3 million values): every
printed result is the same as with the original build.
After the 2021 integration (2026-12-23) the 2012 build still gives the 15 quick cases
identical to `tests/reference_2012/`.

The 2021 references are the outputs of the 2021 build of 2026-12-23 (all 24 cases; the 15
quick ones byte-identical to an earlier independent run). Against the 2012 build: EG1
resonance and deuteron cases identical or within 4e-5; elastic and quasi-elastic tails
identical; radiated cross sections of the SLAC cases within 0.9 % (unpolarized) and 1.75 %
(polarized), mainly through the wider resonance region of the 2021 code (details in
`doc/`).

## Known problems that were not changed

These affect the physics, so they were left as they are (details in the Translation guide).
They were found in the 2012 code and are present in both builds (B18 and B52 are in
`newSFs.f`; the 2021 version contains the same code, `newSFs.f` 1210–1211 and the ³He block
of `ELASnew`):
- **B18:** ³He asymmetries in the resonance region drop the neutron.
- **B38:** EG1 radiators are evaluated at exit angle 0.
- **B32, B33:** errors in the full external integration.
- **B44:** E154 angle windows do not match E154.
- **B52:** wrong sign of the proton in the ³He quasi-elastic spin structure.
- **B12:** `ARC` is printed as `-Infinity` below the pion threshold.
- **B15:** `FRC` of a point with x_cut ≥ 1 is that of the previous point.

## Calling the routines from other programs

`make lib` builds `build/librcslacpol_fortran.a` (`make MODELS=2012 lib`:
`build-2012/librcslacpol_fortran.a`), which contains every routine. In it, the
main program's entry point is renamed `rcslacpol_fortran_main`, so that another program
(for example a C++ test) can provide its own `main`. Link with `-lgfortran`.
