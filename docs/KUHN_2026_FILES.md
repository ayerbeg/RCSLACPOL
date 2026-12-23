# Files received from S. Kuhn (December 2026): analysis

Received: `newSFs.f` ("1/19/2026"), `sigma.f` (3/6/24), `sek_2021.f` (7/9/21),
`disa1p_2021.dat`, `disa1p_err_2021.dat`, `f1f221redux.f` (6/25/21), `eqrad.f`.
Originals (read-only, with MD5 sums): `kuhn_2026/`. Working build until 2026-12-23:
`work/fortran_2021/` (2012 package + 2021 `newSFs.f` + `f1f221redux.f` + `sek_2021.f`, see
"Changes made"). Since 2026-12-23 the 2021 code is part of `fortran/` and the default
everywhere (section 14).

## 1. What the files are

| file | content | needed by RCSLACPOL? |
|---|---|---|
| newSFs.f | **byte-identical** (MD5 5789b227…) to the 2021 newSFs.f already received in December 2026 (`farm_copy/newSFs.f`) | yes (the 2021 model layer) |
| f1f221redux.f | `SF21`, `RESCSP21`, `RESCSN21`, `RESMODP21`, `RESMODN21`: the 2021 Christy et al. fit (SFChoice 23–25) | yes, resolves `SF21` |
| sek_2021.f + disa1p_2021.dat, disa1p_err_2021.dat | `SEK_2021`: 2021 DIS A1 fit (Pushpa), **proton only**, with error matrix (IA1 = 7–9) | yes, resolves `SEK_2021` |
| sigma.f | `PROGRAM Sigma`: stand-alone program tabulating model cross sections | no (a test program) |
| eqrad.f | `eqrad_new`: elastic radiative tail by the equivalent-radiator method (Mo–Tsai A.3, A.16), stand-alone | no (not called anywhere) |

With these files the 2021 version links except for **`F1F2IN07` and `F1F2QE07`** (the 2007
Bosted–Christy fit), which are called only for **SFChoice = 10**.

## 2. What the 2021 newSFs.f changes relative to the 2012 file used by RCSLACPOL

Routine by routine (code lines, comments ignored):

* unchanged: ELASnew, FFDnew, FFHE3new, G1G2DIS, G2TW3new, NewFORM, PAULI_SUPPnew, Q_E_VANORDENnew
* **new routines**: RESCSP, RESCSN, RESMODP, RESMODN, DISP, F2ALLM (the 2014 Christy–Kalantarians
  fit, SFChoice 20–22), R1990, DR1990. No name clashes with the 2012 files.
* **A1new**: new options IA1 = 7, 8, 9 → `sek_2021` (central, +error, −error); W² computed for all
  options, with a "real photon" kludge W² = X for X < 1e-6.
* **G1G2new**: (a) data tables opened on units 7–10 → **defect B19**; (b) **fixes defect B02**
  (`A2nRESnew` now scaled, `A2pRESnew` no longer scaled twice).
* **F1F2new**:
  1. new codes 10 (2007 fit), 20–22 (2014 fit, blended with the 2009 fit at low Q²), 23–25 (2021 fit);
     codes ≥ 20 only for p and n (return without setting F1, F2 for other targets);
  2. **resonance/DIS transition moved for all codes**: resonance fit for Q² < 12, W² < 10
     (was 10, 9); DIS fit above Q² > 8 (was 4) or W² > 6; blending weight with the same limits.
     Codes 23–25: 16/32/16/32;
  3. codes 17–19: cosine blend between the "dr" and the standard 2009 fit for 2.1 < W < 2.414 GeV;
  4. Q² cut-off 1e4 → 2e4 GeV²;
  5. table `resaR_fit_final.dat` opened on unit 7 (was 77) → part of B19.
* **INELnew**: the RCSLACPOL-specific deuteron hook of 2012 (TARG = 'D' → `DSFs`, the Fermi
  smearing of Yoni.f) is **removed**; the deuteron goes to F1F2new/G1G2new directly. The file's
  header says it is meant "to be used in conjunction with models.f", i.e. it comes from the
  general model library, not from the RCSLACPOL copy.

## 3. Results (Fortran 2021 working build vs. the 2012 reference outputs, quick set)

* eg1b_nh3, shipped: identical. eg1a_1, eg1b_2, eg1b_3: one printed number changes in its last digit.
* proton cases (E143, E155, E80): unpolarized cross sections change by 0.2–1.7 %, printed
  asymmetries and RC factors by up to a few units in their last digit — from the moved
  resonance/DIS transition (item 2.2).
* **deuteron (nd3_short): broken** — polarized Born cross section 0, then NaN. Cause: the removed
  deuteron hook. Restoring the 2012 hook in INELnew (test only) gives output **byte-identical**
  to the 2012 reference for this case.
* new options run (E155 NH3 case): IA1 = 7 vs 4 changes polarized cross sections by up to 18 %;
  SFChoice = 23 vs 11 changes cross sections by up to 2.6 %; IA1 = 8 vs 7 by up to 2.8 %.
* **new inconsistency**: with the new limits the 2009 resonance fit is used up to Q² = 12, but its
  deuteron part (`RESMODD`, F1F209.f:955–960) is valid only for Q² ≤ 11: there it prints
  "error, q2 or w2 out of range" and returns 0. For 11 < Q² < 12 up to 25 % of the
  structure function of the deuteron, the neutron and nuclei is then set to zero (2959 messages in the E155 NH3
  case; 1 with the 2012 code).

## 4. Open questions for S. Kuhn

1. **F1F2IN07 / F1F2QE07** (SFChoice = 10): source needed, or should code 10 be dropped?
2. **Neutron 2021 A1 fit**: `sek_2021` returns without setting A1 for n, d, ³He ("Awaiting new fit
   by Pushpa"); the files `disa1n21_fit_param.dat`, `disa1n21_fit_error.dat` are referenced
   (commented out). Is there a neutron fit?
3. **Deuteron in INELnew**: should RCSLACPOL keep the 2012 hook (deuteron through DSFs/Yoni
   Fermi smearing)? Without it deuteron targets give 0/NaN.
4. **Transition limits vs. RESMODD** (Q² ≤ 11): intended? Extend RESMODD, or cap the resonance
   region at Q² = 11 for A > 1 / neutron?

## 5. Changes made in the working copy (work/fortran_2021)

* **B19 fixed**: newSFs.f opens its tables through `OPENDATA` on units 77–80 (as the 2012 original
  did); sek_2021.f through `OPENDATA` (data path of the package). No other change to the received code.
* ~~`stubs_2021.f`: `F1F2IN07`, `F1F2QE07` stop the program with a message (only SFChoice = 10).~~
  Replaced on 2026-12-22 by the real `F1F207.f` (section 6); the stub file was moved to the scratchpad.
* the 2021 data files copied into the package data folder.


## 6. Second batch (Drive subfolder `Re__RCSLACPOL`, 2026-12-22) and Kuhn's answers

Stored read-only in `kuhn_2026/Re__RCSLACPOL/` (md5 in `kuhn_2026/files_Re__RCSLACPOL.md5`).

| File | Status |
|---|---|
| `F1F207.f` | **new**: `F1F2IN07`, `F1F2QE07` + helpers (`pind07`, `resd07`, `resder07`, `resmodd07`, `mec07`, `fitemc07`). Also defines `christy507` and `RESMOD507`: **code-identical** to those in `F1F209.f` (checked by diff), removed from the working copy to avoid duplicate symbols. Writes `nhd.tbl1/2` (LaTeX tables of the paper) on unit 9 at its first call, exactly as `f1f209_dr.f` already does; no new input file. |
| `F1F207D2emat.dat` | identical to the file already in the package (used only by `resder07`, never called) |
| `disa1n_fit_param.dat`, `disa1n_fit_error.dat` | **new**: complete neutron A1 fit for `sek_me`, 7 parameters / 7x7 matrix. This is the file missing in the archive (**defect B21**). Sanity: A1n ≈ −0.09…−0.12 at x = 0.05–0.2, zero crossing near x ≈ 0.35, ≈ +0.37 at x = 0.7, weak Q² dependence (Q² = 1–10). Note p4 = 58467, p5 = 22731, p7 = −5.7e−6: B·sin(π ξ^p7) is a near-cancellation (large × tiny); harmless numerically in double precision but worth a word from the authors. |
| `disa1p_fit_param.dat`, `disa1p_fit_error.dat` | identical to the archived 2012 files |
| `disa1p_2021.dat`, `disa1p_err_2021.dat` | identical to the first batch |

**Answers (S. Kuhn, via the user):**
1. F1F207: the two files above are all there is; if they do not work, drop code 10. → **They work** (section 7).
2. No 2021 neutron A1 fit exists. The old `disa1n` files are now supplied (B21). → IA1 = 7–9 stays proton-only.
3. Deuteron: he wants **both** options. See section 8 for the terminology issue.
4. The intent was "beyond Q² = 11 replace the resonances by DIS everywhere"; not 0 or 75 %. He asks for a snippet showing where it happens, to propose a fix. → section 9.

## 7. Model code 10 (F1F2IN07) now works

Working copy: `src/F1F207.f` (received file minus the two duplicate routines); `stubs_2021.f` retired.
Executable relinked; library rebuilt from scratch (`ar rcs` had kept the stale stub member).
* e155_nh3 with SFChoice 11: byte-identical to the run before F1F207 was linked.
* SFChoice 10 vs 11, e155_nh3 (proton): identical (0/44, 0/71 numbers differ) — expected: for the proton both call the same `christy507`.
* Routine level, F1F2IN07 vs F1F2IN09 at 9 (Q², W²) points each: **identical for p, n, d**; for ³He the inelastic F2 is 3–7 % lower with 07, the quasi-elastic F2 (Q² = 1, W² = 0.9) 6 % higher. Code 10 matters only for A > 2.

## 8. Deuteron: the two options

The 2012 `INELnew` hook sends target 'D' to `DSFs`, which calls `Yoni` (smearing of proton and neutron
separately with the Melnitchouk–Kahn functions; polarized g1, g2 included). **That hook *is* the "DSFs/Yoni" option.**
The 2021 file removes it: 'D' then goes to `F1F2new('D')` (Christy–Bosted's own deuteron fit, `resd`/`pind`) and `G1G2new('D')` (0.925 × F1-weighted average of the nucleon asymmetries).
That second path is the one that gives 0, then NaN, in nd3_short (cause not yet traced). So "both options" = (a) DSFs/Yoni [2012, works], (b) direct F1F2new/G1G2new [2021, needs a fix]. Kuhn's wording ("RCSLACPOL-internal hook AND DSFs/Yoni") may have the labels the other way round: to be confirmed with him.

## 9. Q² > 11: where and how much (snippet for S. Kuhn)

`F1F209.f`, RESMODD (lines 955–960) refuses Q² > 11 and returns 0:
```fortran
      sig = 0.
      if(w2.lt.1.07327**2 .or. w2.gt.25 .or.
     >  q2.lt.0.0 .or. q2.gt.11.0) then
        write(6,'(1x,''error, q2 or w2 out of range'',2f8.3)') w2,q2
        return
      endif
```
It is called from `F1F2IN09` (lines 188–261) for every target except the free proton:
```fortran
      IF(IA .lt. 2 .and. wsq.gt.1.155) THEN
        call CHRISTY507(Wsq,Qsq,F1p,Rc,sigt,sigl)
        if(Z .lt. 0.5) then                       ! neutron
          call resmodd(wsq,qsq,xvald0,F1d)
          F1p = F1d * 2.0 - F1p                   ! -> -F1p when F1d = 0
        endif
      ...
      if(IA .eq. 2) then                          ! deuteron
        call pind(Wsq, Qsq, F1c, Rc, sigt, sigl)
        call resd(qsq, wsq, xvald0, F1d)          ! smeared resmodd -> 0
      ...
      IF(IA.gt.2) then                            ! nuclei: resmodd at each smeared W2
```
2021 `newSFs.f`, F1F2new (lines 490–504, 725–731): for SFChoice ≤ 22 the resonance branch is used for Q² < q2hi = 12 and blended with DIS with weight cos²(FRAC·π/2), FRAC = (Q² − 8)/4 (+ W² term).
F1F2IN09 at W² = 4 GeV² (Fortran, 2021 working library):

| target | Q² = 10.9 | 11.1 | 11.9 | resonance weight in F1F2new (10.9 / 11.1 / 11.9) |
|---|---|---|---|---|
| p  F2 | 0.01800 | 0.01721 | 0.01448 | 0.175 / 0.120 / 0.002 |
| n  F2 | 0.01095 | **−0.01721** | **−0.01448** | |
| d  F2 | 0.02929 | **6e−76** | **4e−76** | |
| ³He F2 | 0.04621 | 0.01670 | 0.01415 | |

Correction of my earlier statement ("up to 25 %"): the resonance part carries at most cos²(3π/8) = **14.6 %** of the result between Q² = 11 and 12, so the deuteron loses up to ~15 %; but the **neutron is worse** — its resonance part flips sign (−F2p instead of +F2n), an error of order 30 % of F2n at Q² ≈ 11. ³He loses ~2/3 of the resonance part (≲10 %). The proton is unaffected.
Possible fixes (his choice): (i) q2hi = 11 for SFChoice ≤ 22 (simplest; the blend then ends where RESMODD ends); (ii) keep 12 for the proton only; (iii) in F1F2IN09 fall back to the DIS model instead of returning 0.

## 10. Translation status (2021 layer)

C++ written and compiling: R1990/DR1990 (r1998 module), ALLM97 F2 (allm07 module), `christy_kalantarians14` (RESCSP, RESMODP, RESCSN, RESMODN, DISP), `christy21` (SF21, RESCSP21/N21, RESMODP21/N21).
Quick oracle check vs the 2021 Fortran library (Q² 0.02–30, W² 1.1–32): max relative differences RESCSP 2.5e−6, RESCSN 1.2e−6, DISP 5.6e−7, ALLM97 6.5e−7, R1990 1.4e−7, SF21 1.9e−5 — consistent with the REAL*4-literal convention, to be documented in the validation step.
Still to do: StructureFunctions2021 (F1F2new 2021, A1new/sek_2021, B02, deuteron options), F1F207 port (code 10), config/IO, Python mirror, docs.

## 11. Kuhn's decisions (2026-12-22) and what was done

Kuhn: "let's try to get something that WORKS ... if RCSLACPOL works fine with the DSFs/Yoni route,
just disable the path that doesn't work" and "a quick fix for F1F209 above Q² = 11, we barely use
anything below SFChoice = 20".

* **Deuteron (B56)**: 2012 hook restored in `INELnew` of work/fortran_2021 (`'D'` → DSFs/Yoni);
  the direct `F1F2new/G1G2new('D')` path is disabled there. nd3_short: byte-identical to 2012.
* **Q² > 11 (B55)**: Kuhn suggested "return 0 for all calls to F1F209 above Q² = 11". Taken
  literally, that keeps the cos² resonance weight and multiplies it by 0, i.e. it lowers every target,
  the proton included, by up to 14.6 % between Q² = 11 and 12 (his own "we don't want only 75 %").
  Implemented instead with the same intent (resonances replaced by DIS above 11), one line in F1F2new:
  `IF(SFChoice.LE.19 .AND. Q2.GE.11.0D0) DORES = .FALSE.` → F1F2IN09/07 are never called above
  Q² = 11, and the result is the pure DIS model (weight 1). Below Q² = 11 nothing changes.
  Step at Q² = 11, W² = 4 (F2, 10.999 → 11.000): p +0.4 %; n −3.7 % (SFChoice 11), −5.4 % (18);
  ³He −0.2 % (11), −0.8 % (18). Codes 20–25 are unchanged.
* Regression (quick set vs. the previous 2021 run): only e155_1_tran (3/71 numbers, ≤ 5e-5 rel.),
  e155_1_oldext (2/71, last printed digit of −0.027) and e155_nh3_high (1/15, 3e-7) change; nd3_short
  now equals the 2012 reference.
* Consequence for the translation: no second deuteron option is needed; the 2021 configuration
  keeps the 2012 deuteron hook, and the Q² ≥ 11 guard is part of the 2021 F1F2new.

## 12. C++ 2021 layer (2026-12-22)

`StructureFunctions2021` (cpp/include/rcslacpol/models/sf2021.hpp) = the 2012 set + the 2021 F1F2new
(codes 10–25, incl. F1F207 port), A1new/sek_2021 (IA1 7–9), B02 fixed, 2012 deuteron hook, B55 guard
(selectable: `models.old_fits_above_Q2_11 = dis_only | unprotected`; further variants, e.g. Kuhn's
"return 0", can be added there). Selected by `models.model_set = "2021"` or `--model-set=2021`;
default remains 2012. Agreement with work/fortran_2021: routine level ≤ 1e-5 (d ≤ 4e-4), full program
10/15 quick cases byte-identical, the rest last digit. Python mirror and physics validation pending.

## 13. Python 2021 layer (2026-12-22)

`python/rcslacpol/models/sf2021.py` (`StructureFunctions2021`) mirrors the C++ class line by line,
with new modules `christy_kalantarians14.py`, `christy21.py` (+ `*_tables.py` generated from the C++
.inc files), F1F2IN07/QE07 in `christy_bosted09.py`, `r1990`/`dr1990` in `r1998.py` and `allm97_F2`
in `allm07.py`. Configuration identical to the C++ (`models.model_set`, `models.old_fits_above_Q2_11`,
`unpolarized = CB07 | CK14 | Christy21`, `dis_A1 = sek_2021`, legacy SFchoice 10/20–25 and IA1 7–9
switch to the 2021 set; `--model-set=2021` on the command line).
Python vs C++ (F1F2new codes 10–25 × p/n/d/³He, 39 834 values incl. A1new IA1 4–9):
max relative difference 1.1e-13 (rounding only), so the Python inherits the C++ agreement with the
Fortran oracle. End-to-end comparison with the Fortran 2021 runs: see LOG.md.

## 14. Integration into fortran/ and 2021 default (2026-12-23)

User decision: "2021 default everywhere now", no separate Fortran folder.

* `fortran/`: `src/newSFs_2012.f` (the 2012 `newSFs.f`, renamed), `src/newSFs.f` (2021 with the
  `pkg:` fixes of B19, B55, B56), `src/F1F207.f` (without the duplicate `christy507`, `RESMOD507`),
  `src/f1f221redux.f`, `src/sek_2021.f`; data `disa1p_2021.dat`, `disa1p_err_2021.dat` and Kuhn's
  complete `disa1n_fit_*.dat`. `make` builds the 2021 program in `build/`, `make MODELS=2012` the 2012
  one in `build-2012/`. Tests: `tests/reference/` (2021 outputs, all 24 cases, 2026-12-23) and
  `tests/reference_2012/` (original 2012 outputs). Both builds pass their quick sets.
* C++/Python: `models.model_set` defaults to `"2021"`; `--model-set=2012` or `model_set = "2012"`
  gives the 2012 set. Version 0.3. The 11 older TOML regression cases are pinned to 2012; four new
  `*_2021` cases. Python legacy runner: `--models 2021|2012`, references `legacy_reference/` (2021
  Fortran) and `legacy_reference_2012/`.
* Oracle tests rebuilt from `fortran/` (C++ `ORACLE_LIB`=build-2012, `ORACLE_LIB_2021`=build;
  Python `liboracle.so`, `liboracle2021.so`): C++ 6/6, Python 19/19 pass.
* 2021 vs 2012 on the 24 Fortran control files (`test.top`): EG1 resonance and deuteron cases
  identical or ≤ 4e-5; elastic/q.e. tails identical; SLAC cases: unpolarized inelastic tail ≤ 2.9 %,
  radiated cross sections ≤ 0.9 % (unpol.) / 1.75 % (pol.); Born changes only in e154_he3 (1.5 %,
  2.7 %); ³He polarized inelastic tail (small, sign-changing) up to 45 %. Physics review with Kuhn
  still open.
* B18 and B52 are also present in the 2021 `newSFs.f` (checked).
