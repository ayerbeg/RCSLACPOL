# Examples

Complete, runnable examples. Run them from this directory (relative file names in a run
file are relative to the working directory), e.g.

    cd examples
    python -m rcslacpol quickstart.toml

(`python -m rcslacpol` needs the package on the Python path: `export PYTHONPATH=..` from
this directory, or install it, see `../README.md`.) The model tables are found
automatically (see `../rcslacpol/data/README.md`).

| # | Files | What it shows | Run time |
|---|---|---|---|
| 1 | `quickstart.toml` | proton (NH3) target, resonance region, EG1b radiators, grid in W; outputs table, csv, pdf | 2 min |
| 2 | `e143_nh3.toml`, `e143_kinematics.dat` | proton target in the DIS region (E143-like), kinematics read from a table | 1.5 min |
| 3 | `nd3_resonance.toml` | polarized deuteron (ND3): Fermi smearing, quasi-elastic peak and tail, Pauli suppression | 6 min |
| 4 | `he3_transverse.toml` | user-given radiator thicknesses, transversely polarized ³He | 11 min |
| 5 | `eg1b_nh3.ctl`, `kine.dat` | the original control-file input and its conversion to TOML | 30 s |
| 6 | `systematics_nominal.toml`, `run_systematics.py` | RC systematic error by model variation | 1 h (5 runs in parallel) |
| 7 | `custom_A1_model.py` | the program with a user-defined DIS A1 (model plug-in) | 2 min |

Run times were measured on one core of a desktop computer with other jobs running (example 6: eight runs in parallel).

## What the examples print

Every run prints one line per kinematic point:

    point   E   theta   x   Q2   delta_u   delta_p   f_rc   A_rc_add   time[s]

* `delta_u`, `delta_p`: total relative radiative correction of the unpolarized and of the
  polarized cross section, sigma_rad/sigma_Born - 1. `delta_p` can be large, or change
  sign, where the polarized Born cross section crosses zero.
* `f_rc`: radiative dilution, the fraction of the radiated unpolarized cross section that
  does not come from the elastic and quasi-elastic tails.
* `A_rc_add`: additive asymmetry correction A_Born - A_rad: add it to a measured
  asymmetry to obtain the Born asymmetry.

The complete results (39 columns, cross sections and every intermediate quantity) are in
`<output_dir>/results.txt`; `run_info.toml` records the full configuration. The User manual
explains every column.

## Notes

* **Example 1** writes `rc_plots.pdf` only if matplotlib is installed; otherwise remove
  `"pdf"` from `output_formats`.
* **Example 2** prints a warning about the neutron DIS A1 fit: the archived neutron fit is
  incomplete (`../rcslacpol/data/README.md`); it does not enter proton results.
* **Example 3** stays below W = 1.85 GeV on purpose: with the archived tables, higher-W
  deuteron points need the neutron DIS A1 fit and stop with an error.
* **Example 5** uses the line-oriented control file of the original Fortran program:

      python -m rcslacpol eg1b_nh3.ctl                 # writes test.out, test.top
      python -m rcslacpol --convert eg1b_nh3.ctl       # the equivalent TOML run file

  Each line of the control file is read by position, so lines must not be added or
  removed. The comments after `AsymChoice` and `SFchoice` are those of the original file
  and describe older model choices; in this version only the values 11-15 (AsymChoice)
  and 11-19 (SFchoice) are meaningful (User manual, "Legacy input").
* **Example 6**: `python run_systematics.py` (all cores; `--jobs N` to use fewer). Most of
  the time is spent in the variation with the exact internal RC.
* **Example 7**: `python custom_A1_model.py e143_nh3.toml --set run.output_dir=myA1_out`;
  see the comments in the file and the Developer manual.
