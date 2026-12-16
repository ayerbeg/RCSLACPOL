# Examples

Each directory holds a complete, runnable example. Run them from their own directory
(relative file names in a run file are relative to the working directory), e.g.

    cd examples/01_quickstart
    rcslacpol_cpp quickstart.toml

`rcslacpol_cpp` is the executable built in `build/` (or installed with `cmake --install`).
The model tables are found automatically (see `data/README.md`).

| Directory | What it shows | Run time |
|---|---|---|
| `01_quickstart` | proton (NH3) target, resonance region, EG1b radiators, grid in W; all output formats | 3 s |
| `02_proton_dis` | proton target in the DIS region (E143-like), kinematics read from a table | 6 s |
| `03_deuteron_resonance` | polarized deuteron (ND3): Fermi smearing, quasi-elastic peak and tail, Pauli suppression | 2 min |
| `04_fixed_radiator` | user-given radiator thicknesses, transversely polarized 3He | 1 min |
| `05_legacy_control_file` | the original control-file input (`eg1b_nh3.ctl` + `kine.dat`) and its conversion to TOML | 1 s |
| `06_systematics` | RC systematic error by model variation, `run_systematics.sh` | 6 min |
| `07_custom_model` | a program with a user-defined DIS A1 (C++ plug-in) | build + 7 s |
| `08_rgc` | RG-C extension: CLAS12 RG-C NH3/ND3 target (geometry `"RGC"`), weighted vertex nodes; see its README | not yet timed |

Run times are for one core of a 2020s desktop.

To run every example and make diagnostic plots for each (`plot_results.py`; needs Python 3 with
numpy, pandas and matplotlib):

    bash run_examples.sh              # or e.g.: bash run_examples.sh 01 02 08
    python3 plot_results.py 02_proton_dis/e143_out          # plots of any run
    python3 plot_results.py runA_out runB_out --labels A B  # runs overlaid, B - A differences

The plots go to `<output_dir>/plots/diagnostics.pdf` (and one PNG per page).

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

* **Example 1** writes `results.root` and `rc_plots.pdf` only if the program was built with
  ROOT; otherwise remove `"root"` and `"pdf"` from `output_formats`.
* **Example 2** prints a warning about the neutron DIS A1 fit: the archived neutron fit is
  incomplete (`data/README.md`); it does not enter proton results.
* **Example 3** stays below W = 1.85 GeV on purpose: with the archived tables, higher-W
  deuteron points need the neutron DIS A1 fit and stop with an error.
* **Example 5** uses the line-oriented control file of the original Fortran program. Each
  line is read by position, so lines must not be added or removed. The comments after
  `AsymChoice` and `SFchoice` are those of the original file and describe older model
  choices; in this version only the values 11-15 (AsymChoice) and 11-19 (SFchoice) are
  meaningful (User manual, "Legacy input"). The equivalent TOML file is printed by
  `rcslacpol_cpp --convert eg1b_nh3.ctl`.
* **Example 6**: `./run_systematics.sh /path/to/rcslacpol_cpp` (default: `rcslacpol_cpp`
  in the PATH). Most of the time is spent in the variation with the exact internal RC.
* **Example 7**: see the comments in `CMakeLists.txt` and the Developer manual.
