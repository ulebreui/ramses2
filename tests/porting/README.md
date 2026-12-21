# Porting tests of the RAMSES-PL features

Tests of the features of the RAMSES-PL `dev` branch (`github.com/Pierre-LouisW/ramses-PL`, commit `6907223`)
ported to RAMSES-2. Each test compares the outputs with

* analytical solutions, or exact recomputations of the algorithm in Python, wherever they exist;
* the results of RAMSES-PL `dev` (`reference.npz`, and the figure `reference.png`), which are not rewritten here.

Each test writes a figure (`<test>.pdf`, `<test>.png`); the figure of the RAMSES-2 run that passed is kept as
`ramses2.png`, to compare with `reference.png`.

## Running

Needs MPI (`mpif90`, `mpirun`), GNU make, and Python 3 with NumPy, SciPy and Matplotlib.

```bash
cd tests/porting
python3 run.py                          # all tests
python3 run.py self-test-cells cloud-ic # some tests
python3 run.py --np 8 --jobs 8          # MPI processes (a test may ask for fewer), parallel make jobs
python3 run.py --skip-run               # checks only, on the existing outputs
python3 run.py --save-figures           # keep <test>.png of each passed test as <test>/ramses2.png
```

For each test, `run.py`

1. checks that RAMSES-2 reads every namelist variable of the test, for the build flags of the test: the
   namelist statements of the source tree (and of `PATCH`) are read with the preprocessor conditions of the
   build. A group that RAMSES-2 does not read, or a variable that its group does not declare, makes the test
   **MISSING**: the unknown names are printed and nothing is built;
2. builds RAMSES-2 with the flags of `test.cfg` in `_build/<hash>/bin`: a copy of `bin/Makefile` and `bin/deps.mk`
   with links to the source folders, `make -j <FLAGS> MPI=1 COMPILER=... EXEC=port`. The source tree is untouched;
   the log is `build.log`;
3. runs each namelist of `RUNS:` in `run_<namelist>/` with `mpirun -np <NCPU>` (log `run.log`), then each namelist
   of `FAILS:`, which must stop (checks of the input; `check.py` looks for the error message in its `run.log`). 1D runs use at least
   two processes: a serial 1D run prints the cells instead of writing outputs. The files of `INPUTS:` are linked in,
   found in the test folder, this folder, the RAMSES-2 root, its parent or the folders of `$PORT_INPUT_DIRS` (colon
   separated); a name may hold a path, such as `rt/vaytet_grey_opacities3D.bin` (linked in as
   `vaytet_grey_opacities3D.bin`). A file `<namelist stem>.<name>` of the test folder is copied in as `<name>`
   (e.g. `ic_sink`);
4. runs `check.py`, which prints one line per check and `PASSED` or `FAILED` (log `check.log`).

The exit status is 1 if a test FAILED (or, with `--strict`, is MISSING). Options: `--make-args "NVECTOR=64"`,
`--mpirun`, `--mpirun-args`, `--timeout` (seconds per run), `--compiler INTEL`, `--mpif90`, `--ramses`.

Inputs: the IR opacity table is `rt/vaytet_grey_opacities3D.bin` of RAMSES-2; `Hosokawa_track.dat` (protostellar
tracks) goes in `$PORT_INPUT_DIRS`.

## Tests

| Test | Feature | Build | Status |
|:-----|:--------|:------|:-------|
| `self-test-cells` | runner and output reader: 1D state with an RT region, at t = 0 | 1D, RT, 1 group | runs |
| `self-test-sinks` | runner and sink reader: the sink merger of `namelist/sink_merger.nml` | 3D, gravity | runs |
| `cloud-ic` | collapsing cloud with an m = 2 perturbation (`INIT=CLOUD`); second run: tilted rotation axis, turbulence; input check (`cont`) | 3D | runs |
| `cloud-ic-mhd` | `INIT=CLOUD` in an MHD build: no field; input check (`ff_act`) | 3D, MHD | runs |
| `cloud-ic-units` | `INIT=CLOUD` input check: compile-time units | 3D, `UNITS=COEUR` | runs |
| `ir-opacities` | grey IR opacities from the Vaytet et al. (2013) table, with the thermochemistry of RAMSES-PL; controls with metal cooling and atomic μ; density above the table; input checks | 1D, RT, 1 group | runs |
| `h2-collisions` | H2 collisional dissociation, three-body formation and line cooling, on and off (`neq_H2_collisions`) | 1D, H2 | runs |
| `neq-options-rtz` | input checks: the options of the CPU thermochemistry and IR trapping stop a `DO_RTZ` build | 1D, RT, RTZ | runs |
| `ir-trapping` | IR trapping with the optical depth of the neighbours, as RAMSES-PL; own optical depth, opacities without the table, AMR, a thick box relaxing with trapped photons; input checks | 1D, RT, 1 group, `NENER=1` | runs |
| `ir-trapping-3d` | IR trapping with the optical depth of the 6 neighbours, on two processes | 3D, RT, 1 group, `NENER=1` | runs |
| `ir-trapping-checks` | input check: IR trapping without non-thermal energy | 1D, RT, 1 group | runs |
| `ir-trapping-cr` | input check: IR trapping with cosmic rays | 1D, MHD, CR, RT | runs |
| `iso-jeans` | Jeans refinement of RAMSES-PL (`iso_jeans`, fixed transition), `jeans_adiabatic`, default P/ρ | 1D, gravity | runs |
| `sync-subcycle` | synchronised RT subcycling | 1D, RT, 1 group | MISSING |
| `adaptive-c` | adaptive reduced speed of light | 1D, RT, 1 group | MISSING |
| `sink-formation` | sink formation criteria | 3D, gravity | MISSING |
| `osos-sink` | OSOS sink feedback: radiation and jets | 3D, gravity, RT, 4 groups | MISSING |

The docstring of each `check.py` gives the setup and every check. Until a feature is ported, its folder holds the
namelists and the checks of RAMSES-PL; they are adapted to RAMSES-2 with the feature.

## On RAMSES-2

* **Names.** `common.snapshot()` returns the cells with their RAMSES-2 names and the names of the RAMSES-PL checks:
  `pressure` for `thermal_pressure`, `photon_density_NN` for `photon_flux_NN` (c N in code units in both codes),
  `non_thermal_energy_N` for `non_thermal_pressure_N` (a pressure in both), `scalar_00`, `scalar_01`, ... for the
  ion fractions `xHI`, `xHII`, `xHeII`, `xHeIII` in the order of the output. `common.sinks()` reads the sink output
  with the column names of RAMSES-PL (`msink`, `x`, `vz`, `lz`, `tform`, ...). The ion fractions are named only
  with `neq_chem=.true.` (otherwise `scalar_1`, ...).
* **Namelists.** RAMSES-PL parameters that RAMSES-2 reads under another name or in another group (`static` and
  `static_gas`, `groupL0` and `group_L0`, `X` and `X_H`, the RT regions in `&INIT_PARAMS`, ...) are changed in the
  namelist of the test, not their values.
* **Precision.** RAMSES-2 writes the grid and sink outputs in single precision. The checks of RAMSES-PL use
  tolerances down to 1e-12 on double-precision outputs: when a test is enabled, its tolerances are loosened to
  single precision (about 1e-6), and quantities that the log prints in double precision (such as the mass
  conservation) are checked there.
* **pi.** RAMSES-2 uses `acos(-1)`. The checks accept it and the truncated pi of RAMSES-PL.
* **RT closure.** RAMSES-2 takes the Eddington tensor of the dimension of the run: P = N c² in 1D (photons along
  the line), a planar closure in 2D, the Levermore (M1) closure in 3D. RAMSES-PL uses the Levermore closure in all
  dimensions. Photon transport in 1D and 2D tests therefore differs (a block of photons spreads at c in 1D instead
  of c/√3); the closures agree in 3D. The checks compare transported photons with RAMSES-PL within a tolerance
  that says so.

## Files

| File | Content |
|:-----|:--------|
| `run.py` | namelist check, build, run and check driver |
| `common.py` | output reading (`utils/py/ramses_io.py`), namelist values, checks (`Report`), figures, Python copies of the opacity table lookup, Hosokawa tracks, blackbody band fractions and cloud parameters |
| `<test>/test.cfg` | `FLAGS:` (RAMSES-2 make flags), `RUNS:`, `INPUTS:`, `NCPU:`, optional `FAILS:` (namelists that must stop) and `MAKEFILE:` |
| `<test>/*.nml`, `<test>/*.ic_sink` | namelists and sink initial conditions |
| `<test>/check.py` | checks and figure |
| `<test>/reference.npz`, `<test>/reference.png` | results of RAMSES-PL `dev` |
| `<test>/ramses2.png` | figure of the RAMSES-2 run |
