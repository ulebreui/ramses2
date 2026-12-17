# Initial conditions: collapsing cloud with an m = 2 perturbation

`INIT=CLOUD` (compilation, `NDIM=3`) sets up a rotating, possibly turbulent dense core in a uniform external medium,
as `condinit_cloud` of RAMSES-PL. The density inside the core is ρ = ρ_c / (1 + r²/r_0²), up to r = ζ r_0 with
ζ = (`cont` − 1)^½; ρ_c and r_0 follow from the mass and the ratio of free-fall to sound-crossing time. An
azimuthal m = 2 perturbation of amplitude `delta_rho` can be added.

## Parameters

Block `&INIT_PARAMS` (see [Initial conditions parameters](./init_params.md)); `mass_c`, `delta_rho` and `theta_mag`
are shared with `INIT=COLLAPSE_ISM`.

| Variable name, syntax, default value | Fortran type | Description |
|:-------------------------------------|:-------------|:------------|
| `mass_c=1.0` | `real` | Core mass [M☉]. |
| `cont=10.0` | `real` | Density contrast between the centre and the edge of the core (> 1). |
| `rap=1.0` | `real` | Axis ratio (z over x and y). |
| `ff_sct=1.0` | `real` | Free-fall time over sound-crossing time; sets ρ_c and r_0. |
| `ff_rt=0.0` | `real` | Free-fall time over rotation time. |
| `ff_act=0.0` | `real` | Free-fall time over Alfvén-crossing time. Must be 0 (no magnetic field yet). |
| `ff_vct=0.0` | `real` | Free-fall time over turbulent-crossing time. 0: no turbulence. |
| `theta_mag=0.0` | `real` | Angle of the rotation axis in the x-y plane, from x [degrees]. |
| `bl_fac=1.0` | `real` | Box size in units of the computed size. |
| `delta_rho=0.0` | `real` | Amplitude of the m = 2 density perturbation. |

The sound speed is c_s = (`eos_T2`/`scale_T2`)^½, with `eos_T2` (`&COOLING_PARAMS`) read as T/μ [K]. The units are
those of `&UNITS_PARAMS`, with G = 1 (no `UNITS=` at compilation).

```
&INIT_PARAMS
mass_c=1.
cont=10.
ff_sct=0.35
ff_rt=0.1
delta_rho=0.1
/
&COOLING_PARAMS
eos_T2=4.329004329004329   ! 10 K / 2.31
/
```

## Algorithm

* At start-up (`read_params`), r_0 and ρ_c are computed from `mass_c`, `cont`, `rap` and `ff_sct`, and the box size
  is set to `bl_fac` × 4 ζ r_0 max(`rap`, 1), and `mass_sph` (mass refinement criterion) to
  ρ_c/`cont` (`boxlen`/2^`levelmin`)³.
* Inside the core: ρ = ρ_c / (1 + r²/r_0²) × (1 + `delta_rho` cos 2φ), with φ = atan2(z, x cos θ − y sin θ) and
  θ = `theta_mag`; P = ρ c_s², at least the pressure of warm neutral gas P_WNM (8000 K, n_H = 0.5 cm⁻³).
* Outside: ρ = ρ_c / `cont` / 10 and P = ρ c_s², at least P_WNM/0.8.
* Rotation at ω = `ff_rt` 2π (32 ρ_c / 3π)^½ about the axis (cos θ, sin θ, 0), inside r < ζ `rap` r_0.
* With `ff_vct` ≠ 0, a turbulent velocity field is read from `init_turb.data` (format of `INIT=COLLAPSE_ISM`: a
  line n, ind, seed1, seed2, seed3, then n³ lines x, y, z, vx, vy, vz, x fastest), placed on a cube of side
  `boxlen`/`bl_fac`, and scaled so that its density-weighted rms velocity in the core is `ff_vct` r_0 / t_ff
  (t_ff = (3π/32 ρ_c)^½); each cell takes the nearest point of the field.
* The other variables (passive scalars, ion fractions, magnetic field) are those of `&INIT_PARAMS` without `INIT`.

## Files

| File | Content |
|:-----|:--------|
| `hydro/condinit.f90` | `INIT=CLOUD` block of `condinit`; `cloud_core`; `read_init_turb` (shared with `INIT=COLLAPSE_ISM`) |
| `amr/read_params.f90`, `amr/amr_commons.f90` | parameters, checks, box size |

## Routines

Routines added for this feature.

| Routine | File | Purpose |
|:--------|:-----|:--------|
| `cloud_core` | `hydro/condinit.f90` | A routine to compute the radius r_0, the central density ρ_c and ζ = r_ext/r_0 of the core of `INIT=CLOUD`. |
| `read_init_turb` | `hydro/condinit.f90` | A routine to read a turbulent velocity field in the format of `init_turb.data`. |

## Tests

* `tests/porting/cloud-ic`: the initial state of a 1 M☉ core (`cont=10`, `ff_sct=0.35`, `ff_rt=0.1`,
  `delta_rho=0.1`) against the formulas above (r_0, ρ_c, ζ, box size and `mass_sph` printed by the code; density,
  pressure and velocity of every cell); a second run with `theta_mag=30` and turbulence; `cont=1` stops the run.
* `tests/porting/cloud-ic-mhd`: the same core in an MHD build, with zero field; `ff_act=0.1` stops the run.
* `tests/porting/cloud-ic-units`: a build with `UNITS=COEUR` stops the run.

## Log

```
 CLOUD: r_0 = ..., rho_c = ..., zeta = ...
 CLOUD: boxlen = ..., mass_sph = ... (code units)
 CLOUD: init_turb.data n=..., v_rms=..., factor=...
```

## Differences with RAMSES-PL

* RAMSES-PL selects the cloud at run time (`condinit_kind='cloud'`) and reads `&CLOUD_PARAMS` (`thet_mag`) and
  `T_eos`/`mu_gas`; RAMSES-2 uses `INIT=CLOUD`, `&INIT_PARAMS` (`theta_mag`) and `eos_T2`.
* The defaults of `ff_rt`, `ff_act` and `ff_vct` are 0 (1 in RAMSES-PL) and that of `cont` is 10 (1).
* RAMSES-PL multiplied the refinement regions (`x_refine`, ..., `r_refine`) by the box size; RAMSES-2 reads these
  parameters but does not use them, so this is not ported.
* pi is acos(−1) (6.2831853/2 in RAMSES-PL: the box size differs by 2e-9).
* Fixed: the rotation axis uses `theta_mag` in radians (RAMSES-PL took the sine and cosine of the angle in degrees);
  the turbulence is scaled to `ff_vct` (RAMSES-PL multiplied the field by its own rms). The turbulence file is
  `init_turb.data` (`ramses.data`), of any size n (100).

## Limitations

* No magnetic field: `ff_act` must be 0 (an MHD run starts with the field of `A_ave`, `B_ave`, `C_ave`).
