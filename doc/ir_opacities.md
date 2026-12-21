# Grey IR opacities from a table

The IR photon group can take its opacities from the grey dust and gas opacities of Vaytet et al. (2013, A&A 557, A90),
tabulated in density, gas temperature and radiation temperature: dust (Semenov et al. 2003, Draine 2003) below
1500 K, molecular gas (Ferguson et al. 2005) up to 3200 K, atomic gas (Badnell et al. 2005) above. The Planck mean
replaces the IR absorption opacity `kappaAbs(1)` and the Rosseland mean the IR scattering opacity `kappaSc(1)`, cell
by cell, in the non-equilibrium thermochemistry. Ported from RAMSES-PL.

## Parameters

Block `&RT_PARAMS` (see [Radiative transfer parameters](./rt_params.md)).

| Variable name, syntax, default value | Fortran type | Description |
|:-------------------------------------|:-------------|:------------|
| `rt_use_vaytet_opacities=.false.` | `logical` | Use the tabulated opacities for the IR group. Needs `neq_chem`, `rt_isIR=.true.` and `is_kIR_T=.true.`, and a CPU build without `DO_RTZ`. |
| `rt_opacity_file='vaytet_grey_opacities3D.bin'` | `character` | Table file, read at start-up. A copy is `rt/vaytet_grey_opacities3D.bin`. |

The temperature of the lookup is T/μ × `mu_mol` (`&COOLING_PARAMS`).

```
&COOLING_PARAMS
mu_mol=2.31
/
&RT_PARAMS
rt_isIR=.true.
is_kIR_T=.true.
rt_use_vaytet_opacities=.true.
rt_opacity_file='/path/to/ramses2/rt/vaytet_grey_opacities3D.bin'
/
```

## Algorithm

* At start-up (`init_time`), `load_ir_opacities` reads the table: 100 × 100 × 100 points, log10 ρ from −22.9 to 5.9
  [g cm⁻³] and log10 T from 0.02 to 7.98 [K] for both temperatures, log10 κ in cm² g⁻¹.
* In each thermochemistry sub-step (`cool_step` of `neq_cooling_module`), κ_P and κ_R of the IR group are the
  trilinear interpolation of log10 κ in (log10 ρ, log10 T, log10 T), with ρ the gas density and T = T/μ × `mu_mol`
  for both the gas and the radiation temperature. Outside the table, log10 κ is extrapolated linearly from its edge
  cells.
* As for the built-in opacities, the rates are multiplied by the metallicity (`z_ave` or the metal scalar) and by the
  dust fraction 1 − x_HII.
* Without the table, `is_kIR_T=.true.` scales `kappaAbs(1)` and `kappaSc(1)` as (T_R/10 K)² exp(−T_R/1000 K).

## Thermochemistry of RAMSES-PL

RAMSES-PL ran the IR collapse with a modified thermochemistry. These options of `&COOLING_PARAMS` reproduce it; their
defaults keep that of RAMSES-2 (see [Cooling parameters](./cooling_params.md)).

| RAMSES-PL | RAMSES-2 |
|:----------|:---------|
| μ tends to 2.33 (H₂) below T/μ = 1000 K whenever `is_kIR_T=.true.` | `is_mu_H2=.true.` |
| no metal cooling | `neq_metal_cooling=.false.` |
| no H₂ collisional dissociation, three-body formation or H₂ line cooling | `neq_H2_collisions=.false.` |
| no polytrope temperature subtracted before the thermochemistry (`T2_star=0`) | `eos_T2=0` |
| `mu_gas` | `mu_mol` |

## Files

| File | Content |
|:-----|:--------|
| `rt/ir_opacity_module.f90` | `load_ir_opacities`, `ir_planck_opacity`, `ir_rosseland_opacity` |
| `rt/vaytet_grey_opacities3D.bin` | the table |
| `rt/read_rt_params.f90` | parameters and checks |
| `amr/init_time.f90` | table read at start-up |
| `cooling/neq_cooling_module.f90` | IR opacities in the thermochemistry; `neq_metal_cooling` |
| `cooling/coolrates_module.f90` | `neq_H2_collisions` |

## Tests

`tests/porting/ir-opacities` (gas–IR energy exchange against the table, the RAMSES-PL results, the options of the
thermochemistry and the input checks), `tests/porting/h2-collisions`, `tests/porting/neq-options-rtz`.

## Log

```
 IR opacities: Vaytet et al. 2013, A&A, 557, A90 (dust, molecular and atomic gas)
 IR opacities: read vaytet_grey_opacities3D.bin: 100 x 100 x 100 points
 IR opacities: log10 rho [g/cm3] from  -22.93 to    5.93, log10 T [K] from    0.02 to    7.98
```

## Limitations

* One grey IR group: the first photon group.
* The temperature is computed with the fixed `mu_mol`, not the local mean molecular weight.
* CPU only: CUDA, Metal and `DO_RTZ` builds stop at start-up.
