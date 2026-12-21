# IR trapping

In optically thick cells, the IR photons diffuse over many cells for each cell they cross: the M1 solver cannot
follow them. As in RAMSES-RT (Rosdahl & Teyssier 2015), a fraction f_trap = exp(−1/τ) of the IR photons of a cell
is trapped: kept as a non-thermal energy that is advected with the gas and exerts a pressure, while the rest streams
with the M1 solver. With `rt_min_tau_nbor_IRtrap` (from RAMSES-PL), τ is the smallest optical depth of the cell and
its face neighbours, so that a thick cell bordering a thin one lets its photons escape through the thin side.

## Parameters

Block `&RT_PARAMS` (see [Radiative transfer parameters](./rt_params.md)).

| Variable name, syntax, default value | Fortran type | Description |
|:-------------------------------------|:-------------|:------------|
| `rt_isIRtrap=.false.` | `logical` | Trap the IR photons of optically thick cells in the first non-thermal energy. Needs `neq_chem`, `rt_isIR` and `NENER>=1` (compilation), the same `rt_c_fraction` on all levels and no cosmic rays; CPU builds without `DO_RTZ`. |
| `rt_min_tau_nbor_IRtrap=.false.` | `logical` | Use the smallest optical depth of the cell and its 2 `ndim` face neighbours. Needs `rt_isIRtrap`. |

```
&RT_PARAMS
rt_isIR=.true.
is_kIR_T=.true.
rt_use_vaytet_opacities=.true.
rt_isIRtrap=.true.
rt_min_tau_nbor_IRtrap=.true.
/
```

## Algorithm

* At start-up, the trapped energy E_trap is the first non-thermal energy (`uold(6)`), with
  `gamma_rad(1)` = 1 + `rt_c_fraction`/3 (eq. 43 of Rosdahl & Teyssier 2015): its pressure is the radiation
  pressure E_trap c_red/(3c) of the reduced-light-speed photons. The hydro solver advects it and includes its
  pressure, as any non-thermal energy; it is part of the total energy.
* In each thermochemistry step (`cooling_fine`), the trapped photons E_trap/(ε `rt_pressBoost`), with ε the energy
  of the IR group, are added to the IR photons, so that the gas exchanges energy with the whole IR field.
* After the thermochemistry, the IR photons N are split again: f_trap = exp(−1/τ), with
  τ = 1.5 Δx ρ Z (1 − x_HII) κ_IR. κ_IR is the Rosseland mean of the [opacity table](./ir_opacities.md) at the gas
  density and temperature with `rt_use_vaytet_opacities`; otherwise `kappaSc(1)`, scaled with the radiation
  temperature as (T_R/10 K)² exp(−T_R/1000 K) with `is_kIR_T`. The streaming photons and their flux are multiplied
  by 1 − f_trap, E_trap is set to f_trap N ε `rt_pressBoost`, and the total energy changes with it.
* With `rt_min_tau_nbor_IRtrap`, a pass over the leaf cells of the level, before its thermochemistry, computes for
  each cell the smallest ρ Z (1 − x_HII) [κ_R] of its face neighbours: the cell of the same level (a refined one
  holds the average of its children), or the coarser cell that contains it. The neighbours use the Δx of the cell
  and, without the table, its κ_IR. τ is the minimum of the cell's own and its neighbours' optical depths. The pass
  reads the neighbours through the cache, before any cell of the level is updated: the result does not depend on
  the number of processes.

## Files

| File | Content |
|:-----|:--------|
| `cooling/cooling_fine.f90` | trapped photons in the thermochemistry, split, `ir_trap_kappa`, `ir_trap_nbor_column` |
| `rt/read_rt_params.f90` | parameters, checks, `gamma_rad(1)` |
| `amr/amr_commons.f90` | `rt_isIRtrap`, `rt_min_tau_nbor_IRtrap`, `iIRtrapVar` |

## Tests

`tests/porting/ir-trapping` (the cases of RAMSES-PL, own optical depth, opacities without the table, AMR, a thick
box relaxing with trapped photons, input checks), `ir-trapping-3d`, `ir-trapping-checks`, `ir-trapping-cr`,
`neq-options-rtz`.

## Log

```
 IR trapping: trapped IR energy in non-thermal energy 1, gamma_rad(1) = 1 + rt_c_fraction/3 =  1.000333333333333E+00
 IR trapping: optical depth from the minimum of the cell and its face neighbours
```

## Limitations

* The neighbour optical depths use the Δx of the cell, also when the neighbour is coarser.
* One reduced speed of light for all levels; not with cosmic rays, which use the same non-thermal energy.
* CPU only: CUDA, Metal and `DO_RTZ` builds stop at start-up.
