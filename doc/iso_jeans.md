# Jeans refinement of RAMSES-PL

The Jeans criterion refines a cell when its Jeans length λ_J = (π c² / (G ρ))^½ is shorter than `jeans_refine`
cells. RAMSES-2 takes c² = P/ρ. RAMSES-PL takes the adiabatic sound speed, c² = γ P/ρ, and with `iso_jeans` the sound
speed of an isothermal gas at `Tp_jeans` at low density, so that warm diffuse gas is refined as if it were cold.

## Parameters

Block `&REFINE_PARAMS` (see [Mesh refinement parameters](./refine_params.md)).

| Variable name, syntax, default value | Fortran type | Description |
|:-------------------------------------|:-------------|:------------|
| `jeans_adiabatic=.false.` | `logical` | c² = γ P/ρ instead of P/ρ. |
| `iso_jeans=.false.` | `logical` | Jeans criterion of RAMSES-PL: c² = γ P/ρ, at most c_iso² below ρ★ (see below). |
| `Tp_jeans=10` | `real` | Temperature of the isothermal sound speed [K]. |

c_iso² = γ k_B `Tp_jeans` / (`mu_mol` m_H), with `mu_mol` of `&COOLING_PARAMS`. CPU builds only: CUDA and Metal builds
stop at start-up with either option.

```
&REFINE_PARAMS
jeans_refine=12*4.
iso_jeans=.true.
Tp_jeans=10.
/
&COOLING_PARAMS
mu_mol=2.31
/
```

## Algorithm

In `jeans_length_refine` (`poisson/poisson_flag.f90`), for each cell, with e_th the total energy minus the kinetic,
magnetic and non-thermal energies:

* c² = Γ (γ−1) e_th/ρ, Γ = γ with `jeans_adiabatic` or `iso_jeans`, 1 otherwise;
* with `iso_jeans`, below ρ_iso = 1e-8 g cm⁻³: c² = min(c², c_iso²); between ρ_iso and ρ★ = 1e-5 g cm⁻³, log c²
  goes linearly in log ρ from min(c², c_iso²) at ρ_iso to c² at ρ★, so the criterion is continuous at both ends
  and gas colder than `Tp_jeans` keeps its own sound speed; above ρ★, c² is unchanged;
* the cell is refined if `jeans_refine` Δx ≥ λ_J.

Changes with respect to the two earlier versions:

* RAMSES-PL interpolated between log c² and log c_iso (not log c_iso²), which depends on the units and makes the
  criterion jump at ρ★; it also interpolated to c_iso² for cold gas.
* The `iso_jeans` taken from the RAMSES-2 fork (branches `second_collapse` and `IIsm`) capped P/ρ at k_B `Tp_jeans`/(`mu_mol`
  m_H) at all densities, with `Tp_jeans=100` by default: replaced by the version of RAMSES-PL.

## Tests

`tests/porting/iso-jeans`: levels of the mesh built at t = 0 for slabs of 1e-12 to 3e-5 g cm⁻³ and 1 K to 1e5 K,
with `iso_jeans`, `jeans_adiabatic` and the default, against the levels computed from the formulas.

## Limitations

* ρ_iso and ρ★ are fixed in the code.
