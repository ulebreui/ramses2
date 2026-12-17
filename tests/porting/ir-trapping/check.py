"""ir-trapping: trapped IR fraction from the smallest optical depth of a cell and its neighbours.

A 1D periodic box at uniform temperature, in equilibrium with a uniform IR field, holds a thin
background and two adjacent thick slabs (tau = 2.5 and 0.8). With rt_isIRtrap and
rt_min_tau_nbor_IRtrap, each cell splits its IR photons into a trapped part, f_trap = exp(-1/tau_eff),
and a streaming part, with
    tau = rho 1.5 dx kappa_R(rho, T/mu * mu_gas) Z (1 - xHII),   tau_eff = min(tau, tau_left, tau_right),
kappa_R the Rosseland mean of the Vaytet et al. (2013) table. Two runs, at 20 K and 300 K.
Checks, per run, on the last output:
  * in every cell the trapped fraction of the output, X/(1+X) with X = (E_trap/Np2Ep)/N_stream,
    equals exp(-1/tau_eff) computed here from the output's density, temperature and ionisation
    (absolute difference <= 1e-4: a neighbour is read before or after its own update in the same
    call, depending on the loop order, and the state drifts slowly as IR flows into the slabs; this
    gives differences of about 3e-5, against 0.05 to 0.67 for the effect tested);
  * the neighbour option acts: at least three cells (slab edges) trap at least 0.05 less than
    exp(-1/tau) of their own optical depth;
  * trapped fractions and photon densities match this branch's run (reference.npz, rel. L1 <= 1e-4).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import (C_CGS, EV2ERG, OpacityTable, Report, field, namelist, output_numbers,  # noqa: E402
                    plot, snapshot, temperature_over_mu)

report = Report('ir-trapping: trapped IR fraction with the minimum optical depth of the neighbours')
table = OpacityTable(Path('run_ir-trapping-cold') / 'vaytet_grey_opacities3D.bin')
reference, panels = {}, []

for case in ('cold', 'warm'):
    nml = f'ir-trapping-{case}.nml'
    run = Path(f'run_ir-trapping-{case}')
    frac = namelist(nml, 'rt_c_fraction')
    data = snapshot(run, output_numbers(run)[-1], rt=True)
    order = np.argsort(data['x'])
    x = data['x'][order]
    unit_v = data['unit_l'] / data['unit_t']
    rho = data['density'][order] * data['unit_d']
    t2 = temperature_over_mu(data, namelist(nml, 'gamma'))[order]
    xhii = data['scalar_00'][order]
    dx = data['dx'][order] * data['unit_l']

    # Trapped fraction of the output
    n_stream = data['photon_density_01'][order] / (C_CGS * frac / unit_v)
    e_trap = 3.0 * field(data, 'non_thermal_energy')[order] / frac          # P = (gamma_rad - 1) E, gamma_rad - 1 = f/3
    np2ep = namelist(nml, 'group_egy') * EV2ERG / (data['unit_d'] * unit_v ** 2)
    ratio = e_trap / np2ep / n_stream
    f_out = ratio / (1.0 + ratio)

    # Expected trapped fraction
    kappa = table.rosseland(rho, t2 * namelist(nml, 'mu_gas'))
    tau = rho * 1.5 * dx * kappa * namelist(nml, 'z_ave') * (1.0 - xhii)
    tau_eff = np.minimum(tau, np.minimum(np.roll(tau, 1), np.roll(tau, -1)))   # periodic box
    f_expected = np.exp(-1.0 / tau_eff)
    f_own = np.exp(-1.0 / tau)

    report.below(f'{case}: trapped fraction = exp(-1/min tau), max abs. error', np.max(np.abs(f_out - f_expected)), 1e-4)
    report.above(f'{case}: cells trapping less than with their own tau', np.sum(f_own - f_out > 0.05), 3)
    reference[f'{case}_ftrap'], reference[f'{case}_Nstream'] = f_out, n_stream

    panels.append({'title': f'{case}: T = {np.mean(t2 * namelist(nml, "mu_gas")):.0f} K, trapped fraction',
                   'xlabel': 'x [box]', 'ylabel': 'f_trap',
                   'curves': [(x, f_out, 'o', 'RAMSES'), (x, f_expected, '-', 'exp(-1/min tau)'),
                              (x, f_own, '--', 'exp(-1/tau), own cell only')]})
    panels.append({'title': f'{case}: optical depth of the cell', 'xlabel': 'x [box]', 'ylabel': 'tau',
                   'logy': True, 'curves': [(x, tau, 'o-', 'tau'), (x, tau_eff, 's', 'tau_eff')]})

report.reference(reference, 1e-4)
plot('ir-trapping', panels, ncol=2, suptitle='IR trapping with the minimum optical depth of the neighbours')
report.finish()
