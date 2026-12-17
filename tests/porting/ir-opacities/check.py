"""ir-opacities: gas-radiation energy exchange with the tabulated Planck mean (Vaytet et al. 2013).

Three uniform, static, periodic boxes (cold dust, warm dust, hot gas) start with the gas and the IR
field out of equilibrium. In each cell the code solves, per thermochemistry step,
    C_v dT2/dt = kappa_P(rho, T2 mu_gas) Z (1 - xHII) rho (c_red E - c a T^4),   dE/dt = -(same),
with T2 = T/mu, C_v = rho kB / (mH (gamma-1)), T = getMu(T2) T2 and E the IR energy density.
Checks, per case:
  * T2(t) and E(t) follow that system integrated here with the table read by Python
    (error / initial distance to equilibrium <= 3e-2);
  * the final state is the analytical equilibrium c_red E = c a T^4 with C_v T2 + E conserved (1e-3);
  * C_v T2 + E is conserved at every output (1e-6);
  * T2(t) and E(t) match this branch's run (reference.npz, relative L1 <= 1e-3).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import (A_R, C_CGS, EV2ERG, KB, MH, OpacityTable, Report, namelist, output_numbers,  # noqa: E402
                    plot, snapshot, temperature_over_mu)

CASES = ('cold', 'warm', 'hot')
report = Report('ir-opacities: IR energy exchange with the tabulated Planck mean')
table = OpacityTable(Path('run_ir-opacities-cold') / 'vaytet_grey_opacities3D.bin')
reference, panels = {}, []

for case in CASES:
    nml = f'ir-opacities-{case}.nml'
    run = Path(f'run_ir-opacities-{case}')
    gamma = namelist(nml, 'gamma')
    frac = namelist(nml, 'rt_c_fraction')
    mu_gas = namelist(nml, 'mu_gas')
    egy = namelist(nml, 'group_egy') * EV2ERG
    zsol = namelist(nml, 'z_ave')
    unit_t = namelist(nml, 'units_time')

    times, t2, energy, xhii = [], [], [], []
    for iout in output_numbers(run):
        data = snapshot(run, iout, rt=True)
        unit_v = data['unit_l'] / data['unit_t']
        rho = float(np.mean(data['density'])) * data['unit_d']
        times.append(data['info']['time'] * unit_t)
        t2.append(np.mean(temperature_over_mu(data, gamma)))
        rt_c = C_CGS * frac / unit_v                      # code velocity of the reduced light speed
        energy.append(np.mean(data['photon_density_01']) / rt_c * egy)
        xhii.append(np.mean(data['scalar_00']))
    times, t2, energy, xhii = map(np.array, (times, t2, energy, xhii))
    fdust = 1.0 - xhii[0]
    mu_atomic = 1.0 / (1.0 + xhii[0])

    def mu(temp2):
        return mu_atomic + np.exp(-(temp2 / 1e3) ** 2) * (2.33 - mu_atomic)

    cv = rho * KB / (MH * (gamma - 1.0))
    c_red = C_CGS * frac

    def rates(_, y):
        temp2, e_rad = y
        kappa = table.planck(np.array([rho]), np.array([temp2 * mu_gas]))[0]
        q = kappa * zsol * fdust * rho * (c_red * e_rad - C_CGS * A_R * (mu(temp2) * temp2) ** 4)
        return [q / cv, -q]

    model = solve_ivp(rates, (times[0], times[-1]), [t2[0], energy[0]], t_eval=times,
                      method='LSODA', rtol=1e-10, atol=[1e-12 * t2[0], 1e-14 * energy[0]])
    total = cv * t2[0] + energy[0]
    t2_eq = brentq(lambda x: cv * x + A_R * (mu(x) * x) ** 4 / frac - total, 1e-3, 1e6)
    e_eq = total - cv * t2_eq

    report.below(f'{case}: T/mu follows the exchange equations', np.max(np.abs(t2 - model.y[0])) / abs(t2[0] - t2_eq), 3e-2)
    report.below(f'{case}: E_IR follows the exchange equations', np.max(np.abs(energy - model.y[1])) / abs(energy[0] - e_eq), 3e-2)
    report.close(f'{case}: final T/mu = equilibrium [K]', t2[-1], t2_eq, 1e-3)
    report.below(f'{case}: C_v T/mu + E_IR conserved', np.max(np.abs(cv * t2 + energy - total)) / total, 1e-6)
    reference[f'{case}_T2'], reference[f'{case}_E'] = t2, energy

    tau = times / unit_t
    panels.append({'title': f'{case}: rho = {rho:.2g} g/cm3', 'xlabel': 't [relaxation times]',
                   'ylabel': 'T/mu [K]', 'logx': True,
                   'curves': [(tau[1:], t2[1:], 'o', 'RAMSES'), (tau[1:], model.y[0][1:], '-', 'model'),
                              (tau[1:], np.full(tau.size - 1, t2_eq), ':', 'equilibrium')]})
    panels.append({'title': f'{case}: IR energy density', 'xlabel': 't [relaxation times]',
                   'ylabel': 'E_IR [erg/cm3]', 'logx': True,
                   'curves': [(tau[1:], energy[1:], 'o', 'RAMSES'), (tau[1:], model.y[1][1:], '-', 'model'),
                              (tau[1:], np.full(tau.size - 1, e_eq), ':', 'equilibrium')]})

report.reference(reference, 1e-3)
plot('ir-opacities', panels, ncol=2, suptitle='Gas-IR energy exchange with the Vaytet et al. (2013) Planck mean')
report.finish()
