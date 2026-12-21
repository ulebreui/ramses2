"""ir-opacities: gas-radiation energy exchange with the tabulated Planck mean (Vaytet et al. 2013).

Three uniform, static, periodic boxes (cold dust, warm dust, hot gas) start with the gas and the IR
field out of equilibrium. In each cell the code solves, per thermochemistry step,
    C_v dT2/dt = kappa_P(rho, T2 mu_mol) Z (1 - xHII) rho (c_red E - c a T^4),   dE/dt = -(same),
with T2 = T/mu, C_v = rho kB / (mH (gamma-1)), T = getMu(T2) T2 and E the IR energy density.
Checks, per case:
  * T2(t) and E(t) follow that system integrated here with the table read by Python
    (error / initial distance to equilibrium <= 3e-2);
  * the final state is the analytical equilibrium c_red E = c a T^4 with C_v T2 + E conserved (1e-3);
  * C_v T2 + E is conserved at every output (1e-6);
  * T2(t) and E(t) match the run of the RAMSES-PL dev branch (reference.npz, relative L1 <= 1e-3); the namelists
    ask for the output times of that run (nlanding).
RAMSES-2 runs them with neq_chem, neq_metal_cooling=.false., is_mu_H2=.true. (mu -> 2.33 below T2 = 1000 K, tied to
is_kIR_T on RAMSES-PL), eos_T2=0 and mu_mol for mu_gas. Added for RAMSES-2:
  * the log names the table file and its grid (RAMSES-PL printed the name before setting it);
  * cold-metals, the cold case with metal cooling (the RAMSES-2 default): the run follows the same system with
    -Z Lambda(T) nH^2 added to C_v dT2/dt, Lambda the fine-structure cooling of neq_cmp_metals (below 9300 K and
    without UV background: 10^(-31.522879 + 2 log T - 20/T - 4.342944e-5 T) erg cm3 s-1, zero below T = 10 K),
    down to T = 10 K, where the gas then stays while E relaxes at that temperature; C_v T2 + E drops:
    neq_metal_cooling=.false. removes exactly that term;
  * cold-atomic-mu, the cold case without is_mu_H2 (the RAMSES-2 default): the run follows the system with the
    atomic mu = 1/(1 + xHII) and reaches its equilibrium, 12 % above that of is_mu_H2 in T/mu;
  * dense, rho = 1e6 g/cm3 above the top of the table (8.5e5 g/cm3): E relaxes at the rate kappa_P Z rho c_red with
    the Planck mean extrapolated from the last two density rows, as the Python lookup does (RAMSES-PL read past
    the table there), to c a T^4 / c_red at the gas temperature (1e-3); T2 stays constant (1e-6);
  * input checks: a missing or truncated table, the table without is_kIR_T, rt_isIR or neq_chem, and
    neq_metal_cooling=.false. with neq_coupled stop the run with their error message.
"""
import re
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
reference, panels, extra_panels = {}, [], []


def metal_cooling(temp):
    """Fine-structure metal cooling of neq_cmp_metals [erg cm3 s-1] at T [K] (below 10^3.9684 K, phi = 0)."""
    if temp < 10.0:
        return 0.0
    return 10.0 ** (-31.522879 + 2 * np.log10(temp) - 20 / temp - temp * 4.342944e-5)


def read_case(case):
    """Namelist values and the cell-averaged time series of a run."""
    nml = f'ir-opacities-{case}.nml'
    run = Path(f'run_ir-opacities-{case}')
    par = {key: namelist(nml, key) for key in ('gamma', 'rt_c_fraction', 'mu_mol', 'z_ave', 'units_time', 'X_H')}
    par['egy'] = namelist(nml, 'group_egy') * EV2ERG
    times, t2, energy, xhii = [], [], [], []
    for iout in output_numbers(run):
        data = snapshot(run, iout, rt=True)
        unit_v = data['unit_l'] / data['unit_t']
        rho = float(np.mean(data['density'])) * data['unit_d']
        times.append(data['info']['time'] * par['units_time'])
        t2.append(np.mean(temperature_over_mu(data, par['gamma'])))
        rt_c = C_CGS * par['rt_c_fraction'] / unit_v      # code velocity of the reduced light speed
        energy.append(np.mean(data['photon_density_01']) / rt_c * par['egy'])
        xhii.append(np.mean(data['scalar_00']))
    return par, rho, np.array(times), np.array(t2), np.array(energy), np.array(xhii)


def model(case, h2_mu=True, metals=False):
    """Run data, the exchange model integrated at the output times, and its energy-conserving equilibrium.
    With metals, the integration stops when T reaches 10 K (the metal cooling stops below): T then stays at
    10 K, with the metal cooling balancing the IR heating, and E relaxes to c a T^4 / c_red at that T."""
    par, rho, times, t2, energy, xhii = read_case(case)
    fdust = 1.0 - xhii[0]
    mu_atomic = 1.0 / (1.0 + xhii[0])
    nh = rho * par['X_H'] / MH

    def mu(temp2):
        return mu_atomic + np.exp(-(temp2 / 1e3) ** 2) * (2.33 - mu_atomic) if h2_mu else mu_atomic

    cv = rho * KB / (MH * (par['gamma'] - 1.0))
    c_red = C_CGS * par['rt_c_fraction']
    zsol = par['z_ave']

    def rates(_, y):
        temp2, e_rad = y
        kappa = table.planck(np.array([rho]), np.array([temp2 * par['mu_mol']]))[0]
        q = kappa * zsol * fdust * rho * (c_red * e_rad - C_CGS * A_R * (mu(temp2) * temp2) ** 4)
        loss = zsol * metal_cooling(mu(temp2) * temp2) * nh ** 2 if metals else 0.0
        return [(q - loss) / cv, -q]

    def floor(_, y):
        return mu(y[0]) * y[0] - 10.0
    floor.terminal, floor.direction = True, -1

    sol = solve_ivp(rates, (times[0], times[-1]), [t2[0], energy[0]], t_eval=times, events=floor if metals else None,
                    method='LSODA', rtol=1e-10, atol=[1e-12 * t2[0], 1e-14 * energy[0]])
    if metals and sol.t_events[0].size:
        t_floor, (t2_floor, e_floor) = sol.t_events[0][0], sol.y_events[0][0]
        later = times > t_floor
        kappa = table.planck(np.array([rho]), np.array([t2_floor * par['mu_mol']]))[0]
        e_10k = C_CGS * A_R * 10.0 ** 4 / c_red
        e_later = e_10k + (e_floor - e_10k) * np.exp(-kappa * zsol * fdust * rho * c_red * (times[later] - t_floor))
        sol.y = np.concatenate([sol.y, np.vstack([np.full(later.sum(), t2_floor), e_later])], axis=1)
    total = cv * t2[0] + energy[0]
    t2_eq = brentq(lambda x: cv * x + A_R * (mu(x) * x) ** 4 / par['rt_c_fraction'] - total, 1e-3, 1e6)
    e_rad = C_CGS * A_R * (mu(t2[-1]) * t2[-1]) ** 4 / c_red    # radiation in equilibrium with the final gas T
    return dict(par=par, rho=rho, times=times, t2=t2, energy=energy, cv=cv, total=total, sol=sol,
                t2_eq=t2_eq, e_eq=total - cv * t2_eq, e_rad=e_rad, tau=times / par['units_time'])


def curves(m, which, label_model='model', equilibrium=True):
    tau = m['tau'][1:]
    run, mod, eq = ((m['t2'], m['sol'].y[0], m['t2_eq']) if which == 'T' else (m['energy'], m['sol'].y[1], m['e_eq']))
    out = [(tau, run[1:], 'o', 'RAMSES-2'), (tau, mod[1:], '-', label_model)]
    if equilibrium:
        out.append((tau, np.full(tau.size, eq), ':', 'equilibrium'))
    return out


# The three cases of RAMSES-PL -------------------------------------------------------------------------------
for case in CASES:
    m = model(case)
    t2, energy, sol = m['t2'], m['energy'], m['sol']
    report.below(f'{case}: T/mu follows the exchange equations', np.max(np.abs(t2 - sol.y[0])) / abs(t2[0] - m['t2_eq']), 3e-2)
    report.below(f'{case}: E_IR follows the exchange equations', np.max(np.abs(energy - sol.y[1])) / abs(energy[0] - m['e_eq']), 3e-2)
    report.close(f'{case}: final T/mu = equilibrium [K]', t2[-1], m['t2_eq'], 1e-3)
    report.below(f'{case}: C_v T/mu + E_IR conserved', np.max(np.abs(m['cv'] * t2 + energy - m['total'])) / m['total'], 1e-6)
    reference[f'{case}_T2'], reference[f'{case}_E'] = t2, energy
    panels.append({'title': f'{case}: rho = {m["rho"]:.2g} g/cm3', 'xlabel': 't [relaxation times]',
                   'ylabel': 'T/mu [K]', 'logx': True, 'curves': curves(m, 'T')})
    panels.append({'title': f'{case}: IR energy density', 'xlabel': 't [relaxation times]',
                   'ylabel': 'E_IR [erg/cm3]', 'logx': True, 'curves': curves(m, 'E')})
    if case == 'cold':
        cold = m

report.reference(reference, 1e-3)

# Table read at start-up: file name and grid in the log ----------------------------------------------------------
log = Path('run_ir-opacities-cold/run.log').read_text()
match = re.search(r'IR opacities: read (\S+): (\d+) x (\d+) x (\d+) points', log)
report.check('log: table file and size', match and match.group(1) == 'vaytet_grey_opacities3D.bin'
             and tuple(map(int, match.groups()[1:])) == (table.x.size, table.y.size, table.z.size),
             match.group(0) if match else 'missing', 'vaytet_grey_opacities3D.bin, 100 x 100 x 100')
match = re.search(r'log10 rho \[g/cm3\] from\s*(\S+) to\s*(\S+), log10 T \[K\] from\s*(\S+) to\s*(\S+)', log)
bounds = np.array([table.x[0], table.x[-1], table.y[0], table.y[-1]])
report.below('log: table range (log10 rho, log10 T) - axes of the file',
             np.max(np.abs(np.array([float(v.rstrip(',')) for v in match.groups()]) - bounds)) if match else np.inf, 5e-3)

# Control: metal cooling on (RAMSES-2 default) ------------------------------------------------------------------
m = model('cold-metals', metals=True)
scale = abs(m['t2'][0] - m['sol'].y[0][-1])
report.below('cold-metals: T/mu follows the exchange equations with metal cooling',
              np.max(np.abs(m['t2'] - m['sol'].y[0])) / scale, 3e-2)
report.below('cold-metals: E_IR follows the exchange equations with metal cooling',
             np.max(np.abs(m['energy'] - m['sol'].y[1])) / abs(m['energy'][0] - m['sol'].y[1][-1]), 3e-2)
lost = 1 - (m['cv'] * m['t2'][-1] + m['energy'][-1]) / m['total']
report.above('cold-metals: fraction of C_v T/mu + E_IR lost to metal cooling', lost, 0.1)
extra_panels.append({'title': f'cold, metal cooling on: {lost:.0%} of the energy lost', 'xlabel': 't [relaxation times]',
                     'ylabel': 'T/mu [K]', 'logx': True,
                     'curves': curves(m, 'T', 'model with metal cooling', equilibrium=False)
                     + [(cold['tau'][1:], cold['t2'][1:], 's', 'neq_metal_cooling=.false.')]})

# Control: atomic mu (is_mu_H2=.false., RAMSES-2 default) ---------------------------------------------------------
m = model('cold-atomic-mu', h2_mu=False)
report.below('cold-atomic-mu: T/mu follows the exchange equations with atomic mu',
             np.max(np.abs(m['t2'] - m['sol'].y[0])) / abs(m['t2'][0] - m['t2_eq']), 3e-2)
report.close('cold-atomic-mu: final T/mu = equilibrium with atomic mu [K]', m['t2'][-1], m['t2_eq'], 1e-3)
report.above('cold-atomic-mu: final T/mu over that of is_mu_H2, minus 1', m['t2'][-1] / cold['t2'][-1] - 1, 0.05)
extra_panels.append({'title': 'cold, is_mu_H2=.false.: atomic mu', 'xlabel': 't [relaxation times]',
                     'ylabel': 'T/mu [K]', 'logx': True,
                     'curves': curves(m, 'T', 'model with atomic mu')
                     + [(cold['tau'][1:], cold['t2'][1:], 's', 'is_mu_H2=.true.')]})

# Above the table: rho = 1e6 g/cm3 -----------------------------------------------------------------------------
m = model('dense')
m['e_eq'] = m['e_rad']          # C_v T2 is 1e16 E: the equilibrium is that of the radiation at the gas temperature
kappa = table.planck(np.array([m['rho']]), np.array([m['t2'][0] * m['par']['mu_mol']]))[0]
report.check('dense: density above the top of the table', np.log10(m['rho']) > table.x[-1],
             f'log10 rho = {np.log10(m["rho"]):.3f}', f'> {table.x[-1]:.3f}')
report.below('dense: E_IR follows the exchange equations (extrapolated kappa_P)',
             np.max(np.abs(m['energy'] - m['sol'].y[1])) / abs(m['energy'][0] - m['e_eq']), 3e-2)
report.close('dense: final E_IR = equilibrium [erg/cm3]', m['energy'][-1], m['e_eq'], 1e-3)
report.below('dense: T/mu constant (relative)', np.max(np.abs(m['t2'] / m['t2'][0] - 1)), 1e-6)
extra_panels.append({'title': f'dense: rho = 1e6 g/cm3, kappa_P = {kappa:.3g} cm2/g', 'xlabel': 't [relaxation times]',
                     'ylabel': 'E_IR [erg/cm3]', 'logx': True, 'curves': curves(m, 'E')})

# Input checks: runs that must stop --------------------------------------------------------------------------------
for case, message in (('no-file', 'IR opacity table missing.bin not found'),
                      ('bad-file', 'cannot read the IR opacity table truncated.bin'),
                      ('no-kir', 'rt_use_vaytet_opacities=.true. needs neq_chem, rt_isIR and is_kIR_T'),
                      ('no-ir', 'rt_use_vaytet_opacities=.true. needs neq_chem, rt_isIR and is_kIR_T'),
                      ('no-neq', 'rt_use_vaytet_opacities=.true. needs neq_chem, rt_isIR and is_kIR_T'),
                      ('coupled', 'neq_metal_cooling=.false. is not supported with neq_coupled')):
    log = Path(f'run_ir-opacities-{case}/run.log').read_text()
    report.check(f'{case}: the run stops with the input error', message in log, message, '')

plot('ir-opacities', panels + extra_panels, ncol=3,
     suptitle='Gas-IR energy exchange with the Vaytet et al. (2013) Planck mean (RAMSES-2)')
report.finish()
