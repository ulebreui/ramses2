"""ir-trapping: trapped IR fraction from the smallest optical depth of a cell and its neighbours.

A 1D periodic box at uniform temperature, in equilibrium with a uniform IR field, holds a thin
background and two adjacent thick slabs (tau = 2.5 and 0.8). With rt_isIRtrap and
rt_min_tau_nbor_IRtrap, each cell splits its IR photons into a trapped part, f_trap = exp(-1/tau_eff),
and a streaming part, with
    tau = rho 1.5 dx kappa_R(rho, T/mu * mu_mol) Z (1 - xHII),   tau_eff = min(tau, tau_left, tau_right),
kappa_R the Rosseland mean of the Vaytet et al. (2013) table. Two runs, at 20 K and 300 K.
Checks, per run, on the last output:
  * in every cell the trapped fraction of the output, X/(1+X) with X = (E_trap/Np2Ep)/N_stream,
    equals exp(-1/tau_eff) computed here from the output's density, temperature and ionisation
    (absolute difference <= 1e-4: the neighbours are taken before the thermochemistry of the step, and
    the state drifts slowly as IR flows into the slabs);
  * the neighbour option acts: at least three cells (slab edges) trap at least 0.05 less than
    exp(-1/tau) of their own optical depth;
  * trapped fractions match the run of the RAMSES-PL dev branch (reference.npz, rel. L1 <= 1e-4), and so do
    the streaming photon densities within 5e-2: in 1D, RAMSES-2 transports photons with the Eddington tensor
    P = N c^2 (photons along the line), RAMSES-PL with the 3D (Levermore) closure, so that the IR flowing from
    the background into the slabs differs by a few percent (the closures agree in 3D).
The trapped energy is E_trap = P_trap / (gamma_rad(1) - 1), gamma_rad(1) = 1 + rt_c_fraction/3 (read from the log).
Added for RAMSES-2:
  * cold-own: without rt_min_tau_nbor_IRtrap, f_trap = exp(-1/tau) of the cell's own optical depth (1e-5);
  * cold-trad: without the table, kappa = kappaSc (T_R/10 K)^2 exp(-T_R/1000 K) of the cell (is_kIR_T), T_R from
    its whole IR energy (streaming and trapped), also for its neighbours' optical depths (1e-4);
  * cold-const: without the table and is_kIR_T, kappa = kappaSc (1e-5);
  * amr: the cold case on levels 5 and 6, refined at the density jumps: a neighbour is the leaf of the same
    level, the coarser leaf that holds it, or the average of its children (rho, rho xHII, pressure) when refined,
    with the cell's own dx (1e-4);
  * relax: a uniform, thick box out of equilibrium (the cold case of ir-opacities, tau from 3 to 10): T/mu and
    the whole IR energy (streaming and trapped) evolve as in the same box without trapping (relax-notrap, 1e-6):
    the trapped photons take part in the thermochemistry; C_v T/mu + E_IR is conserved (1e-6); f_trap =
    exp(-1/tau) at every output (1e-5); the final state is the equilibrium (1e-3). Both runs follow the gas-IR
    exchange equations of ir-opacities within 1e-1: steps of 0.05 relaxation times (the cells are 2.6e14 cm wide),
    against 3e-3 in ir-opacities, leave the first-order implicit update of the thermochemistry 6 % behind;
  * the log gives gamma_rad(1) = 1 + rt_c_fraction/3;
  * input checks: rt_isIRtrap without rt_isIR or neq_chem, rt_min_tau_nbor_IRtrap without rt_isIRtrap, and
    a level-variable reduced speed of light stop the run with their error message.
"""
import re
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import (A_R, C_CGS, EV2ERG, KB, MH, OpacityTable, Report, field, namelist, output_numbers,  # noqa: E402
                    plot, snapshot, temperature_over_mu)

report = Report('ir-trapping: trapped IR fraction with the minimum optical depth of the neighbours')
table = OpacityTable(Path('run_ir-trapping-cold') / 'vaytet_grey_opacities3D.bin')
reference, panels = {}, []

# gamma_rad(1) of the trapped energy, from the log
log = Path('run_ir-trapping-cold/run.log').read_text()
match = re.search(r'gamma_rad\(1\) = 1 \+ rt_c_fraction/3 =\s*(\S+)', log)
gamma_rad = float(match.group(1)) if match else np.nan
report.close('log: gamma_rad(1) = 1 + rt_c_fraction/3', gamma_rad,
             1 + namelist('ir-trapping-cold.nml', 'rt_c_fraction') / 3, 1e-14)


def state(case, iout=None):
    """Cells of an output, sorted in x: density, T/mu, ionisation, streaming and trapped IR photons [cm-3]."""
    nml = f'ir-trapping-{case}.nml'
    run = Path(f'run_ir-trapping-{case}')
    frac = namelist(nml, 'rt_c_fraction')
    data = snapshot(run, output_numbers(run)[-1] if iout is None else iout, rt=True)
    order = np.argsort(data['x'])
    unit_v = data['unit_l'] / data['unit_t']
    egy = namelist(nml, 'group_egy') * EV2ERG
    s = {'nml': nml, 'x': data['x'][order], 'time': data['info']['time'] * namelist(nml, 'units_time'),
         'rho': data['density'][order] * data['unit_d'], 'dx': data['dx'][order] * data['unit_l'],
         't2': temperature_over_mu(data, namelist(nml, 'gamma'))[order], 'xhii': data['scalar_00'][order]}
    s['n_stream'] = data['photon_density_01'][order] / (C_CGS * frac / unit_v)
    e_trap = field(data, 'non_thermal_energy')[order] / (gamma_rad - 1)      # trapped energy, code units
    s['n_trap'] = e_trap * data['unit_d'] * unit_v ** 2 / egy                 # photons per cm3
    s['f_out'] = s['n_trap'] / (s['n_trap'] + s['n_stream'])
    s['column'] = s['rho'] * 1.5 * s['dx'] * namelist(nml, 'z_ave') * (1.0 - s['xhii'])
    return s


def rosseland(s):
    return table.rosseland(s['rho'], s['t2'] * namelist(s['nml'], 'mu_mol'))


def neighbours_min(values):
    return np.minimum(values, np.minimum(np.roll(values, 1), np.roll(values, -1)))      # periodic box


# The two cases of RAMSES-PL: neighbours and table ---------------------------------------------------------------
for case in ('cold', 'warm'):
    s = state(case)
    tau = s['column'] * rosseland(s)
    tau_eff = neighbours_min(tau)
    f_expected, f_own = np.exp(-1.0 / tau_eff), np.exp(-1.0 / tau)
    report.below(f'{case}: trapped fraction = exp(-1/min tau), max abs. error', np.max(np.abs(s['f_out'] - f_expected)), 1e-4)
    report.above(f'{case}: cells trapping less than with their own tau', np.sum(f_own - s['f_out'] > 0.05), 3)
    reference[f'{case}_ftrap'], reference[f'{case}_Nstream'] = s['f_out'], s['n_stream']
    panels.append({'title': f'{case}: T = {np.mean(s["t2"] * namelist(s["nml"], "mu_mol")):.0f} K, trapped fraction',
                   'xlabel': 'x [box]', 'ylabel': 'f_trap',
                   'curves': [(s['x'], s['f_out'], 'o', 'RAMSES-2'), (s['x'], f_expected, '-', 'exp(-1/min tau)'),
                              (s['x'], f_own, '--', 'exp(-1/tau), own cell only')]})
    panels.append({'title': f'{case}: optical depth of the cell', 'xlabel': 'x [box]', 'ylabel': 'tau',
                   'logy': True, 'curves': [(s['x'], tau, 'o-', 'tau'), (s['x'], tau_eff, 's', 'tau_eff')]})

report.reference(reference, {'cold_ftrap': 1e-4, 'warm_ftrap': 1e-4, 'cold_Nstream': 5e-2, 'warm_Nstream': 5e-2})

# Own optical depth, and the opacities without the table -----------------------------------------------------------
s = state('cold-own')
f_expected = np.exp(-1.0 / (s['column'] * rosseland(s)))
report.below('cold-own: trapped fraction = exp(-1/tau own), max abs. error', np.max(np.abs(s['f_out'] - f_expected)), 1e-5)
panels.append({'title': 'cold-own: own optical depth (no neighbours)', 'xlabel': 'x [box]', 'ylabel': 'f_trap',
               'curves': [(s['x'], s['f_out'], 'o', 'RAMSES-2'), (s['x'], f_expected, '-', 'exp(-1/tau)')]})

s = state('cold-trad')
nml = s['nml']
e_rad = (s['n_stream'] + s['n_trap']) * namelist(nml, 'group_egy') * EV2ERG
t_rad = (e_rad * namelist(nml, 'rt_c_fraction') / A_R) ** 0.25
kappa = namelist(nml, 'kappaSc') * (t_rad / 10) ** 2 * np.exp(-t_rad / 1e3)
tau_eff = kappa * neighbours_min(s['column'])                    # the neighbours take the cell's kappa
f_expected = np.exp(-1.0 / tau_eff)
report.below('cold-trad: trapped fraction = exp(-1/min tau), kappa(T_R), max abs. error',
             np.max(np.abs(s['f_out'] - f_expected)), 1e-4)
panels.append({'title': f'cold-trad: kappaSc (T_R/10)^2 exp(-T_R/1000), T_R = {np.median(t_rad):.1f} K',
               'xlabel': 'x [box]', 'ylabel': 'f_trap',
               'curves': [(s['x'], s['f_out'], 'o', 'RAMSES-2'), (s['x'], f_expected, '-', 'exp(-1/min tau)')]})

s = state('cold-const')
f_expected = np.exp(-1.0 / (s['column'] * namelist(s['nml'], 'kappaSc')))
report.below('cold-const: trapped fraction = exp(-1/tau), kappa = kappaSc, max abs. error',
             np.max(np.abs(s['f_out'] - f_expected)), 1e-5)
panels.append({'title': 'cold-const: kappa = kappaSc', 'xlabel': 'x [box]', 'ylabel': 'f_trap',
               'curves': [(s['x'], s['f_out'], 'o', 'RAMSES-2'), (s['x'], f_expected, '-', 'exp(-1/tau)')]})

# AMR: neighbours on the coarser level, or refined ------------------------------------------------------------------
s = state('amr')
data = snapshot(Path('run_ir-trapping-amr'), output_numbers(Path('run_ir-trapping-amr'))[-1], rt=True)
order = np.argsort(data['x'])
level = data['level'][order]
pressure = data['pressure'][order]
rho_code = data['density'][order]
unit_v = data['unit_l'] / data['unit_t']
mu_mol, zsol = namelist(s['nml'], 'mu_mol'), namelist(s['nml'], 'z_ave')
edges = np.column_stack([s['x'] - s['dx'] / data['unit_l'] / 2, s['x'] + s['dx'] / data['unit_l'] / 2])


def nbor_tau(i, side):
    # Optical depth of the face neighbour of leaf i (side -1 or +1), with the cell's dx
    dx_box = s['dx'][i] / data['unit_l']
    xn = (s['x'][i] + side * dx_box) % 1.0
    inside = np.where((edges[:, 0] < xn + 0.25 * dx_box) & (edges[:, 1] > xn - 0.25 * dx_box))[0]
    if inside.size == 1 and level[inside[0]] <= level[i]:
        kind = 'same' if level[inside[0]] == level[i] else 'coarser'
    else:                                  # refined: the leaves inside the neighbour cell
        inside = np.where((edges[:, 0] >= xn - 0.5 * dx_box - 1e-12) & (edges[:, 1] <= xn + 0.5 * dx_box + 1e-12))[0]
        kind = 'refined'
    rho = np.mean(rho_code[inside])
    x_ion = np.mean(rho_code[inside] * s['xhii'][inside]) / rho
    t2 = np.mean(pressure[inside]) / rho * unit_v ** 2 * MH / KB
    rho_cgs = rho * data['unit_d']
    tau = rho_cgs * 1.5 * s['dx'][i] * zsol * (1 - x_ion) * table.rosseland(np.array([rho_cgs]), np.array([t2 * mu_mol]))[0]
    return tau, kind


tau_own = s['column'] * rosseland(s)
tau_eff, kinds = tau_own.copy(), []
for i in range(tau_own.size):
    for side in (-1, 1):
        tau_n, kind = nbor_tau(i, side)
        kinds.append(kind)
        tau_eff[i] = min(tau_eff[i], tau_n)
f_expected = np.exp(-1.0 / tau_eff)
report.check('amr: leaves on levels 5 and 6, neighbours coarser and refined',
             set(np.unique(level)) == {5, 6} and 'coarser' in kinds and 'refined' in kinds,
             f"{kinds.count('coarser')} coarser, {kinds.count('refined')} refined", '')
report.below('amr: trapped fraction = exp(-1/min tau), max abs. error', np.max(np.abs(s['f_out'] - f_expected)), 1e-4)
report.above('amr: cells trapping less than with their own tau', np.sum(np.exp(-1 / tau_own) - s['f_out'] > 0.05), 3)
panels.append({'title': 'amr: levels 5 and 6', 'xlabel': 'x [box]', 'ylabel': 'f_trap',
               'curves': [(s['x'], s['f_out'], 'o', 'RAMSES-2'), (s['x'], f_expected, '-', 'exp(-1/min tau)'),
                          (s['x'], level - 5.0, ':', 'level - 5')]})

# Relaxation of a thick box: the trapped photons in the thermochemistry -------------------------------------------
nml = 'ir-trapping-relax.nml'
run = Path('run_ir-trapping-relax')
frac, gamma, mu_mol = namelist(nml, 'rt_c_fraction'), namelist(nml, 'gamma'), namelist(nml, 'mu_mol')
zsol, egy = namelist(nml, 'z_ave'), namelist(nml, 'group_egy') * EV2ERG
times, t2, energy, ftrap_err, taus = [], [], [], [], []
t2_ref, e_ref = [], []
for iout in output_numbers(Path('run_ir-trapping-relax-notrap')):
    data = snapshot(Path('run_ir-trapping-relax-notrap'), iout, rt=True)
    unit_v = data['unit_l'] / data['unit_t']
    t2_ref.append(float(np.mean(temperature_over_mu(data, gamma))))
    e_ref.append(float(np.mean(data['photon_density_01'])) / (C_CGS * frac / unit_v) * egy)
t2_ref, e_ref = np.array(t2_ref), np.array(e_ref)
for iout in output_numbers(run):
    data = snapshot(run, iout, rt=True)
    unit_v = data['unit_l'] / data['unit_t']
    rho = float(np.mean(data['density'])) * data['unit_d']
    xhii = float(np.mean(data['scalar_00']))
    t2_now = float(np.mean(temperature_over_mu(data, gamma)))
    n_stream = float(np.mean(data['photon_density_01'])) / (C_CGS * frac / unit_v)
    n_trap = float(np.mean(field(data, 'non_thermal_energy'))) / (gamma_rad - 1) * data['unit_d'] * unit_v ** 2 / egy
    times.append(data['info']['time'] * namelist(nml, 'units_time'))
    t2.append(t2_now)
    energy.append((n_stream + n_trap) * egy)
    if iout > 1:                                          # output_00001 is the initial state, before any split
        tau = rho * 1.5 * float(np.mean(data['dx'])) * data['unit_l'] * zsol * (1 - xhii) \
            * table.rosseland(np.array([rho]), np.array([t2_now * mu_mol]))[0]
        taus.append(tau)
        ftrap_err.append(abs(n_trap / (n_trap + n_stream) - np.exp(-1 / tau)))
times, t2, energy = map(np.array, (times, t2, energy))
fdust, mu_atomic = 1 - xhii, 1 / (1 + xhii)


def mu(temp2):
    return mu_atomic + np.exp(-(temp2 / 1e3) ** 2) * (2.33 - mu_atomic)


cv = rho * KB / (MH * (gamma - 1.0))


def rates(_, y):
    kappa = table.planck(np.array([rho]), np.array([y[0] * mu_mol]))[0]
    q = kappa * zsol * fdust * rho * (C_CGS * frac * y[1] - C_CGS * A_R * (mu(y[0]) * y[0]) ** 4)
    return [q / cv, -q]


sol = solve_ivp(rates, (times[0], times[-1]), [t2[0], energy[0]], t_eval=times, method='LSODA',
                rtol=1e-10, atol=[1e-12 * t2[0], 1e-14 * energy[0]])
total = cv * t2[0] + energy[0]
t2_eq = brentq(lambda x: cv * x + A_R * (mu(x) * x) ** 4 / frac - total, 1e-3, 1e6)
report.below('relax: T/mu = run without trapping (max relative difference)', np.max(np.abs(t2 / t2_ref - 1)), 1e-6)
report.below('relax: E_IR (streaming + trapped) = run without trapping', np.max(np.abs(energy / e_ref - 1)), 1e-6)
report.below('relax: T/mu follows the exchange equations (as without trapping)',
             np.max(np.abs(t2 - sol.y[0])) / abs(t2[0] - t2_eq), 1e-1)
report.below('relax: E_IR (streaming + trapped) follows the exchange equations',
             np.max(np.abs(energy - sol.y[1])) / abs(energy[0] - (total - cv * t2_eq)), 1e-1)
report.close('relax: final T/mu = equilibrium [K]', t2[-1], t2_eq, 1e-3)
report.below('relax: C_v T/mu + E_IR (streaming + trapped) conserved', np.max(np.abs(cv * t2 + energy - total)) / total, 1e-6)
report.below(f'relax: trapped fraction = exp(-1/tau), tau {min(taus):.2f} to {max(taus):.2f}', max(ftrap_err), 1e-5)
tau_u = times / namelist(nml, 'units_time')
panels.append({'title': 'relax: thick box, trapped photons in the exchange', 'xlabel': 't [relaxation times]',
               'ylabel': 'T/mu [K]', 'logx': True,
               'curves': [(tau_u[1:], t2[1:], 'o', 'RAMSES-2, trapping'), (tau_u[1:], t2_ref[1:], 's', 'without trapping'),
                          (tau_u[1:], sol.y[0][1:], '-', 'exchange model')]})

# Input checks: runs that must stop ---------------------------------------------------------------------------------
for case, message in (('no-ir', 'rt_isIRtrap=.true. needs neq_chem, rt_isIR and NENER>=1'),
                      ('no-neq', 'rt_isIRtrap=.true. needs neq_chem, rt_isIR and NENER>=1'),
                      ('nbor-only', 'rt_min_tau_nbor_IRtrap=.true. needs rt_isIRtrap=.true.'),
                      ('vsla', 'rt_isIRtrap needs the same rt_c_fraction on all levels')):
    text = Path(f'run_ir-trapping-{case}/run.log').read_text()
    report.check(f'{case}: the run stops with the input error', message in text, message, '')

plot('ir-trapping', panels, ncol=2, suptitle='IR trapping (RAMSES-2): trapped fraction exp(-1/tau)')
report.finish()
