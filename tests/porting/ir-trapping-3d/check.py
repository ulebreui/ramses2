"""ir-trapping-3d: trapped IR fraction with the minimum optical depth of the 6 face neighbours, in 3D.

A periodic 16^3 box: a ball of 280 thick cells (rho = 2.3e-12 g/cm3, tau = 2.5, slab A of ir-trapping; a region
'square' of half-width 4 cells with exp_region=2 is a ball) in a thin background (tau = 1e-5), at T = 20 K in equilibrium with a uniform IR field, on two processes. With rt_isIRtrap and
rt_min_tau_nbor_IRtrap, f_trap = exp(-1/tau_eff), tau_eff the smallest optical depth (Rosseland mean of the Vaytet
et al. table) of the cell and its 6 face neighbours. Checks on the last output:
  * in every cell, the trapped fraction of the output equals exp(-1/tau_eff) computed here (abs. 1e-4);
  * the cells of the surface of the ball (thick cells with a thin face neighbour), and only they, trap at least
    0.05 less than with their own optical depth.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import C_CGS, EV2ERG, OpacityTable, Report, field, namelist, output_numbers, plot, snapshot, temperature_over_mu  # noqa: E402

NML = 'ir-trapping-3d.nml'
RUN = Path('run_ir-trapping-3d')
report = Report('ir-trapping-3d: trapped IR fraction with the minimum optical depth of the 6 neighbours')
table = OpacityTable(RUN / 'vaytet_grey_opacities3D.bin')
frac = namelist(NML, 'rt_c_fraction')
gamma_rad = 1 + frac / 3                          # checked from the log in ir-trapping
data = snapshot(RUN, output_numbers(RUN)[-1], rt=True)
n = round(data['x'].size ** (1 / 3))
idx = [np.floor(data[k] / data['dx'] + 1e-6).astype(int) for k in ('x', 'y', 'z')]
grid = np.zeros((n, n, n), dtype=int)
grid[idx[0], idx[1], idx[2]] = np.arange(data['x'].size)
unit_v = data['unit_l'] / data['unit_t']
egy = namelist(NML, 'group_egy') * EV2ERG


def cube(values):
    return np.asarray(values)[grid]


rho = cube(data['density']) * data['unit_d']
t2 = cube(temperature_over_mu(data, namelist(NML, 'gamma')))
xhii = cube(data['scalar_00'])
dx = data['dx'][0] * data['unit_l']
n_stream = cube(data['photon_density_01']) / (C_CGS * frac / unit_v)
n_trap = cube(field(data, 'non_thermal_energy')) / (gamma_rad - 1) * data['unit_d'] * unit_v ** 2 / egy
f_out = n_trap / (n_trap + n_stream)
kappa = table.rosseland(rho.ravel(), (t2 * namelist(NML, 'mu_mol')).ravel()).reshape(rho.shape)
tau = rho * 1.5 * dx * namelist(NML, 'z_ave') * (1 - xhii) * kappa
tau_eff = tau.copy()
for axis in range(3):
    for shift in (-1, 1):
        tau_eff = np.minimum(tau_eff, np.roll(tau, shift, axis=axis))
f_expected = np.exp(-1 / tau_eff)
report.check('16^3 cells, one level', n ** 3 == data['x'].size and np.unique(data['level']).size == 1, n ** 3, 4096)
report.below('trapped fraction = exp(-1/min tau over 6 neighbours), max abs. error', np.max(np.abs(f_out - f_expected)), 1e-4)
less = np.exp(-1 / tau) - f_out > 0.05
thick = rho > 1e-15
surface = thick & ~np.all([np.roll(thick, s, axis=a) for a in range(3) for s in (-1, 1)], axis=0)
report.check('cells trapping less than with their own tau: the surface cells of the ball',
             np.array_equal(less, surface) and surface.sum() > 0, int(less.sum()), f'{int(surface.sum())} of {int(thick.sum())}')
mid = n // 2
x = (np.arange(n) + 0.5) / n
plot('ir-trapping-3d', [{'title': 'f_trap along x through the ball', 'xlabel': 'x [box]', 'ylabel': 'f_trap',
                         'curves': [(x, f_out[:, mid, mid], 'o', 'RAMSES-2'), (x, f_expected[:, mid, mid], '-', 'exp(-1/min tau)'),
                                    (x, np.exp(-1 / tau[:, mid, mid]), '--', 'own cell only')]},
                        {'title': 'f_trap in the plane z = 0.53', 'image': (f_out[:, :, mid].T, (0, 1, 0, 1))}],
     suptitle='IR trapping in 3D with the minimum optical depth of the 6 neighbours (RAMSES-2)')
report.finish()
