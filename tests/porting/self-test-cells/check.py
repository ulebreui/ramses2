"""self-test-cells: the runner and the output reader of the porting tests, on features RAMSES-2 already has.

A 1D periodic box of 32 cells, two uniform regions (x < 0.5: rho = 2, u = 0.5, P = 1.5; x > 0.5: rho = 1,
u = -0.25, P = 0.5) and an RT region in the left one (photon density 3, flux 0.4 c in code units), static gas
and no photon transport. The run uses two MPI processes, so that the 1D outputs are written to files.
Checks, on output_00001 (t = 0), through common.snapshot():
  * time 0, units and box length of the namelist; 32 cells at level 5, dx = 1/32, centres (i + 1/2)/32;
  * density, velocity and pressure of each region, under their RAMSES-2 names and the RAMSES-PL aliases
    ('pressure'); the ion fraction under 'xHII' and its alias 'scalar_00', in [0, 1];
  * the photon density 'photon_density_01' (alias of 'photon_flux_01', c N in code units) divided by the
    reduced c in code units, and the flux 'photon_flux_01_x' divided by the same, equal the namelist values
    inside the RT region; the photon density is below 1e-20 outside.
RAMSES-2 writes the outputs in single precision: relative tolerance 1e-6. No reference data.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import C_CGS, Report, namelist, plot, snapshot  # noqa: E402

NML = 'self-test-cells.nml'
RUN = Path('run_self-test-cells')
TOL = 1e-6
report = Report('self-test-cells: runner and output reader on a 1D state with RT')

data = snapshot(RUN, 1, rt=True)
report.close('time of output_00001', data['info']['time'], 0.0, rtol=0, atol=0)
for key, name in (('unit_d', 'units_density'), ('unit_t', 'units_time'), ('unit_l', 'units_length')):
    report.close(f'{key} = {name}', data[key], namelist(NML, name), rtol=1e-12)
report.close('boxlen', data['boxlen'], 1.0, rtol=1e-12)

order = np.argsort(data['x'])
x, dx, level = data['x'][order], data['dx'][order], data['level'][order]
ncell = 2 ** int(namelist(NML, 'levelmin'))
report.check('number of cells', x.size == ncell, x.size, ncell)
report.check('all cells at levelmin', np.all(level == namelist(NML, 'levelmin')), f'{level.min()}-{level.max()}', '')
report.below('cell centres - (i + 1/2) dx', np.max(np.abs(x - (np.arange(ncell) + 0.5) / ncell)), 1e-12)
report.below('sum of dx - boxlen', abs(dx.sum() - 1.0), 1e-12)

left = x < 0.5
for name, column in (('density', 'd_region'), ('velocity_x', 'u_region'), ('thermal_pressure', 'p_region'),
                     ('pressure', 'p_region')):
    expected = np.where(left, namelist(NML, column, 0), namelist(NML, column, 1))
    report.below(f'{name}: max relative error', np.max(np.abs(data[name][order] / expected - 1)), TOL)
xhii = data['xHII'][order]
report.check("ion fraction: 'scalar_00' is 'xHII'", np.array_equal(data['scalar_00'][order], xhii), '', '')
report.check('ion fraction in [0, 1]', np.all((xhii >= 0) & (xhii <= 1)), f'{xhii.min():.3g}-{xhii.max():.3g}', '')

rt_c = C_CGS * namelist(NML, 'rt_c_fraction') / (data['unit_l'] / data['unit_t'])     # reduced c, code units
n_rt = data['photon_density_01'][order] / rt_c
f_rt = data['photon_flux_01_x'][order] / rt_c
report.check("photon density: 'photon_density_01' is 'photon_flux_01'",
             np.array_equal(data['photon_density_01'], data['photon_flux_01']), '', '')
report.below('photon density / c in the RT region: max relative error',
             np.max(np.abs(n_rt[left] / namelist(NML, 'rt_n_region') - 1)), TOL)
report.below('photon flux / c in the RT region: max relative error',
             np.max(np.abs(f_rt[left] / namelist(NML, 'rt_u_region') - 1)), TOL)
report.below('photon density / c outside', np.max(n_rt[~left]), 1e-20)

plot('self-test-cells', [
    {'title': 'gas at t = 0', 'xlabel': 'x [box]', 'ylabel': 'code units',
     'curves': [(x, data['density'][order], 'o', 'density'), (x, data['pressure'][order], 's', 'pressure'),
                (x, data['velocity_x'][order], '^', 'velocity')]},
    {'title': 'radiation at t = 0', 'xlabel': 'x [box]', 'ylabel': 'code units / reduced c',
     'curves': [(x, n_rt, 'o', 'photon density'), (x, f_rt, 's', 'photon flux')]},
], suptitle='Self-test of the output reader: 1D state with an RT region')
report.finish()
