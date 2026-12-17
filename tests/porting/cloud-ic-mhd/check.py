"""cloud-ic-mhd: initial conditions INIT=CLOUD in an MHD build.

Run cloud-ic-mhd: the cloud of cloud-ic (1 Msun, cont = 10, ff_sct = 0.35, ff_rt = 0.1, delta_rho = 0.1) with
ff_act = 0. Checks, on output_00001 (t = 0): the parameters printed by the code equal the formulas (1e-12); the
density, pressure and velocity of every cell equal the formulas (1e-6, single-precision outputs); the magnetic
field is zero.
Run cloud-ic-mhd-field (input check): ff_act = 0.1 stops the run with 'INIT=CLOUD sets no magnetic field yet'
(the field of the cloud of RAMSES-PL is not ported).
No reference data: the expected fields are exact.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report, cloud_expected, plot, snapshot  # noqa: E402

report = Report('cloud-ic-mhd: INIT=CLOUD in an MHD build')
run = Path('run_cloud-ic-mhd')
data = snapshot(run, 1)
par, exp = cloud_expected('cloud-ic-mhd.nml', data, (run / 'run.log').read_text(errors='replace'))
for key, value in par['printed'].items():
    report.close(f'{key} printed by the code', value, par[key], rtol=1e-12)
report.below('density: max relative error', np.max(np.abs(data['density'] / exp['rho'] - 1)), 1e-6)
report.below('pressure: max relative error', np.max(np.abs(data['pressure'] / exp['pressure'] - 1)), 1e-6)
vscale = par['omega'] * par['zeta'] * par['r_0']
report.below('velocity: max error / (omega zeta r_0)',
             max(np.max(np.abs(data[f'velocity_{c}'] - v)) for c, v in zip('xyz', exp['vel'])) / vscale, 1e-6)
fields = sorted(k for k in data if '/' not in k and 'magnetic_field' in k)
report.check('magnetic field written', len(fields) >= 3, ', '.join(fields), '')
report.below('magnetic field: max |B|', max(np.max(np.abs(data[k])) for k in fields) if fields else np.inf, 0.0)

log = Path('run_cloud-ic-mhd-field/run.log').read_text(errors='replace')
found = 'INIT=CLOUD sets no magnetic field yet' in log
report.check('cloud-ic-mhd-field (ff_act = 0.1): the run stops with the input error', found,
             'message found' if found else 'message not found', '')

radius = np.sqrt(exp['eli'])
plot('cloud-ic-mhd', [
    {'title': 'density against r / r_0 (MHD build, no field)', 'xlabel': 'r / r_0', 'ylabel': 'rho / rho_c', 'logy': True,
     'curves': [(radius, data['density'] / par['d_c'], '.', 'RAMSES-2 cells'), (radius, exp['rho'] / par['d_c'], 'k,', 'formula')]},
], suptitle='Cloud initial conditions in an MHD build')
report.finish()
