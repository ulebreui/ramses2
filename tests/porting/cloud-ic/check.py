"""cloud-ic: initial conditions condinit_kind='cloud' with the m = 2 density perturbation delta_rho.

A 1 Msun core, rho = rho_c / (1 + r^2/r_0^2) (1 + delta_rho cos 2 phi), phi = atan2(z, x cos theta - y sin theta),
out to r = zeta r_0 (zeta = (cont - 1)^(1/2)), in a medium of density rho_c / cont / 10; pressure rho c_s^2, at
least that of the warm neutral medium P_WNM (P_WNM / 0.8 outside); rotation omega about the x axis
(thet_mag = 0). r_0, rho_c, the box length and omega follow from mass_c, cont, ff_sct and ff_rt
(hydro/condinit_cloud.f90). This branch takes pi from amr/constants.f90 (6.2831853/2), a port may use acos(-1):
the formulas use the value whose box length is closest to the printed one (the two differ by 2e-9). Checks, on the
output at t = 0:
  * r_0, rho_c and the box length printed by the code equal the formulas (relative error <= 1e-12);
  * density, pressure and velocity of every cell equal the formulas (relative error <= 1e-12);
  * the m = 2 amplitude fitted over the core cells equals delta_rho (absolute error <= 1e-12).
No reference data: the expected fields are exact.
"""
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import PI_VALUES, Report, cloud_parameters, namelist, plot, snapshot  # noqa: E402

NML = 'cloud-ic.nml'
RUN = Path('run_cloud-ic')
report = Report("cloud-ic: condinit_kind='cloud' with the m = 2 perturbation delta_rho")

data = snapshot(RUN, 1)
get = lambda name: namelist(NML, name)  # noqa: E731
log = (RUN / 'run.log').read_text(errors='replace')
printed = {key: float(re.search(pattern + r'\s+(\S+)', log).group(1).replace('D', 'E'))
           for key, pattern in (('r_0', r'inner radius \(pc\)'), ('d_c', r'peak density \(cc\)'),
                                ('boxlen', r'boxlen \(code units\)'))}
candidates = {name: cloud_parameters(get('mass_c'), get('cont'), get('rap'), get('ff_sct'), get('ff_rt'), get('bl_fac'),
                                     get('T_eos') / get('mu_gas'), data['unit_d'], data['unit_l'], data['unit_t'], pi=value)
              for name, value in PI_VALUES.items()}
pi_name = min(candidates, key=lambda name: abs(candidates[name]['boxlen'] / printed['boxlen'] - 1))
par = candidates[pi_name]
report.check(f'pi of the run: {pi_name}', True)
for key, value in printed.items():
    report.close(f'{key} printed by the code', value, par[key], rtol=1e-12)

delta, theta = get('delta_rho'), np.radians(get('thet_mag'))
cont, rap, zeta, r_0, d_c, cs, omega = get('cont'), get('rap'), par['zeta'], par['r_0'], par['d_c'], par['cs'], par['omega']
x, y, z = (data[k] - 0.5 * par['boxlen'] for k in ('x', 'y', 'z'))
eli = (x / r_0) ** 2 + (y / r_0) ** 2 + (z / (r_0 * rap)) ** 2
core = eli <= zeta ** 2
phi = np.arctan2(z, np.cos(theta) * x - np.sin(theta) * y)
rho = np.where(core, d_c / (1 + eli) * (1 + delta * np.cos(2 * phi)), d_c / cont / 10.0)
# P_WNM = 8000 K / scale_T2 * 0.5 cm-3 / scale_nH, scale_nH = X / m_H * unit_d (X = 0.76)
scale_nh = 0.76 / 1.6605390e-24 * data['unit_d']
p_wnm = 8000.0 / par['scale_t2'] * 0.5 / scale_nh
pressure = np.where(core, np.maximum(rho * cs ** 2, p_wnm), np.maximum(rho * cs ** 2, p_wnm / 0.8))
spin = (x / r_0) ** 2 + (y / r_0) ** 2 + (z / r_0) ** 2 < (zeta * rap) ** 2
vx = np.where(spin, -omega * z * np.sin(get('thet_mag')), 0.0)
vy = np.where(spin, omega * z * np.cos(get('thet_mag')), 0.0)
vz = np.where(spin, omega * (x * np.sin(get('thet_mag')) - y * np.cos(get('thet_mag'))), 0.0)

report.below('density: max relative error', np.max(np.abs(data['density'] / rho - 1)), 1e-12)
report.below('pressure: max relative error', np.max(np.abs(data['pressure'] / pressure - 1)), 1e-12)
vscale = omega * zeta * r_0
report.below('velocity: max error / (omega zeta r_0)',
             max(np.max(np.abs(data[f'velocity_{c}'] - v)) for c, v in (('x', vx), ('y', vy), ('z', vz))) / vscale, 1e-12)
modulation = data['density'][core] * (1 + eli[core]) / d_c - 1
amplitude = np.sum(modulation * np.cos(2 * phi[core])) / np.sum(np.cos(2 * phi[core]) ** 2)
report.close('m = 2 amplitude fitted over the core cells', amplitude, delta, rtol=0, atol=1e-12)

dx = data['dx'].min()
n = int(round(par['boxlen'] / dx))
plane = np.abs(y - 0.5 * dx) < 0.25 * dx
image = np.full((n, n), np.nan)
image[np.floor((z[plane] + 0.5 * par['boxlen']) / dx).astype(int), np.floor((x[plane] + 0.5 * par['boxlen']) / dx).astype(int)] = \
    np.log10(data['density'][plane])
radius = np.sqrt(eli)
order = np.argsort(radius)
panels = [{'title': 'log10 rho in the plane y = dx/2 (x horizontal, z vertical)', 'xlabel': 'x [box]', 'ylabel': 'z [box]',
           'image': (image, (0, 1, 0, 1)), 'clabel': 'log10 rho [code]'},
          {'title': 'density against r / r_0', 'xlabel': 'r / r_0', 'ylabel': 'rho / rho_c', 'logy': True,
           'curves': [(radius, data['density'] / d_c, '.', 'RAMSES cells'),
                      (radius[order], np.where(core, (1 + delta) / (1 + eli), np.nan)[order], 'k-', '(1 +/- delta_rho) / (1 + r^2/r_0^2)'),
                      (radius[order], np.where(core, (1 - delta) / (1 + eli), np.nan)[order], 'k-', None)]},
          {'title': 'm = 2 modulation of the core cells', 'xlabel': 'phi = atan2(z, x) [rad]', 'ylabel': 'rho (1 + r^2/r_0^2) / rho_c - 1',
           'curves': [(phi[core], modulation, '.', 'RAMSES cells'),
                      (np.linspace(-np.pi, np.pi, 200), delta * np.cos(2 * np.linspace(-np.pi, np.pi, 200)), 'k-', 'delta_rho cos 2 phi')]}]
plot('cloud-ic', panels, ncol=3, suptitle=f"Cloud initial conditions, delta_rho = {delta:g}")
report.finish()
