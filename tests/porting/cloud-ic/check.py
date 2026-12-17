"""cloud-ic: initial conditions INIT=CLOUD with the m = 2 density perturbation delta_rho.

A 1 Msun core, rho = rho_c / (1 + r^2/r_0^2) (1 + delta_rho cos 2 phi), phi = atan2(z, x cos theta - y sin theta),
out to r = zeta r_0 (zeta = (cont - 1)^(1/2)), in a medium of density rho_c / cont / 10; pressure rho c_s^2, at
least that of the warm neutral medium P_WNM (P_WNM / 0.8 outside); rotation omega about the axis
(cos theta, sin theta, 0), theta = theta_mag. r_0, rho_c, the box length and omega follow from mass_c, cont, ff_sct
and ff_rt (hydro/condinit.f90, cloud_core). RAMSES-2 uses acos(-1); RAMSES-PL used 6.2831853/2: the formulas use
the value whose box length is closest to the printed one (the two differ by 2e-9). Checks, on output_00001 (t = 0):
  * r_0, rho_c, zeta, the box length and mass_sph = rho_c / cont (boxlen / 2^levelmin)^3 (mass refinement
    criterion) printed by the code (double precision) equal the formulas (relative error <= 1e-12);
  * density, pressure and velocity of every cell equal the formulas (relative error <= 1e-6: RAMSES-2 writes
    single precision; 1e-12 in RAMSES-PL);
  * the m = 2 amplitude fitted over the core cells equals delta_rho (absolute error <= 1e-6).
Run cloud-ic-turb (not in RAMSES-PL): rotation axis at theta_mag = 30 degrees and turbulence (ff_vct = 0.3) from
the 8^3 field of init_turb.data, scaled so that its density-weighted rms velocity in the core is ff_vct r_0 / t_ff.
Checks: the scale factor printed by the code; the velocity of every cell (nearest point of the field, minus its
mean, times the factor, plus the rotation about the tilted axis) and the density (m = 2 term about that axis)
recomputed here (errors <= 1e-6). These check the two fixes of the port: the angle of the rotation axis
in radians and the normalisation of the turbulence (both absent from RAMSES-PL).
Run cloud-ic-cont (input check): cont = 1 stops the run with 'INIT=CLOUD needs cont>1'.
No reference data: the expected fields are exact.
"""
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import LOG_FLOAT, Report, cloud_expected, namelist, plot, snapshot  # noqa: E402

report = Report('cloud-ic: INIT=CLOUD with the m = 2 perturbation delta_rho')
panels = []
for name in ('cloud-ic', 'cloud-ic-turb'):
    nml = f'{name}.nml'
    run = Path(f'run_{name}')
    data = snapshot(run, 1)
    log = (run / 'run.log').read_text(errors='replace')
    par, exp = cloud_expected(nml, data, log)
    report.check(f'{name}: pi of the run: {par["pi_name"]}', True)
    for key, value in par['printed'].items():
        report.close(f'{name}: {key} printed by the code', value, par[key], rtol=1e-12)
    report.below(f'{name}: density: max relative error', np.max(np.abs(data['density'] / exp['rho'] - 1)), 1e-6)
    report.below(f'{name}: pressure: max relative error', np.max(np.abs(data['pressure'] / exp['pressure'] - 1)), 1e-6)
    vscale = max(par['omega'] * par['zeta'] * par['r_0'], max(np.max(np.abs(v)) for v in exp['vel']))
    report.below(f'{name}: velocity: max error / max speed',
                 max(np.max(np.abs(data[f'velocity_{c}'] - v)) for c, v in zip('xyz', exp['vel'])) / vscale, 1e-6)
    core, eli, phi = exp['core'], exp['eli'], exp['phi']
    modulation = data['density'][core] * (1 + eli[core]) / par['d_c'] - 1
    amplitude = np.sum(modulation * np.cos(2 * phi[core])) / np.sum(np.cos(2 * phi[core]) ** 2)
    report.close(f'{name}: m = 2 amplitude fitted over the core cells', amplitude, namelist(nml, 'delta_rho'),
                 rtol=0, atol=1e-6)
    if par['vfac']:
        printed = float(re.search(rf'CLOUD: init_turb.data n=\d+, v_rms=\s*{LOG_FLOAT}, factor=\s*{LOG_FLOAT}', log).group(2))
        report.close(f'{name}: turbulence scale factor printed by the code', printed, par['vfac'], rtol=1e-5)

    if name == 'cloud-ic':
        dx = data['dx'].min()
        n = int(round(par['boxlen'] / dx))
        x, y, z = exp['x'], exp['y'], exp['z']
        plane = np.abs(y - 0.5 * dx) < 0.25 * dx
        image = np.full((n, n), np.nan)
        image[np.floor((z[plane] + 0.5 * par['boxlen']) / dx).astype(int),
              np.floor((x[plane] + 0.5 * par['boxlen']) / dx).astype(int)] = np.log10(data['density'][plane])
        radius = np.sqrt(eli)
        order = np.argsort(radius)
        delta = namelist(nml, 'delta_rho')
        panels += [{'title': 'log10 rho in the plane y = dx/2 (x horizontal, z vertical)', 'xlabel': 'x [box]',
                    'ylabel': 'z [box]', 'image': (image, (0, 1, 0, 1)), 'clabel': 'log10 rho [code]'},
                   {'title': 'density against r / r_0', 'xlabel': 'r / r_0', 'ylabel': 'rho / rho_c', 'logy': True,
                    'curves': [(radius, data['density'] / par['d_c'], '.', 'RAMSES-2 cells'),
                               (radius[order], np.where(core, (1 + delta) / (1 + eli), np.nan)[order], 'k-',
                                '(1 +/- delta_rho) / (1 + r^2/r_0^2)'),
                               (radius[order], np.where(core, (1 - delta) / (1 + eli), np.nan)[order], 'k-', None)]},
                   {'title': 'm = 2 modulation of the core cells', 'xlabel': 'phi = atan2(z, x) [rad]',
                    'ylabel': 'rho (1 + r^2/r_0^2) / rho_c - 1',
                    'curves': [(phi[core], modulation, '.', 'RAMSES-2 cells'),
                               (np.linspace(-np.pi, np.pi, 200), delta * np.cos(2 * np.linspace(-np.pi, np.pi, 200)),
                                'k-', 'delta_rho cos 2 phi')]}]
    else:
        speeds = np.concatenate([data[f'velocity_{c}'] for c in 'xyz'])
        panels.append({'title': 'cloud-ic-turb: velocity components of every cell', 'xlabel': 'expected [code]',
                       'ylabel': 'RAMSES-2 [code]',
                       'curves': [(np.concatenate(exp['vel']), speeds, '.', 'cells (vx, vy, vz)'),
                                  ([speeds.min(), speeds.max()], [speeds.min(), speeds.max()], 'k-', 'y = x')]})

log = Path('run_cloud-ic-cont/run.log').read_text(errors='replace')
report.check('cloud-ic-cont (cont = 1): the run stops with the input error', 'INIT=CLOUD needs cont>1' in log,
             'message found' if 'INIT=CLOUD needs cont>1' in log else 'message not found', '')

plot('cloud-ic', panels, ncol=2, suptitle='Cloud initial conditions, delta_rho = 0.1 (second run: tilted axis, turbulence)')
report.finish()
