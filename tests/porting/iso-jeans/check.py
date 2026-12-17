"""iso-jeans: Jeans refinement with the isothermal sound speed below rho_star (iso_jeans).

A 1D box of five uniform slabs (densities 1e-12 to 3e-5 g/cm3, temperatures 1 K to 1e5 K) is refined at
t = 0 by the Jeans criterion alone (n_jeans = 4), with iso_jeans on and off. hydro/hydro_flag.f90 refines
a cell while n_jeans dx >= (pi c^2 / rho)^(1/2) (G = 1; pi of amr/constants.f90, 6.2831853/2 on this branch, acos(-1)
accepted on a port: each slab is at least 10% in Jeans length from a level boundary), with c^2 = gamma P / rho and, with iso_jeans and
rho < rho_star = 1e-5 g/cm3, c^2 = min(c^2, c_iso^2) (c_iso for Tp_jeans and mu_gas), replaced between
rho_iso = 1e-8 and rho_star by 10^[(log c^2 - (log c^2 - log c_iso) w)]^2, w = log(rho_star/rho) /
log(rho_star/rho_iso), in code units (the formula mixes c^2 and c, so the result depends on the units).
Checks, for each run and slab, away from the slab edges (refinement buffers):
  * every cell is at the level computed here from the output's density and pressure with that formula;
  * iso_jeans refines the warm low-density slab and the two interpolated slabs deeper than without it,
    and leaves the cold slab (T < Tp_jeans) and the dense slab (rho > rho_star) unchanged.
No reference data: the expected levels are exact.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import KB, MH, PI_VALUES, Report, namelist, plot, snapshot  # noqa: E402

RHO_ISO, RHO_STAR = 1e-8, 1e-5
report = Report('iso-jeans: Jeans refinement with the isothermal sound speed of iso_jeans')


def sound_speed2(rho, c2, iso, scale_d, scale_v, gamma, mu, tp):
    """Squared sound speed of hydro_flag.f90 (code units), for densities rho [code] and adiabatic c2."""
    out = np.array(c2, dtype=float)
    if not iso:
        return out
    iso_cs = np.sqrt(gamma * KB * tp / (mu * MH) / scale_v ** 2)
    for i, (r, c) in enumerate(zip(np.atleast_1d(rho), np.atleast_1d(c2))):
        if r * scale_d < RHO_STAR:
            out[i] = min(c, iso_cs ** 2)
            if r * scale_d > RHO_ISO:
                w = (np.log10(RHO_STAR) - np.log10(r * scale_d)) / (np.log10(RHO_STAR) - np.log10(RHO_ISO))
                out[i] = (10.0 ** (np.log10(c) - (np.log10(c) - np.log10(iso_cs)) * w)) ** 2
    return out


def expected_level(lam, levelmin, levelmax, n_jeans, boxlen):
    level = levelmin
    while level < levelmax and n_jeans * boxlen / 2 ** level >= lam:
        level += 1
    return level


found, panels, lines = {}, [], []
for name in ('on', 'off'):
    nml = f'iso-jeans-{name}.nml'
    data = snapshot(Path(f'run_iso-jeans-{name}'), 1)
    gamma, mu, tp = namelist(nml, 'gamma'), namelist(nml, 'mu_gas'), namelist(nml, 'Tp_jeans')
    scale_d, scale_v = data['unit_d'], data['unit_l'] / data['unit_t']
    iso = namelist(nml, 'iso_jeans') in (True, '.true.', 'T')
    levelmin, levelmax = int(namelist(nml, 'levelmin')), int(namelist(nml, 'levelmax'))
    centres = [namelist(nml, 'x_center', k) for k in range(5)]
    found[name] = []
    for k, centre in enumerate(centres):
        inner = np.abs(data['x'] - centre) < 0.05
        rho = data['density'][inner].mean()
        c2 = sound_speed2([rho], [gamma * data['pressure'][inner].mean() / rho], iso, scale_d, scale_v, gamma, mu, tp)[0]
        expected = {expected_level(np.sqrt(pi * c2 / rho), levelmin, levelmax, namelist(nml, 'jeans_refine'), 1.0)
                    for pi in PI_VALUES.values()}
        level = min(expected)
        levels = data['level'][inner]
        report.check(f'{name}: slab {k + 1} (rho = {rho * scale_d:.0e} g/cm3) at level {level}',
                     len(expected) == 1 and levels.min() == level and levels.max() == level,
                     f'levels {int(levels.min())}-{int(levels.max())}', level if len(expected) == 1 else f'{sorted(expected)}: depends on pi')
        found[name].append(level)
    order = np.argsort(data['x'])
    lines.append((data['x'][order], data['level'][order], '-' if iso else '--', f'iso_jeans={".true." if iso else ".false."}'))
    last = (data, gamma, mu, tp, scale_d, scale_v)

on, off = found['on'], found['off']
report.check('iso_jeans refines slabs 1, 3, 4 deeper, leaves slabs 2 and 5',
             on[0] > off[0] and on[2] > off[2] and on[3] > off[3] and on[1] == off[1] and on[4] == off[4],
             f'on {on}, off {off}', '')

data, gamma, mu, tp, scale_d, scale_v = last
rho_cgs = np.logspace(-12, -3, 400)
curves = []
for temp, style in ((1e5, '-'), (1e3, '-')):
    c2 = gamma * KB * temp / (mu * MH) / scale_v ** 2 * np.ones_like(rho_cgs)
    for iso in (True, False):
        curves.append((rho_cgs, sound_speed2(rho_cgs / scale_d, c2, iso, scale_d, scale_v, gamma, mu, tp) * scale_v ** 2,
                       style if iso else ':', f'T = {temp:.0e} K, iso_jeans {"on" if iso else "off"}'))
panels.append({'title': 'refinement level at t = 0', 'xlabel': 'x [box]', 'ylabel': 'level', 'curves': lines})
panels.append({'title': 'sound speed of the Jeans criterion', 'xlabel': 'rho [g/cm3]', 'ylabel': 'c^2 [cm2/s2]',
               'logx': True, 'logy': True,
               'curves': curves + [([RHO_ISO] * 2, [1e6, 1e14], 'k:', 'rho_iso, rho_star'), ([RHO_STAR] * 2, [1e6, 1e14], 'k:', None)]})
plot('iso-jeans', panels, suptitle='Jeans refinement with iso_jeans (n_jeans = 4)')
report.finish()
