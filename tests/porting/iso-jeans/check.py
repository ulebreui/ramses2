"""iso-jeans: Jeans refinement of RAMSES-PL (iso_jeans), with the fixed transition, and jeans_adiabatic.

A 1D box of uniform slabs is refined at t = 0 by the Jeans criterion alone (n_jeans = 4): poisson/poisson_flag.f90
refines a cell while n_jeans dx >= (pi c^2 / rho)^(1/2) (G = 1; pi = acos(-1), the truncated pi of RAMSES-PL also
accepted: each slab is at least 10% in Jeans length from a level boundary), with
  * the RAMSES-2 default c^2 = P/rho;
  * jeans_adiabatic (or iso_jeans): c^2 = gamma P/rho, as RAMSES-PL;
  * iso_jeans, below rho_star = 1e-5 g/cm3: c^2 at most c_iso^2 = gamma kB Tp_jeans/(mu_mol mH), fully below
    rho_iso = 1e-8 g/cm3; between rho_iso and rho_star, log c^2 goes linearly in log rho from min(c^2, c_iso^2) at
    rho_iso to c^2 at rho_star. (RAMSES-PL interpolated log c^2 against log c_iso, which depends on the units and
    jumps at rho_star: fixed in the port.)
Runs: on (iso_jeans) and off (jeans_adiabatic) on the five slabs of RAMSES-PL (1e-12 to 3e-5 g/cm3, 1 K to 1e5 K),
default (P/rho) on the same slabs, transition (iso_jeans) on three slabs: cold gas between rho_iso and rho_star,
and warm gas just below and just above rho_star.
Checks, for each run and slab, away from the slab edges (refinement buffers):
  * every cell is at the level computed here from the output's density and pressure;
  * iso_jeans refines the warm low-density slab and the two interpolated slabs deeper than without it, and leaves
    the cold slab (T < Tp_jeans) and the dense slab (rho > rho_star) unchanged;
  * off gives the levels of the RAMSES-PL run; on those of RAMSES-PL but in the interpolated slabs (the fix);
  * jeans_adiabatic acts: the default P/rho refines the two slabs on a level boundary one level deeper;
  * transition: the cold slab keeps its own sound speed (interpolating to c_iso^2 would refine it one level less),
    and the slabs on both sides of rho_star are at the same level (RAMSES-PL: 17 and 14).
No reference data: the expected levels are exact.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import KB, MH, PI_VALUES, Report, namelist, plot, snapshot  # noqa: E402

RHO_ISO, RHO_STAR = 1e-8, 1e-5
RAMSES_PL = {'on': [9, 10, 16, 17, 15], 'off': [7, 10, 10, 13, 15]}      # check.log of the RAMSES-PL dev branch
report = Report('iso-jeans: Jeans refinement of RAMSES-PL (iso_jeans, jeans_adiabatic)')


def flag(nml, name):
    try:
        return namelist(nml, name) in (True, '.true.', 'T')
    except KeyError:
        return False


def sound_speed2(rho, p, nml, scale_d, scale_v, to_ciso=False):
    """Squared sound speed of poisson_flag.f90 (code units) for density rho and pressure p [code]; with to_ciso,
    the transition goes to c_iso^2 instead of min(c^2, c_iso^2) (for comparison only)."""
    gamma, iso = namelist(nml, 'gamma'), flag(nml, 'iso_jeans')
    c2 = (gamma if iso or flag(nml, 'jeans_adiabatic') else 1.0) * p / rho
    if iso and rho * scale_d < RHO_STAR:
        ciso2 = gamma * KB * namelist(nml, 'Tp_jeans') / (namelist(nml, 'mu_mol') * MH) / scale_v ** 2
        cap = ciso2 if to_ciso else min(c2, ciso2)
        if rho * scale_d <= RHO_ISO:
            c2 = min(c2, ciso2)
        else:
            w = np.log(RHO_STAR / (rho * scale_d)) / np.log(RHO_STAR / RHO_ISO)
            c2 = c2 * (cap / c2) ** w
    return c2


def expected_level(c2, rho, nml):
    levelmin, levelmax = int(namelist(nml, 'levelmin')), int(namelist(nml, 'levelmax'))
    found = set()
    for pi in PI_VALUES.values():
        level, lam = levelmin, np.sqrt(pi * c2 / rho)
        while level < levelmax and namelist(nml, 'jeans_refine') / 2 ** level >= lam:
            level += 1
        found.add(level)
    return found


found, lines = {}, []
for run in ('on', 'off', 'default', 'transition'):
    nml = f'iso-jeans-{run}.nml'
    data = snapshot(Path(f'run_iso-jeans-{run}'), 1)
    scale_d, scale_v = data['unit_d'], data['unit_l'] / data['unit_t']
    nslab = int(namelist(nml, 'nregion'))
    found[run] = []
    for k in range(nslab):
        inner = np.abs(data['x'] - namelist(nml, 'x_center', k)) < 0.05
        rho, p = data['density'][inner].mean(), data['pressure'][inner].mean()
        expected = expected_level(sound_speed2(rho, p, nml, scale_d, scale_v), rho, nml)
        level = min(expected)
        levels = data['level'][inner]
        report.check(f'{run}: slab {k + 1} (rho = {rho * scale_d:.3g} g/cm3) at level {level}',
                     len(expected) == 1 and levels.min() == level and levels.max() == level,
                     f'levels {int(levels.min())}-{int(levels.max())}', level if len(expected) == 1 else f'{sorted(expected)}: depends on pi')
        found[run].append(level)
        if run == 'transition' and k == 0:
            other = min(expected_level(sound_speed2(rho, p, nml, scale_d, scale_v, to_ciso=True), rho, nml))
            report.check('transition: cold slab at its own sound speed, one level deeper than with c_iso^2',
                         level == other + 1, f'{level} vs {other}', '')
    order = np.argsort(data['x'])
    if run != 'transition':
        lines.append((data['x'][order], data['level'][order], {'on': '-', 'off': '--', 'default': ':'}[run], run))
    else:
        transition = (data['x'][order], data['level'][order])

on, off, default = found['on'], found['off'], found['default']
report.check('iso_jeans refines slabs 1, 3, 4 deeper, leaves slabs 2 and 5',
             on[0] > off[0] and on[2] > off[2] and on[3] > off[3] and on[1] == off[1] and on[4] == off[4],
             f'on {on}, off {off}', '')
report.check('off: levels of the RAMSES-PL run', off == RAMSES_PL['off'], off, RAMSES_PL['off'])
report.check('on: levels of the RAMSES-PL run but in the interpolated slabs 3, 4 (fixed transition)',
             [on[i] for i in (0, 1, 4)] == [RAMSES_PL['on'][i] for i in (0, 1, 4)] and on[2:4] != RAMSES_PL['on'][2:4],
             on, f"RAMSES-PL {RAMSES_PL['on']}")
report.check('jeans_adiabatic acts: P/rho refines slabs 2 and 3 one level deeper, others equal',
             [d - o for d, o in zip(default, off)] == [0, 1, 1, 0, 0], f'default {default}, off {off}', '')
report.check('transition: same level just below and just above rho_star (RAMSES-PL: 17, 14)',
             found['transition'][1] == found['transition'][2], found['transition'][1:], '')

nml = 'iso-jeans-on.nml'
data = snapshot(Path('run_iso-jeans-on'), 1)
scale_d, scale_v = data['unit_d'], data['unit_l'] / data['unit_t']
rho_cgs = np.logspace(-12, -3, 400)
curves = []
for temp in (1e5, 1e3, 2.0):
    p_over_rho = KB * temp / namelist(nml, 'mu_mol') / MH / scale_v ** 2
    for name in ('iso-jeans-on.nml', 'iso-jeans-default.nml'):
        c2 = [sound_speed2(r / scale_d, p_over_rho * r / scale_d, name, scale_d, scale_v) * scale_v ** 2 for r in rho_cgs]
        curves.append((rho_cgs, c2, '-' if 'on' in name else ':', f'T = {temp:g} K, {"iso_jeans" if "on" in name else "P/rho"}'))
panels = [{'title': 'refinement level at t = 0', 'xlabel': 'x [box]', 'ylabel': 'level', 'curves': lines},
          {'title': 'transition run: cold, below and above rho_star', 'xlabel': 'x [box]', 'ylabel': 'level',
           'curves': [(transition[0], transition[1], '-', 'iso_jeans')]},
          {'title': 'sound speed of the Jeans criterion', 'xlabel': 'rho [g/cm3]', 'ylabel': 'c^2 [cm2/s2]',
           'logx': True, 'logy': True,
           'curves': curves + [([RHO_ISO] * 2, [1e5, 1e14], 'k:', 'rho_iso, rho_star'), ([RHO_STAR] * 2, [1e5, 1e14], 'k:', None)]}]
plot('iso-jeans', panels, ncol=3, suptitle='Jeans refinement with iso_jeans (n_jeans = 4), RAMSES-2')
report.finish()
