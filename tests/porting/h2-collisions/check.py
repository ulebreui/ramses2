"""h2-collisions: the H2 collisional processes of the non-equilibrium chemistry, on (RAMSES-2) and off (RAMSES-PL).

neq_H2_collisions=.false. zeroes the rate tables of H2 collisional dissociation (by HI and H2), three-body H2
formation and H2 line cooling (coolrates_module), as the thermochemistry of RAMSES-PL. Uniform, static, periodic
gas, nH = 1e10 cm-3, xHII = 1e-12, no metals or dust, four runs:
  * cooling-on, molecular gas (xHI = 1e-3, xH2 = 0.4995) at T = 3000 K: T/mu follows the H2 line cooling of
    coolrates_module,
        dT2/dt = -X_H / (1.5 nH kB) [Lambda_H2HI(T) nH2 nHI + Lambda_H2H2(T) nH2^2],   T = mu T2,
    integrated here with the formulas of comp_table_rates (error / T2(0) <= 1e-2), and xH2 does not change
    (dissociation is 1e-10 per time unit at 3000 K);
  * cooling-off: T/mu and the fractions stay at their initial values (1e-6);
  * dissociation-on, atomic gas (xHI = 0.998, xH2 = 1e-3) at a fixed T = 5000 K (neq_Tconst): xH2 follows
        dxH2/dt = beta_3B nH^2 xHI^2 (xHI + xH2/8) - (beta_H2HI xHI + beta_H2H2 xH2) nH xH2,
        xHI = 1 - 2 xH2 - xHII,
    (error <= 1e-2 of the initial xH2; the implicit first-order update of neq_cooling_module decays about 1.5 %
    slower) down to its equilibrium beta_3B nH / beta_H2HI (2.3e-7; absolute 3e-8: xH2 = (1 - xHI - xHII)/2 is
    read from the single-precision xHI, whose step near 1 is 6e-8);
  * dissociation-off: the fractions stay at their initial values (1e-6).
The runs are uniform: every check also requires the same state in all cells (single-precision outputs).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import KB, Report, namelist, output_numbers, plot, snapshot, temperature_over_mu  # noqa: E402

report = Report('h2-collisions: H2 collisional dissociation, three-body formation and cooling, on and off')


def beta_h2hi(T):
    """Collisional dissociation of H2 by HI (Dove & Mandy 1986) [cm3 s-1]."""
    return 7.073e-19 * T ** 2.012 * np.exp(-5.179e4 / T) / (1 + 2.130e-5 * T) ** 3.512


def beta_h2h2(T):
    """Collisional dissociation of H2 by H2 (Martin, Keogh & Mandy 1998) [cm3 s-1]."""
    return 5.996e-30 * T ** 4.1881 * np.exp(-5.466e4 / T) / (1 + 6.761e-6 * T) ** 5.6881


def beta_3b(T):
    """Three-body H2 formation 3H -> H2 + H (Forrey 2013) [cm6 s-1]."""
    return 6e-32 * T ** -0.25 + 2e-31 * T ** -0.5


def gamma_hi(T, J):
    T3 = T / 1e3
    return (0.33 + 0.9 * np.exp(-((J - 3.5) / 0.9) ** 2)) * (1e-11 * np.sqrt(T3) / (1 + 60 * T3 ** -4) + 1e-12 * T3)


def gamma_h2(T, J):
    T3 = T / 1e3
    return 0.276 * J ** 2 * np.exp(-(J / 3.18) ** 1.7) * (3.3e-12 + 6.6e-12 * T3)


def cooling_h2(T):
    """H2 line cooling with HI and with H2 (Hollenbach & McKee 1979, Halle & Combes 2012) [erg cm3 s-1]."""
    left, right = 1.25 * np.exp(-170 / T) * 2.35e-14, 1.75 * np.exp(-505 / T) * 6.97e-14
    lowr_hi = left * gamma_hi(T, 2.) + right * gamma_hi(T, 3.)
    lowr_h2 = left * gamma_h2(T, 2.) + right * gamma_h2(T, 3.)
    lowv_hi = (np.exp(-5860 / T) * 8.09e-13 * 1e-12 * np.sqrt(T) * np.exp(-1e3 / T)
               + np.exp(-11720 / T) * 1.6e-12 * 1.6e-12 * np.sqrt(T) * np.exp(-(400 / T) ** 2))
    lowv_h2 = np.exp(-5860 / T) * 8.09e-13 * 1.4e-12 * np.sqrt(T) * np.exp(-1.2e4 / (T + 1.2e3))
    return lowr_hi + lowv_hi, lowr_h2 + lowv_h2


def series(case):
    """Times [s] and cell-averaged T/mu, xHI, xHII of a run; checks that the cells agree."""
    run = Path(f'run_h2-{case}')
    nml = f'h2-{case}.nml'
    times, t2, xhi, xhii, spread = [], [], [], [], 0.0
    for iout in output_numbers(run):
        data = snapshot(run, iout)
        temp = temperature_over_mu(data, namelist(nml, 'gamma'))
        times.append(data['info']['time'] * namelist(nml, 'units_time'))
        t2.append(np.mean(temp))
        xhi.append(np.mean(data['xHI']))
        xhii.append(np.mean(data['xHII']))
        spread = max(spread, np.ptp(temp) / np.mean(temp), np.ptp(data['xHI']), np.ptp(data['xHII']))
    nh = namelist(nml, 'units_density') * namelist(nml, 'X_H') / 1.6605390e-24
    return np.array(times), np.array(t2), np.array(xhi), np.array(xhii), spread, nh


panels = []

# Cooling at free temperature ------------------------------------------------------------------------------
t, t2, xhi, xhii, spread, nh = series('cooling-on')
xh2 = (1 - xhi - xhii) / 2
mu = 1 / (0.5 + 0.5 * xhi[0] + 1.5 * xhii[0])        # X_H = 1


def cooling_rate(_, y):
    lam_hi, lam_h2 = cooling_h2(mu * y[0])
    return [-(lam_hi * xh2[0] * xhi[0] + lam_h2 * xh2[0] ** 2) * nh / (1.5 * KB)]


model = solve_ivp(cooling_rate, (t[0], t[-1]), [t2[0]], t_eval=t, method='LSODA', rtol=1e-10, atol=1e-8)
report.below('cooling-on: cells identical (max spread)', spread, 1e-6)
report.below('cooling-on: T/mu follows the H2 line cooling (error / T2(0))', np.max(np.abs(t2 - model.y[0])) / t2[0], 1e-2)
report.above('cooling-on: T/mu has dropped (1 - T2_end/T2(0))', 1 - t2[-1] / t2[0], 0.5)
report.below('cooling-on: xH2 unchanged (relative)', np.max(np.abs(xh2 / xh2[0] - 1)), 1e-6)
tu = t / namelist('h2-cooling-on.nml', 'units_time')
curves = [(tu, t2, 'o', 'on (RAMSES-2)'), (tu, model.y[0], '-', 'H2 line cooling')]

t, t2, xhi, xhii, spread, nh = series('cooling-off')
report.below('cooling-off: cells identical (max spread)', spread, 1e-6)
report.below('cooling-off: T/mu constant (relative)', np.max(np.abs(t2 / t2[0] - 1)), 1e-6)
report.below('cooling-off: xHI constant (relative)', np.max(np.abs(xhi / xhi[0] - 1)), 1e-6)
curves.append((t / namelist('h2-cooling-off.nml', 'units_time'), t2, 's', 'off (neq_H2_collisions=.false.)'))
panels.append({'title': 'H2 line cooling, nH = 1e10 cm-3', 'xlabel': 't [10 s]', 'ylabel': 'T/mu [K]',
               'curves': curves})

# Dissociation at fixed temperature ----------------------------------------------------------------------------
t, t2, xhi, xhii, spread, nh = series('dissociation-on')
xh2 = (1 - xhi - xhii) / 2
temp = namelist('h2-dissociation-on.nml', 'neq_Tconst')
b_hi, b_h2, b_3b = beta_h2hi(temp), beta_h2h2(temp), beta_3b(temp)


def dissociation_rate(_, y):
    x = y[0]
    x_hi = 1 - 2 * x - xhii[0]
    return [b_3b * nh ** 2 * x_hi ** 2 * (x_hi + x / 8) - (b_hi * x_hi + b_h2 * x) * nh * x]


model = solve_ivp(dissociation_rate, (t[0], t[-1]), [xh2[0]], t_eval=t, method='LSODA', rtol=1e-10, atol=1e-14)
x_eq = b_3b * nh * (1 - xhii[0]) ** 2 / b_hi          # three-body formation = dissociation by HI, xHI ~ 1
report.below('dissociation-on: cells identical (max spread)', spread, 1e-6)
report.below('dissociation-on: xH2 follows dissociation and 3-body formation (error / xH2(0))',
             np.max(np.abs(xh2 - model.y[0])) / xh2[0], 1e-2)
report.close('dissociation-on: final xH2 = equilibrium', xh2[-1], x_eq, rtol=0, atol=3e-8)
tu = t / namelist('h2-dissociation-on.nml', 'units_time')
curves = [(tu, xh2, 'o', 'on (RAMSES-2)'), (tu, model.y[0], '-', 'dissociation + 3-body formation'),
          (tu, np.full(tu.size, x_eq), ':', 'equilibrium')]

t, t2, xhi, xhii, spread, nh = series('dissociation-off')
xh2 = (1 - xhi - xhii) / 2
report.below('dissociation-off: cells identical (max spread)', spread, 1e-6)
report.below('dissociation-off: xH2 constant (relative)', np.max(np.abs(xh2 / xh2[0] - 1)), 1e-6)
report.below('dissociation-off: xHI constant (relative)', np.max(np.abs(xhi / xhi[0] - 1)), 1e-6)
curves.append((t / namelist('h2-dissociation-off.nml', 'units_time'), xh2, 's', 'off (neq_H2_collisions=.false.)'))
panels.append({'title': f'H2 dissociation at T = {temp:.0f} K (neq_Tconst)', 'xlabel': 't [2e5 s]',
               'ylabel': 'xH2', 'logy': True, 'curves': curves})

plot('h2-collisions', panels, ncol=2, suptitle='H2 collisional processes on (RAMSES-2) and off (neq_H2_collisions=.false.)')
report.finish()
