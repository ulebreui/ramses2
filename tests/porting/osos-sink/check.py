"""osos-sink: One Sink One Star feedback: Hosokawa luminosities, manual photon rates and jets.

Run radiation: two pre-existing sinks in a transparent periodic box with frozen gas. Sink 1 (0.3 Msun)
emits the intrinsic luminosity of the Hosokawa track and the manual rates, sink 2 (0.05 Msun, below the
0.071 Msun of the track) only the manual rates. Each group g receives Q_g = L f_g / group_egy(g), f_g the
blackbody fraction of its band at Teff = [L / (4 pi R^2 sigma)]^(1/4), with L and R interpolated in the
track at the mass and mean accretion rate mass / age; the rate falls from the highest track (clamped,
age < 300 yr) through the table during the run. The RT step dt is constant and the age is that at the
end of each step, so the photons in the box are, per group, sum_k Q_g(k dt) dt + 2 Q_manual,g t.
Checks: that sum, computed here with a Python copy of the track interpolation and the band fractions,
equals the photon number of every group at every output (relative error <= 1e-6).

Run accretion: a sink with angular momentum along z accretes dense gas (threshold accretion, no gravity);
its star (osos_mass_fraction = 0.5) emits only the accretion luminosity, and jets return
jets_mass_fraction * osos_mass_fraction = 1/6 of the accreted mass in two 60 degree cones. Checks:
  * gas + sink mass conserved (relative change <= 1e-9);
  * jet mass Mjet / (sink mass gain + Mjet) = 1/6 (relative error <= 1e-5);
  * bipolar jets: z-momentum of the gas positive in the upper cone, negative in the lower cone, equal
    and opposite within 5%; gas + sink z-momentum zero (<= 1e-6 of the jet momentum);
  * the gas gains angular momentum about the sink in the sense of the sink spin (azimuthal jet term);
  * radiated energy = sum over outputs of facc G Mstar dMstar / Rstar x covered band fraction
    (relative error <= 1e-2; the rate lags one coarse step);
  * sink mass, jet mass, photon numbers and gas density match this branch's run (reference.npz,
    rel. L1 <= 1e-6).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import (A_R, C_CGS, EV2ERG, G_CGS, L_SUN, M_SUN, PI, R_SUN, YR, BlackbodyBands, HosokawaTrack,  # noqa: E402
                    Report, namelist, output_numbers, plot, sinks, snapshot)

report = Report('osos-sink: OSOS sink feedback (Hosokawa luminosities, manual rates, jets)')
track = HosokawaTrack(Path('run_osos-sink-radiation') / 'Hosokawa_track.dat')
reference, panels = {}, []


def groups(nml):
    n = 4
    return (np.array([namelist(nml, 'groupL0', i) for i in range(n)]), np.array([namelist(nml, 'groupL1', i) for i in range(n)]),
            np.array([namelist(nml, 'group_egy', i) for i in range(n)]))


def photons(data, nml):
    """Photon number of each group in the box."""
    rt_c = C_CGS * namelist(nml, 'rt_c_fraction') / (data['unit_l'] / data['unit_t'])
    vol = (data['dx'] * data['unit_l']) ** 3
    return np.array([np.sum(data[f'photon_density_{g:02d}'] / rt_c * vol) for g in range(1, 5)])


def teff(luminosity, radius):
    return (luminosity * L_SUN / (PI * A_R * C_CGS * (radius * R_SUN) ** 2)) ** 0.25


# Run radiation
nml = 'osos-sink-radiation.nml'
run = Path('run_osos-sink-radiation')
lower, upper, egy = groups(nml)
bands = BlackbodyBands(lower, upper)
manual = np.array([namelist(nml, 'manual_flux', i) for i in range(4)])        # photons per code time
snaps = [snapshot(run, iout, rt=True) for iout in output_numbers(run)[1:]]
unit_t, unit_m = snaps[0]['unit_t'], snaps[0]['unit_d'] * snaps[0]['unit_l'] ** 3
rt_c = C_CGS * namelist(nml, 'rt_c_fraction') / (snaps[0]['unit_l'] / unit_t)
nsteps = [round(s['info']['time'] / (namelist(nml, 'rt_courant_factor') * s['dx'].max() / 3 / rt_c)) for s in snaps]
dt = snaps[-1]['info']['time'] / nsteps[-1]                     # the code's constant step
report.below('radiation: output times are multiples of one step',
             max(abs(s['info']['time'] / n / dt - 1) for s, n in zip(snaps, nsteps)), 1e-10)
masses = sinks(run, output_numbers(run)[0])['msink'] * unit_m / M_SUN
rate = np.zeros((nsteps[-1] + 1, 4))                            # photons per s emitted in step k (age at its end)
for k in range(1, nsteps[-1] + 1):
    for mass in masses:
        lum, rad = track.properties(mass, k * dt * unit_t / YR)
        if rad > 0:
            rate[k] += lum * L_SUN * bands.fractions(teff(lum, rad)) / (egy * EV2ERG)
cumulative = np.cumsum(rate, axis=0) * dt * unit_t
times = [s['info']['time'] * unit_t / YR for s in snaps]
found = np.array([photons(s, nml) for s in snaps])
expected = np.array([cumulative[n] + len(masses) * manual * s['info']['time'] for s, n in zip(snaps, nsteps)])
report.below('radiation: photons per group = sum of Q_g(t_k) dt + manual (max rel. error)',
             np.max(np.abs(found / expected - 1)), 1e-6)
reference['radiation_photons'] = found
panels.append({'title': 'radiation run: photons in the box', 'xlabel': 't [yr]', 'ylabel': 'N_g', 'logy': True,
               'curves': [c for g in range(4) for c in ((times, found[:, g], 'o', f'group {g + 1}, RAMSES'),
                                                        (times, expected[:, g], 'k-', 'Hosokawa + manual' if g == 0 else None))]})

# Run accretion
nml = 'osos-sink-accretion.nml'
run = Path('run_osos-sink-accretion')
lower, upper, egy = groups(nml)
bands = BlackbodyBands(lower, upper)
fraction = namelist(nml, 'osos_mass_fraction')
facc = namelist(nml, 'facc_star_lum')
jet_fraction = namelist(nml, 'jets_mass_fraction') * fraction
half = np.cos(np.radians(namelist(nml, 'cone_opening') / 2))
outputs = output_numbers(run)
rows = []
for iout in outputs:
    data = snapshot(run, iout, rt=True)
    sink = sinks(run, iout)
    vol = data['dx'] ** 3
    rel = [data[k] - sink[k][0] for k in ('x', 'y', 'z')]
    radius = np.sqrt(sum(r ** 2 for r in rel))
    cone = np.abs(rel[2]) > half * np.maximum(radius, 1e-30)
    pz = data['density'] * data['velocity_z'] * vol
    rows.append({'t': data['info']['time'], 'unit_t': data['unit_t'], 'unit_m': data['unit_d'] * data['unit_l'] ** 3,
                 'mgas': np.sum(data['density'] * vol), 'msink': sink['msink'][0], 'mjet': sink['Mjet'][0],
                 'up': np.sum(pz[cone & (rel[2] > 0)]), 'down': np.sum(pz[cone & (rel[2] < 0)]),
                 'pz': np.sum(pz) + sink['msink'][0] * sink['vz'][0], 'lsink': sink['lz'][0],
                 'lgas': np.sum(data['density'] * (rel[0] * data['velocity_y'] - rel[1] * data['velocity_x']) * vol),
                 'energy': np.sum(photons(data, nml) * egy * EV2ERG), 'photons': photons(data, nml),
                 'density': data['density'], 'data': data, 'sink': sink})
first, last = rows[0], rows[-1]
mass = np.array([r['mgas'] + r['msink'] for r in rows])
report.below('accretion: gas + sink mass conserved', np.max(np.abs(mass / mass[0] - 1)), 1e-9)
gain = last['msink'] - first['msink']
report.close('accretion: Mjet / (sink mass gain + Mjet)', last['mjet'] / (gain + last['mjet']), jet_fraction, rtol=1e-5)
report.above('accretion: jet z-momentum, upper cone [code]', last['up'], 0.0)
report.below('accretion: jet z-momentum, lower cone [code]', last['down'], 0.0)
report.below('accretion: |upper + lower| / (upper - lower)', abs(last['up'] + last['down']) / (last['up'] - last['down']), 0.05)
report.below('accretion: |gas + sink z-momentum| / jet momentum',
             max(abs(r['pz']) for r in rows) / (last['up'] - last['down']), 1e-6)
report.above('accretion: gas angular momentum about the sink / sink spin', last['lgas'] / last['lsink'], 0.0)

expected_energy = [0.0]
for prev, row in zip(rows[:-1], rows[1:]):
    m0, m1 = (fraction * r['msink'] * r['unit_m'] for r in (prev, row))
    mean, age = 0.5 * (m0 + m1), 0.5 * (prev['t'] + row['t']) * row['unit_t'] / YR
    _, rad = track.properties(mean / M_SUN, age)
    lacc = facc * G_CGS * mean * (m1 - m0) / ((row['t'] - prev['t']) * row['unit_t']) / (rad * R_SUN)
    covered = bands.fractions(teff(lacc / L_SUN, rad)).sum()
    expected_energy.append(expected_energy[-1] + facc * G_CGS * mean * (m1 - m0) / (rad * R_SUN) * covered)
report.close('accretion: radiated energy / (facc G Mstar dMstar / Rstar) [erg]', last['energy'], expected_energy[-1], rtol=1e-2)

reference.update({'accretion_msink': [r['msink'] for r in rows], 'accretion_mjet': [r['mjet'] for r in rows],
                  'accretion_photons': np.array([r['photons'] for r in rows]), 'accretion_density': last['density']})
report.reference(reference, 1e-6)

tyr = [r['t'] * r['unit_t'] / YR for r in rows]
data, sink = last['data'], last['sink']
dx = data['dx'].min()
plane = np.abs(data['y'] - sink['y'][0]) < 0.5 * dx + 1e-12 * dx
xs, zs = data['x'][plane], data['z'][plane]
nx = int(round(data['info']['boxlen'] / dx)) if 'boxlen' in data['info'] else int(round(1 / dx))
grid = np.full((nx, nx), np.nan)
grid[np.floor(zs / dx).astype(int) % nx, np.floor(xs / dx).astype(int) % nx] = data['velocity_z'][plane] * data['unit_l'] / data['unit_t'] / 1e5
panels.append({'title': 'accretion run: sink mass', 'xlabel': 't [yr]', 'ylabel': 'M / M(0) - 1',
               'curves': [(tyr, [r['msink'] / first['msink'] - 1 for r in rows], 'o-', 'sink'),
                          (tyr, [r['mjet'] / first['msink'] for r in rows], 's-', 'jets (Mjet)'),
                          (tyr, [(r['msink'] - first['msink']) * jet_fraction / (1 - jet_fraction) / first['msink'] for r in rows],
                           'k:', 'gain x (1/6) / (5/6)')]})
panels.append({'title': 'accretion run: radiated energy', 'xlabel': 't [yr]', 'ylabel': 'E [erg]',
               'curves': [(tyr, [r['energy'] for r in rows], 'o', 'RAMSES'),
                          (tyr, expected_energy, 'k-', 'facc G Mstar dMstar / Rstar')]})
panels.append({'title': f'v_z [km/s] in the plane y = y_sink, t = {tyr[-1]:.0f} yr', 'xlabel': 'x [cells]',
               'ylabel': 'z [cells]', 'image': (grid, (0, nx, 0, nx)), 'clabel': 'v_z [km/s]', 'cmap': 'RdBu_r'})
plot('osos-sink', panels, ncol=2, suptitle='OSOS sink feedback')
report.finish()
