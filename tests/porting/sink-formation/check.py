"""sink-formation: sink formation criteria (contracting, virialised, bound clump; blocking radius).

Three spherical clumps in a periodic box (G = 1, adiabatic gas): A (x = 0.3) cold and dense, collapses
first; B (x = 0.7) cold, collapses later past d_sink; C (z = 0) hot and dense, above d_sink from the
start but thermally unbound. Checks:
  * exactly one sink forms, within two cells of the centre of A;
  * C does not form a sink although its peak exceeds d_sink: the clump finder lists it in the first
    step with rhomax > d_sink, Eth > Egrav and form = 0, and no sink ever lies near C;
  * B does not form a sink although its peak exceeds d_sink after the sink of A formed (it lies
    within 1000 ir_cloud dx_min of that sink);
  * formation time, sink mass and gas density match this branch's run (reference.npz, rel. L1 <= 1e-3).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report, namelist, output_numbers, plot, sinks, snapshot  # noqa: E402

NML = 'sink-formation.nml'
RUN = Path('run_sink-formation')
CENTRES = {'A': (0.3, 0.5, 0.5), 'B': (0.7, 0.5, 0.5), 'C': (0.5, 0.5, 0.0)}
report = Report('sink-formation: one sink per collapse region, only for contracting bound clumps')
d_sink = namelist(NML, 'd_sink')


def distance(data_xyz, centre):
    """Periodic distance to a centre in a unit box."""
    return np.sqrt(sum(((np.asarray(c) - x + 0.5) % 1.0 - 0.5) ** 2 for c, x in zip(data_xyz, centre)))


rows = []
for iout in output_numbers(RUN):
    data = snapshot(RUN, iout)
    path = RUN / f'output_{iout:05d}' / f'sink_{iout:05d}.csv'
    table = sinks(RUN, iout) if path.exists() and len(path.read_text().splitlines()) > 2 else {'x': np.array([])}
    peaks = {k: data['density'][distance((data['x'], data['y'], data['z']), c) < 0.15].max() for k, c in CENTRES.items()}
    rows.append({'t': data['info']['time'], 'data': data, 'sinks': table, 'peaks': peaks})

counts = [len(r['sinks']['x']) for r in rows]
report.check('one sink at the end, never more', counts[-1] == 1 and max(counts) == 1, f'counts {counts}', '1')
final = rows[-1]['sinks']
dx = rows[0]['data']['dx'].max()
report.below('sink distance to the centre of A [cells]',
             distance((final['x'], final['y'], final['z']), CENTRES['A'])[0] / dx, 2.0)

# C: listed by the clump finder above d_sink, unbound, not formed
log = (RUN / 'run.log').read_text(errors='replace').splitlines()
start = next(i for i, line in enumerate(log) if 'relevance lvl' in line)
clumps = []
for line in log[start + 2:]:
    fields = line.split()
    if len(fields) != 18:
        break
    clumps.append([float(v) for v in fields])
clumps = np.array(clumps)        # ID relevance lvl Ncell x y z vx vy vz mass rhomax Ekin Eth Egrav Erad occ form
scale_d = rows[0]['data']['unit_d']
near_c = distance((clumps[:, 4], clumps[:, 5], clumps[:, 6]), CENTRES['C']) < 0.1
report.check('first step: clump C listed', near_c.sum() == 1, f'{near_c.sum()} clump(s)', '1')
c_row = clumps[near_c][0]
report.above('first step: clump C rhomax / d_sink', c_row[11] / scale_d / d_sink, 1.0)
report.above('first step: clump C Eth / Egrav', c_row[13] / c_row[14], 1.0)
report.check('first step: clump C not formed', c_row[17] == 0, f'form = {int(c_row[17])}', '0')
report.check('no sink near C in any output', all(np.all(distance((r['sinks']['x'], r['sinks'].get('y', []), r['sinks'].get('z', [])),
                                                                CENTRES['C']) > 0.15) for r in rows if counts[rows.index(r)]),
             '', '')

# B: above d_sink after the sink formed, not formed
tform = final['tform'][0]
after = [r for r in rows if r['t'] > tform]
report.above('B: peak density / d_sink after the sink of A formed', max(r['peaks']['B'] for r in after) / d_sink, 1.0)
report.check('no sink near B in any output', all(np.all(distance((r['sinks']['x'], r['sinks'].get('y', []), r['sinks'].get('z', [])),
                                                                CENTRES['B']) > 0.15) for r in rows if counts[rows.index(r)]),
             '', '')

report.reference({'tform': [tform], 'msink': [r['sinks']['msink'][0] if len(r['sinks']['x']) else 0.0 for r in rows],
                  'density': rows[-1]['data']['density']}, 1e-3)


def slice_z(data, z0, n):
    """log10 density in the plane z = z0 of a uniform n^3 grid."""
    cells = np.abs(data['z'] - z0) < 0.5 * data['dx']
    image = np.full((n, n), np.nan)
    image[np.floor(data['y'][cells] * n).astype(int), np.floor(data['x'][cells] * n).astype(int)] = np.log10(data['density'][cells])
    return image


n = int(round(1 / dx))
times = [r['t'] for r in rows]
panels = [{'title': 'peak density of each clump', 'xlabel': 't [code]', 'ylabel': 'rho_max [code]', 'logy': True,
           'curves': [(times, [r['peaks'][k] for r in rows], 'o-', k) for k in CENTRES]
           + [(times, [d_sink] * len(times), 'k--', 'd_sink'), ([tform] * 2, [10, 1000], 'k:', 'sink of A forms')]}]
for r in (rows[2], rows[-1]):
    z0 = 0.5 + 0.5 * dx
    panels.append({'title': f'log10 rho, z = 0.5, t = {r["t"]:.3f}', 'xlabel': 'x', 'ylabel': 'y', 'clabel': 'log10 rho',
                   'image': (slice_z(r['data'], z0 - dx, n), (0, 1, 0, 1)),
                   'curves': [(r['sinks']['x'], r['sinks']['y'], 'w+', 'sink')] if len(r['sinks']['x']) else []})
plot('sink-formation', panels, ncol=3, suptitle='Sink formation: A forms, B is blocked, C is unbound')
report.finish()
