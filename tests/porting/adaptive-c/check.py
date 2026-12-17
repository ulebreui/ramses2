"""adaptive-c: reduced speed of light decreasing from one RT substep to the next (rt_adaptive_c_subcycle).

With rt_nsubcycle=8, the hydro step lasts 8 RT Courant steps c0 = 0.8 dx / (3 c) at the configured c.
The adaptive schedule (initial fraction = configured, multiplier 0.5, floor = configured / 4) takes
substeps at c, c/2, c/4 and c/4 of c0, 2 c0, 4 c0 and the remaining c0: light travels 3.25 c c0 per
hydro step instead of 8 c c0. When c changes, the photon density is rescaled so that c N, the photon
flux, is kept.
Run front (1D, one level): a square source in the first cell emits a flux F into +x. Checks:
  * the half-maximum point of the front moves 3.25 c c0 per hydro step (relative error <= 1e-3;
    a constant c would give 8);
  * at the last output, over the first third of the lit region (away from the diffusive front of
    the GLF scheme), the output c N equals F (relative error <= 1e-8): the flux is kept across the
    changes of c.
Run amr (1D, two levels, with rt_sync_subcycle): a photon beam pulse in a periodic box crosses two
refined regions. Checks:
  * the photon content, the sum of c N dx, is conserved (relative change <= 1e-12);
  * the pulse centroid moves 3.25 c c0 per coarse step (within one coarse cell);
  * front and pulse profiles match this branch's run (reference.npz, rel. L1 <= 1e-6).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import C_CGS, Report, namelist, output_numbers, plot, snapshot  # noqa: E402

DISTANCE_PER_C0 = 1.0 + 0.5 * 2 + 0.25 * 4 + 0.25 * 1      # c c0 per hydro step: 3.25, against 8
report = Report('adaptive-c: adaptive reduced speed of light during RT subcycling')


def profiles(name):
    """Return the time, hydro step count, x, dx and c N (in F units for the front run) of each output."""
    run = Path(f'run_adaptive-c-{name}')
    nml = f'adaptive-c-{name}.nml'
    out = []
    for iout in output_numbers(run):
        data = snapshot(run, iout, rt=True)
        order = np.argsort(data['x'])
        unit_v = data['unit_l'] / data['unit_t']
        rt_c = C_CGS * namelist(nml, 'rt_c_fraction') / unit_v
        c0 = 0.8 * data['dx'].max() / 3.0 / rt_c
        out.append({'t': data['info']['time'], 'nstep': round(data['info']['time'] / (8 * c0)),
                    'shift': DISTANCE_PER_C0 * rt_c * c0, 'x': data['x'][order], 'dx': data['dx'][order],
                    'cN': data['photon_density_01'][order] * unit_v, 'level': data['level'][order]})
    return out


# Front run
front = profiles('front')
flux = namelist('adaptive-c-front.nml', 'rt_n_source')
for p in front:
    p['f'] = p['cN'] / flux
x_half = []
for p in front[1:]:
    j = np.nonzero(p['f'] < 0.5)[0]
    j = j[j > 0][0]
    x_half.append(p['x'][j - 1] + (0.5 - p['f'][j - 1]) / (p['f'][j] - p['f'][j - 1]) * (p['x'][j] - p['x'][j - 1]))
report.below(f'front, t = {front[-1]["t"]:.2f}: c N / F - 1 behind the front',
             np.max(np.abs(front[-1]['f'][:j // 3] - 1)), 1e-8)
speed = (x_half[-1] - x_half[0]) / (front[-1]['nstep'] - front[1]['nstep'])
report.close('front: displacement per hydro step / (c c0)', speed / (front[-1]['shift'] / DISTANCE_PER_C0),
             DISTANCE_PER_C0, rtol=1e-3)

# AMR run
amr = profiles('amr')
totals = np.array([np.sum(p['cN'] * p['dx']) for p in amr])
report.below('amr: photon content (sum of c N dx) conserved', np.max(np.abs(totals / totals[0] - 1)), 1e-12)
background = amr[0]['cN'].min()
centroids = [np.sum(p['x'] * (p['cN'] - background) * p['dx']) / np.sum((p['cN'] - background) * p['dx']) for p in amr]
expected = [centroids[0] + p['nstep'] * p['shift'] for p in amr]
report.below('amr: pulse centroid - expected [coarse cells]',
             np.max(np.abs(np.array(centroids) - expected)) / amr[0]['dx'].max(), 1.0)

report.reference({'front_f': front[-1]['f'], 'amr_cN': amr[-1]['cN'] / background}, 1e-6)

x0 = front[0]['x'][0] + 0.5 * front[0]['dx'][0]
plot('adaptive-c', [
    {'title': 'front: source flux F at x = 0', 'xlabel': 'x [box]', 'ylabel': 'c N / F',
     'curves': [c for p, xh in zip(front[1:], x_half) for c in (
         (p['x'], p['f'], '.-', f't = {p["t"]:.2f}'),
         ([x0 + p['nstep'] * p['shift']] * 2, [0, 1.1], 'k:', None),
         ([x0 + p['nstep'] * p['shift'] * 8 / DISTANCE_PER_C0] * 2, [0, 1.1], 'r:', None))]
     + [([], [], 'k:', 'adaptive c: 3.25 c c0 per step'), ([], [], 'r:', 'constant c: 8 c c0 per step')]},
    {'title': 'amr: beam pulse, two levels, rt_sync_subcycle', 'xlabel': 'x [box]', 'ylabel': 'c N / background',
     'curves': [(p['x'], p['cN'] / background, '.-', f't = {p["t"]:.2f}') for p in amr]
     + [([e % 1.0] * 2, [0, 1000], 'k:', None) for e in expected]
     + [(amr[0]['x'][amr[0]['level'] == amr[0]['level'].max()], np.zeros(np.sum(amr[0]['level'] == amr[0]['level'].max())),
         'r|', 'refined cells'), ([], [], 'k:', 'expected centroid')]},
], suptitle='Adaptive reduced speed of light during RT subcycling')
report.finish()
