"""self-test-sinks: the runner and the sink reader of the porting tests, on features RAMSES-2 already has.

The sink merger of namelist/sink_merger.nml: two sinks (masses 1e-3 and 5e-4, at x = 0.5 -/+ 0.001, velocities
+/-0.03 along y, angular momentum 1 along z) in uniform gas at rest, read from ic_sink, merge at the first call.
Checks, through common.sinks():
  * output_00001 (t = 0): the two sinks of ic_sink (mass, position + box centre, velocity, angular momentum,
    birth time, ids 1 and 2);
  * last output: sink 1 holds the total mass 1.5e-3, at the centre of mass x = 0.5 - 0.001/3, moving with
    the centre-of-mass velocity (0, 0.01, 0), so y = 0.5 + 0.01 t; sink 2 has zero mass and merging id 1.
RAMSES-2 writes the sink fields in single precision: tolerance 1e-6 (relative) or 1e-7 (absolute, positions).
The velocity of the merged sink is checked within 1e-5 (absolute): after the merger, the gas pulls it by about
2e-6 until the last output (t = 0.016). No reference data.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report, output_numbers, plot, sinks, snapshot  # noqa: E402

RUN = Path('run_self-test-sinks')
report = Report('self-test-sinks: runner and sink reader on the sink merger')
ic = np.loadtxt(Path('self-test-sinks.ic_sink'), delimiter=',', ndmin=2)      # x y z vx vy vz jx jy jz m t

first = sinks(RUN, 1)
report.check('output_00001: two sinks, ids 1 and 2', list(first['id']) == [1, 2], list(first['id']), '[1, 2]')
for i, row in enumerate(ic):
    tag = f'output_00001, sink {i + 1}'
    report.close(f'{tag}: mass', first['msink'][i], row[9], rtol=1e-6)
    for k, c in enumerate('xyz'):
        report.close(f'{tag}: {c} - box centre', first[c][i] - 0.5, row[k], rtol=0, atol=1e-7)
        report.close(f'{tag}: v{c}', first[f'v{c}'][i], row[3 + k], rtol=0, atol=1e-7)
        report.close(f'{tag}: l{c}', first[f'l{c}'][i], row[6 + k], rtol=0, atol=1e-7)
    report.close(f'{tag}: birth time', first['tform'][i], row[10], rtol=0, atol=1e-12)

iout = output_numbers(RUN)[-1]
time = snapshot(RUN, iout)['info']['time']
last = sinks(RUN, iout)
mtot = ic[:, 9].sum()
report.check(f'output_{iout:05d} (t = {time:.4g}): two sinks', last['msink'].size == 2, last['msink'].size, 2)
report.close('sink 1: mass = total mass', last['msink'][0], mtot, rtol=1e-6)
report.close('sink 2: mass', last['msink'][1], 0.0, rtol=0, atol=1e-12)
report.check('sink 2: merging id 1', last['idm'][1] == 1, int(last['idm'][1]), 1)
com = 0.5 + np.sum(ic[:, 0] * ic[:, 9]) / mtot
vcom = np.sum(ic[:, 4] * ic[:, 9]) / mtot
report.close('sink 1: x = centre of mass', last['x'][0], com, rtol=0, atol=1e-7)
report.close('sink 1: y = 0.5 + vy t', last['y'][0], 0.5 + vcom * time, rtol=0, atol=1e-7)
report.close('sink 1: z', last['z'][0], 0.5, rtol=0, atol=1e-7)
report.close('sink 1: vx', last['vx'][0], 0.0, rtol=0, atol=1e-5)
report.close('sink 1: vy = centre-of-mass velocity', last['vy'][0], vcom, rtol=0, atol=1e-5)

plot('self-test-sinks', [
    {'title': 'sinks in the plane z = 0.5', 'xlabel': 'x - 0.5', 'ylabel': 'y - 0.5',
     'curves': [(first['x'] - 0.5, first['y'] - 0.5, 'o', 't = 0'),
                (last['x'][:1] - 0.5, last['y'][:1] - 0.5, 's', f't = {time:.3g}, merged'),
                ([com - 0.5], [vcom * time], 'k+', 'centre of mass')]},
    {'title': 'sink masses', 'xlabel': 'sink id', 'ylabel': 'mass [code]',
     'curves': [(first['id'], first['msink'], 'o', 't = 0'), (last['id'], last['msink'], 's', f't = {time:.3g}')]},
], suptitle='Self-test of the sink reader: sink merger')
report.finish()
