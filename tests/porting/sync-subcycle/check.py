"""sync-subcycle: conservative coarse-fine RT interfaces with rt_nsubcycle > 1 (rt_sync_subcycle).

A photon beam pulse in a transparent, periodic 1D box crosses two regions refined one level.
Three runs: no RT subcycling (nsub1), 8 synchronised RT substeps per hydro step (sync) and 8 substeps
of the original subcycling (orig), with outputs at the same times. Checks:
  * the total photon number is conserved by nsub1 and sync (relative change <= 1e-12);
  * the check can see the problem: orig changes it by at least 1e-3 (with the original subcycling,
    each level applies only its own flux through the coarse-fine faces);
  * sync follows nsub1 (relative L1 of the photon density <= 3e-3, about 1e-3 here, and <= 1/50 of
    that of orig; the shadow2d-amr-sync-comparison test finds the same 3e-3 in 2D);
  * the sync photon density matches this branch's run (reference.npz, rel. L1 <= 1e-6).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report, output_numbers, plot, rel_l1, snapshot  # noqa: E402

RUNS = ('nsub1', 'sync', 'orig')
report = Report('sync-subcycle: photon conservation and agreement with rt_nsubcycle=1')


def load(name, iout):
    data = snapshot(Path(f'run_sync-subcycle-{name}'), iout, rt=True)
    order = np.lexsort((data['level'], data['x']))
    return {k: data[k][order] for k in ('x', 'level', 'dx', 'photon_density_01')} | {'t': data['info']['time']}


outputs = output_numbers('run_sync-subcycle-nsub1')
snaps = {name: [load(name, i) for i in outputs] for name in RUNS}
totals = {name: np.array([np.sum(s['photon_density_01'] * s['dx']) for s in snaps[name]]) for name in RUNS}
times = np.array([s['t'] for s in snaps['nsub1']])

for name in RUNS[1:]:
    report.below(f'{name}: output times equal those of nsub1', np.max(np.abs([s['t'] for s in snaps[name]] - times)), 1e-10)
for name in ('nsub1', 'sync'):
    report.below(f'{name}: total photon number conserved', np.max(np.abs(totals[name] / totals[name][0] - 1)), 1e-12)
report.above('orig: total photon number changes (original subcycling)', np.max(np.abs(totals['orig'] / totals['orig'][0] - 1)), 1e-3)

err = {name: max(rel_l1(s['photon_density_01'], r['photon_density_01'])
                 for s, r in zip(snaps[name][1:], snaps['nsub1'][1:])) for name in ('sync', 'orig')}
report.below('sync: photon density vs nsub1 (max rel. L1 over outputs)', err['sync'], 3e-3)
report.below('sync error / orig error', err['sync'] / err['orig'], 1.0 / 50)
report.reference({f'sync_N_{i}': s['photon_density_01'] for i, s in zip(outputs, snaps['sync'])}, 1e-6)

last = {name: snaps[name][-1] for name in RUNS}
fine = last['nsub1']['level'] == last['nsub1']['level'].max()
plot('sync-subcycle', [
    {'title': f'photon density at t = {times[-1]:.2f} box crossings', 'xlabel': 'x [box]', 'ylabel': 'c N [code]',
     'curves': [(last['nsub1']['x'], last['nsub1']['photon_density_01'], 'k-', 'nsub1 (reference)'),
                (last['sync']['x'], last['sync']['photon_density_01'], 'o', 'sync, 8 substeps'),
                (last['orig']['x'], last['orig']['photon_density_01'], 's', 'orig, 8 substeps'),
                (last['nsub1']['x'][fine], np.zeros(fine.sum()), 'r|', 'refined cells')]},
    {'title': 'total photon number', 'xlabel': 't [box crossings]', 'ylabel': 'N_tot / N_tot(0) - 1',
     'curves': [(times, totals[n] / totals[n][0] - 1, 'o-', n) for n in RUNS]},
], suptitle='Synchronised RT subcycling across a coarse-fine interface')
report.finish()
