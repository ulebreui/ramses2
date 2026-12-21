"""neq-options-rtz: the options of the CPU thermochemistry stop the run in a build without it.

DO_RTZ builds use rtz_cooling_module instead of neq_cooling_module: is_mu_H2, neq_metal_cooling=.false. and
neq_H2_collisions=.false. (read_params), rt_use_vaytet_opacities and rt_isIRtrap (read_rt_params), stop the run
there with their error message. CUDA and Metal builds take the same branch of the checks (#if defined(_CUDA) || defined(_METAL) ||
defined(DO_RTZ)); they cannot be built here.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report  # noqa: E402

report = Report('neq-options-rtz: options of the CPU thermochemistry in a DO_RTZ build')
for case, message in (('cooling', 'is_mu_H2, neq_metal_cooling and neq_H2_collisions need a CPU build without DO_RTZ'),
                      ('opacities', 'rt_use_vaytet_opacities needs a CPU build without DO_RTZ'),
                      ('trapping', 'rt_isIRtrap needs a CPU build without DO_RTZ')):
    log = Path(f'run_neq-options-rtz-{case}/run.log').read_text()
    report.check(f'{case}: the run stops with the input error', message in log, message, '')
report.finish()
