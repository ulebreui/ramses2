"""ir-trapping-checks: IR trapping without a non-thermal energy to hold the trapped photons stops the run.

rt_isIRtrap stores the trapped IR energy in the first non-thermal energy: a build with NENER=0 stops at start-up
with the error message of read_rt_params.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report  # noqa: E402

report = Report('ir-trapping-checks: IR trapping in a build without non-thermal energy')
message = 'rt_isIRtrap=.true. needs neq_chem, rt_isIR and NENER>=1'
log = Path('run_ir-trapping-checks-nener/run.log').read_text()
report.check('nener: the run stops with the input error', message in log, message, '')
report.finish()
