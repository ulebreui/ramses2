"""ir-trapping-cr: IR trapping with cosmic rays stops the run.

The cosmic rays (cr=.true., DO_CR and MHD builds) store their energies from the first non-thermal energy on, where
rt_isIRtrap stores the trapped IR energy: the run stops at start-up with the error message of read_rt_params.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report  # noqa: E402

report = Report('ir-trapping-cr: IR trapping with cosmic rays')
message = 'rt_isIRtrap is not supported with cosmic rays (cr), which use the same non-thermal energy'
log = Path('run_ir-trapping-cr/run.log').read_text()
report.check('cr: the run stops with the input error', message in log, message, '')
report.finish()
