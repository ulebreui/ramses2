"""cloud-ic-units: input check of INIT=CLOUD.

Built with compile-time units (UNITS=COEUR), a run of INIT=CLOUD stops with 'INIT=CLOUD needs the units of the
namelist': the box size and the core are computed from the units of &UNITS_PARAMS.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import Report  # noqa: E402

report = Report('cloud-ic-units: INIT=CLOUD with compile-time units')
log = Path('run_cloud-ic-units/run.log').read_text(errors='replace')
found = 'INIT=CLOUD needs the units of the namelist' in log
report.check('cloud-ic-units (UNITS=COEUR): the run stops with the input error', found,
             'message found' if found else 'message not found', '')
report.finish()
