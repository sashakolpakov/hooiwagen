"""Repeat the terminal proof readback in a temporary directory, leaving evidence unchanged."""
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import proof66

HERE=Path(__file__).resolve().parent
stored=HERE/'inclusive'
inputs=('preflight.json','worker-input.txt','kernel.stdout','kernel.stderr','kernel.exit','kernel.time','compile.time')
with TemporaryDirectory(prefix='rank66-prime67-verified-') as temporary:
    local=Path(temporary)
    for name in inputs:
        shutil.copyfile(stored/name,local/name)
    proof66.CASE=local
    proof66.finish()
    expected=json.loads((stored/'verified-readback.json').read_bytes())
    actual=json.loads((local/'verified-readback.json').read_bytes())
    clocks=('readback_cpu','readback_wall')
    assert {k:v for k,v in actual.items() if k not in clocks}=={k:v for k,v in expected.items() if k not in clocks}
    print('Independent local finish matches the terminal native receipt, including every signed original word.')
