"""Worker whose entire process group is capped by run_once.py."""
import json
from pathlib import Path
from random import Random
import subprocess
import sys
from time import perf_counter

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

started = perf_counter()
from four_squares import four_squares

HERE = Path(__file__).resolve().parent
OUT = HERE / 'frozen_run'
OUT.mkdir()
(OUT / 'leaves').mkdir()
panel = json.loads((HERE / 'panel.json').read_text())
rng = Random(panel['seed'])
setup = perf_counter()-started
phase = perf_counter()
with (OUT / 'integers.jsonl').open('x') as records:
    for index, fixture in enumerate(panel['integers']):
        print(json.dumps({'integer_started':index,'label':fixture['label'],
                          'bits':fixture['value'].bit_length()}), flush=True)
        answer = four_squares(fixture['value'], rng)
        answer.update(index=index, label=fixture['label'])
        records.write(json.dumps(answer, sort_keys=True)+'\n')
        records.flush()
integer_seconds = perf_counter()-phase
print(json.dumps({'integer_phase_done':integer_seconds}), flush=True)
phase = perf_counter()
gp = subprocess.run(['gp','-fq','-s','512000000',str(HERE/'tower_adapter.gp')],
                    capture_output=True, text=True, cwd=HERE)
gp_seconds = perf_counter()-phase
(OUT/'gp.stdout').write_text(gp.stdout)
(OUT/'gp.stderr').write_text(gp.stderr)
print(json.dumps({'gp_returncode':gp.returncode,'gp_seconds':gp_seconds}), flush=True)
passed = (gp.returncode == 0 and not gp.stderr.strip()
          and 'all exact checks passed' in gp.stdout
          and 'ADAPTER_ALL_CHECKS_PASSED' in gp.stdout)
summary = {'status':'PASS' if passed else 'FAIL', 'setup_seconds':setup,
           'integer_phase_seconds':integer_seconds,'gp_phase_seconds':gp_seconds,
           'worker_total_seconds':perf_counter()-started,
           'integer_count':len(panel['integers']), 'gp_returncode':gp.returncode}
(OUT/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')
sys.exit(0 if passed else 1)
