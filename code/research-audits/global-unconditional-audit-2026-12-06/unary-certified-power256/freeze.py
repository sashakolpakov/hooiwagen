"""Exclusive source seal; not invoked before final source authorization."""
import json,os,sys,time
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;OLD=ROOT.parent/'unary-trace-square-powers'
COPIED=['exact.py','field.py','lll.py','search.py','record_io.py','readout.py']
SOURCES=['PROTOCOL.md','SOURCE_REVIEW.md']+COPIED+['kernel.py','solver.py','controls.py','build_panel.py','worker.py',
        'run_panel.py','run_once.py','freeze.py','check_independent.py',
        '../QUADRATIC_POWER_DIRECTION_AUDIT.md','../EXACT_BINARY_QUADRATIC_POWER_KERNELS.md']
def main():
    started=time.monotonic()
    assert not any((ROOT/n).exists() for n in ('panel.json','freeze.json','run'))
    assert all((ROOT/p).is_file() for p in SOURCES)
    dependencies=[]
    for item in json.loads((OLD/'freeze.json').read_text())['files']:
        assert digest(OLD/item['path'])==item['sha256']
        dependencies.append(os.path.relpath(OLD/item['path'],ROOT))
    for name in COPIED:assert digest(ROOT/name)==digest(OLD/name)
    dependencies += ['../unary-trace-square-powers/'+name for name in
        ('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json',
         'run/completion.json','run/case_0.json','run/power_case_0.json','run/power_row_0_002.json')]
    t=time.monotonic();from build_panel import build
    panel=build();constructor=time.monotonic()-t;write(ROOT/'panel.json',panel)
    files=list(dict.fromkeys(SOURCES+sorted(set(dependencies))+['panel.json']))
    refs=[dict(path=p,bytes=(ROOT/p).stat().st_size,sha256=digest(ROOT/p)) for p in files]
    write(ROOT/'freeze.json',dict(status='SEALED',files=refs,copied_helpers=COPIED,constructor_seconds=constructor,
          constructor_and_prepublication_seconds=time.monotonic()-started,
          budgets=dict(producer_seconds=30,checker_seconds=60,aggregate_seconds=95,child_seconds=5,child_nodes=100000)))
    print('sealed',digest(ROOT/'freeze.json'))
if __name__=='__main__':main()
