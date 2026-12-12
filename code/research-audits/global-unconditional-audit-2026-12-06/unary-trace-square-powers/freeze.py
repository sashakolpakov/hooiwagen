"""Exclusive source seal and one source-copy constructor after review only."""
import json,os,sys,time
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;OLD=ROOT.parent/'unary-trace-square-acquisition'
SOURCES=['PROPOSAL.md','PROTOCOL.md','SOURCE_REVIEW.md','exact.py','field.py','lll.py','search.py',
         'record_io.py','power_kernel.py','readout.py','solver.py','controls.py','build_panel.py','worker.py',
         'run_panel.py','run_once.py','freeze.py','check_independent.py']
COPIED=['exact.py','field.py','lll.py','search.py','record_io.py','run_once.py']
def main():
    started=time.monotonic()
    assert not (ROOT/'panel.json').exists() and not (ROOT/'freeze.json').exists() and not (ROOT/'run').exists()
    assert all((ROOT/p).is_file() for p in SOURCES)
    oldseal=json.loads((OLD/'freeze.json').read_text());dependencies=[]
    for item in oldseal['files']:
        assert digest(OLD/item['path'])==item['sha256']
        dependencies.append(os.path.relpath(OLD/item['path'],ROOT))
    names=['freeze.json','panel.json','run/case_0.json','run/case_1.json','run/results.json',
           'run/independent_results.json','run/outer_process.json','run/completion.json']
    dependencies+=['../unary-trace-square-acquisition/'+name for name in names]
    for name in COPIED:assert digest(ROOT/name)==digest(OLD/name)
    t=time.monotonic()
    from build_panel import build
    panel=build();constructor=time.monotonic()-t;write(ROOT/'panel.json',panel)
    paths=list(dict.fromkeys(SOURCES+sorted(set(dependencies))+['panel.json']))
    files=[dict(path=p,sha256=digest(ROOT/p),bytes=(ROOT/p).stat().st_size) for p in paths]
    write(ROOT/'freeze.json',dict(status='SEALED',files=files,constructor_seconds=constructor,
        constructor_and_prepublication_seconds=time.monotonic()-started,copied_helpers=COPIED,
        budgets=dict(power_seconds=25,combined_case_seconds=30,controls_seconds=5,
                     checker_seconds=90,aggregate_seconds=155,child_seconds=5,child_nodes=100000)))
    print('sealed',digest(ROOT/'freeze.json'))
if __name__=='__main__':main()
