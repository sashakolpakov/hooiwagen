"""Exclusive source/input seal. Separate explicit run authorization is required."""
import json,os,sys,time
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
COPIED=['exact.py','field.py','record_io.py']
SOURCES=['PROTOCOL.md','PROPOSAL.md','PROPOSAL_INDEPENDENT_REVIEW.md','SOURCE_SCHEMA.md','SOURCE_REVIEW.md']+COPIED+[
    'polynomials.py','orbit.py','gate.py','dictionary.py','prepare.py','controls.py','solver.py','build_panel.py',
    'worker.py','run_panel.py','run_once.py','freeze.py','check_independent.py',
    '../EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md','../STURM_TARSKI_SHARED_FIELD_SIGN_CERTIFICATES.md',
    '../SMALL_TRACE_BLOCK_FOLDING_AND_DETERMINANT_BOUND.md','../INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md']
BACKEND_ROOT=Path('/Users/sasha/.venvs/global/lib/python3.14/site-packages')
BACKEND=['flint/__init__.py','flint/types/fmpz_mat.cpython-314-darwin.so',
         'flint/types/fmpq_mat.cpython-314-darwin.so','flint/.dylibs/libflint.24.0.dylib',
         'python_flint-0.9.0.dist-info/METADATA']
def main():
    started=time.monotonic();assert not any((ROOT/n).exists() for n in ('panel.json','freeze.json','run'))
    assert all((ROOT/name).is_file() for name in SOURCES);dependencies=[]
    for name in COPIED:
        old=ROOT.parent/'unary-certified-power256'/name;assert digest(ROOT/name)==digest(old);dependencies.append(os.path.relpath(old,ROOT))
    for oldname in ('unary-trace-square-acquisition','unary-trace-square-powers'):
        old=ROOT.parent/oldname
        for item in json.loads((old/'freeze.json').read_text())['files']:
            assert digest(old/item['path'])==item['sha256'];dependencies.append(os.path.relpath(old/item['path'],ROOT))
        dependencies += ['../'+oldname+'/'+name for name in ('freeze.json','panel.json','run/results.json','run/independent_results.json',
            'run/outer_process.json','run/completion.json','run/case_1.json')]
    t=time.monotonic();from build_panel import build
    panel=build();constructor=time.monotonic()-t;write(ROOT/'panel.json',panel)
    names=list(dict.fromkeys(SOURCES+sorted(set(dependencies))+['panel.json']+[str(BACKEND_ROOT/name) for name in BACKEND]))
    refs=[dict(path=name,sha256=digest(ROOT/name),bytes=(ROOT/name).stat().st_size) for name in names]
    write(ROOT/'freeze.json',dict(status='SEALED',files=refs,copied_helpers=COPIED,
          backend_files=[str(BACKEND_ROOT/name) for name in BACKEND],constructor_seconds=constructor,
          constructor_and_prepublication_seconds=time.monotonic()-started,
          budgets=dict(prepare_seconds=5,controls_seconds=15,directions_seconds=60,readout_seconds=15,checker_seconds=120,aggregate_seconds=225)))
    print('sealed',digest(ROOT/'freeze.json'))
if __name__=='__main__':main()
