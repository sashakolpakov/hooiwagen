"""One exclusive constructor/hash worker, called only by the ten-second seal wrapper."""
import json,os,sys,time
from pathlib import Path
from record_io import write,digest
ROOT=Path(__file__).resolve().parent
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
COPIED=['exact.py','record_io.py']
SOURCES=['PROPOSAL.md','PROTOCOL.md','PROPOSAL_INDEPENDENT_REVIEW.md','PRODUCER_INDEPENDENT_REVIEW.md','SOURCE_SCHEMA.md','SOURCE_REVIEW.md',
         'exact.py','record_io.py','build_panel.py','prepare.py','producer.cpp','readout.py','stage_worker.py',
         '_seal_worker.py','freeze.py','run_panel.py','run_once.py','check_independent.py','check_bellman.cpp',
         '../NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md','../PERTURBED_UNARY_METRIC_BASE_PROVENANCE.md']
BACKEND_ROOT=Path('/Users/sasha/.venvs/global/lib/python3.14/site-packages')
BACKEND=['flint/__init__.py','flint/types/fmpz_mat.cpython-314-darwin.so',
         'flint/types/fmpq_mat.cpython-314-darwin.so','flint/.dylibs/libflint.24.0.dylib','python_flint-0.9.0.dist-info/METADATA']
def main():
    started=time.monotonic();assert (ROOT/'seal_start.json').is_file()
    assert not any((ROOT/name).exists() for name in ('panel.json','freeze.json','run'))
    assert all((ROOT/name).is_file() for name in SOURCES)
    dependencies=[]
    for name in COPIED:
        old=ROOT.parent/'unary-index-four-orbit-products'/name
        assert digest(ROOT/name)==digest(old);dependencies.append(os.path.relpath(old,ROOT))
    t=time.monotonic();from build_panel import build
    panel=build();constructor=time.monotonic()-t;write(ROOT/'panel.json',panel)
    for binding in panel['bindings']:
        assert digest(ROOT/binding['path'])==binding['sha256'];dependencies.append(binding['path'])
    for name in ('sparse-factor-unary-theta','unary-trace-square-acquisition','unary-trace-square-powers','unary-index-four-orbit-products'):
        old=ROOT.parent/name;f=json.loads((old/'freeze.json').read_text())
        if name=='sparse-factor-unary-theta':
            historical=[dict(path=path,sha256=value) for path,value in f['hashes'].items()]
        else:historical=f['files']
        for item in historical:
            p=old/item['path'];assert digest(p)==item['sha256'];dependencies.append(os.path.relpath(p,ROOT))
    names=list(dict.fromkeys(SOURCES+dependencies+['panel.json']+[str(BACKEND_ROOT/name) for name in BACKEND]+['/usr/bin/clang++']))
    refs=[dict(path=name,sha256=digest(ROOT/name),bytes=(ROOT/name).stat().st_size) for name in names]
    write(ROOT/'freeze.json',dict(status='SEALED',files=refs,copied_helpers=COPIED,constructor_seconds=constructor,
        constructor_and_prepublication_seconds=time.monotonic()-started,caps=panel['caps'],
        compiler=dict(path='/usr/bin/clang++',resolved_path=str(Path('/usr/bin/clang++').resolve()),sha256=digest('/usr/bin/clang++')),
        backend_files=[str(BACKEND_ROOT/name) for name in BACKEND]))
    print('sealed',digest(ROOT/'freeze.json'))
if __name__=='__main__':main()
