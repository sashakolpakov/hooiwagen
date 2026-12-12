import hashlib,time,traceback
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'arithmetic-rounded-products'
def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    from build_inputs import build
    panel=build();write(HERE/'panel.json',panel)
    paths=sorted(HERE.glob('*.py'))+[HERE/'PROPOSAL.md',HERE/'PROTOCOL.md',HERE/'panel.json'];names={p.name:p for p in paths}
    for name in ('panel.json','freeze.json','freeze_process.json','check_independent.py'):
        names['../arithmetic-rounded-products/'+name]=OLD/name
    for i in range(8):
        for suffix in ('.json','_process.json'):
            name=f'run/case_{i}'+suffix;names['../arithmetic-rounded-products/'+name]=OLD/name
    for name in ('solver.py','check_independent.py','freeze.json'):
        names['../sparse-factor-unary-theta/'+name]=HERE.parent/'sparse-factor-unary-theta'/name
    names['../generic-unitary-theta/solver.py']=HERE.parent/'generic-unitary-theta/solver.py'
    hashes={name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in names.items()}
    write(HERE/'freeze.json',dict(hashes=hashes,input_copy_and_hash_seconds=time.perf_counter()-started))
if __name__=='__main__':
    started=time.perf_counter()
    try:main()
    except Exception as error:
        write(HERE/'freeze_process.json',dict(status='FAIL',seconds=time.perf_counter()-started,error=repr(error),traceback=traceback.format_exc()));raise
    write(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-started))
