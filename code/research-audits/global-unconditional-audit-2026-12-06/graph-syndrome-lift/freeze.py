import hashlib,time,traceback
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'arithmetic-rounded-products'
def main():
    start=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    from build_input import build
    write(HERE/'input.json',build());paths=sorted(HERE.glob('*.py'))+[HERE/'input.json',HERE/'PROPOSAL.md',HERE/'PROTOCOL.md'];names={p.name:p for p in paths}
    for name in ('panel.json','run/case_2.json','run/case_2_process.json','freeze_process.json'):
        names['../arithmetic-rounded-products/'+name]=OLD/name
    hashes={name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in names.items()};write(HERE/'freeze.json',dict(hashes=hashes,input_copy_and_hash_seconds=time.perf_counter()-start))
if __name__=='__main__':
    start=time.perf_counter()
    try:main()
    except Exception as error:write(HERE/'freeze_process.json',dict(status='FAIL',seconds=time.perf_counter()-start,error=repr(error),traceback=traceback.format_exc()));raise
    write(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-start))
