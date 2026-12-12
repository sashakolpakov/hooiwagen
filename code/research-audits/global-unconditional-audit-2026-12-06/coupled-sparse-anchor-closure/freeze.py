import hashlib,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    names={p.name:p for p in HERE.glob('*.py')};names['PROTOCOL.md']=HERE/'PROTOCOL.md'
    for directory,files in {'coupled-bellman-potentials':('freeze.json','input.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json'),
                            'coupled-bellman-gap-cover':('freeze.json','freeze_process.json','run/result.json','run/process.json')}.items():
        for filename in files:names['../'+directory+'/'+filename]=HERE.parent/directory/filename
    write(HERE/'freeze.json',dict(hashes={name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in names.items()},hashing_seconds=time.perf_counter()-started))
    write(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-started))
if __name__=='__main__':main()
