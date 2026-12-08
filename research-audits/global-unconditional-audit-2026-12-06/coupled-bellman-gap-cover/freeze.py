import hashlib,time
from pathlib import Path
from scan import publish
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'coupled-bellman-potentials'
def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    names={p.name:p for p in HERE.glob('*.py')};names['PROTOCOL.md']=HERE/'PROTOCOL.md'
    for name in ('freeze.json','run/results.json','run/independent_results.json','run/process.json'):names['../coupled-bellman-potentials/'+name]=OLD/name
    publish(HERE/'freeze.json',dict(hashes={name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in names.items()},hashing_seconds=time.perf_counter()-started))
    publish(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-started))
if __name__=='__main__':main()
