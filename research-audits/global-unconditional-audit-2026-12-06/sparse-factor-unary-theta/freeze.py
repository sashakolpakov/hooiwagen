import hashlib,json,time
from pathlib import Path
from record_io import publish
HERE=Path(__file__).resolve().parent
def main():
    start=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'panel.json').exists()
    from build_panel import build
    panel=build();publish(HERE/'panel.json',panel)
    paths=list(HERE.glob('*.py'))+[HERE/'panel.json',HERE/'PROPOSAL.md',HERE/'PROTOCOL.md',HERE.parent/'generic-unitary-theta/solver.py']
    paths += [HERE.parent/name for name in panel['source_hashes']]
    hashes={str(p.relative_to(HERE)) if p.is_relative_to(HERE) else '../'+str(p.relative_to(HERE.parent)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    publish(HERE/'freeze.json',dict(hashes=hashes,fixture_and_hash_seconds=time.perf_counter()-start))
if __name__=='__main__':main()
