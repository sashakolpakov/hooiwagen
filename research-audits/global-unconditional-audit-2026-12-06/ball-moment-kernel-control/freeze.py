import hashlib,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    paths=sorted(HERE.glob('*.py'))+[HERE/'panel.json',HERE/'PROTOCOL.md']
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    write(HERE/'freeze.json',dict(hashes=hashes,seconds=time.perf_counter()-started))
if __name__=='__main__':main()
