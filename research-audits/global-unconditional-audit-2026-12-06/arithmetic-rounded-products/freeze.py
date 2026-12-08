"""Executed only after review; fixture construction has no SVP calls."""
import hashlib,json,time,traceback
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists()
    from build_panel import build
    panel,provenance=build();write(HERE/'panel.json',panel);write(HERE/'provenance.json',provenance)
    files=sorted(HERE.glob('*.py'))+[HERE/'PROTOCOL.md',HERE/'PROPOSAL.md',HERE/'panel.json',HERE/'provenance.json']
    files+=[HERE.parent/'public-line-cone/gp_exact_search.py']
    hashes={str(path.relative_to(HERE)) if path.is_relative_to(HERE) else '../public-line-cone/gp_exact_search.py':hashlib.sha256(path.read_bytes()).hexdigest() for path in files}
    write(HERE/'freeze.json',dict(hashes=hashes,fixture_and_hash_seconds=time.perf_counter()-started))
if __name__=='__main__':
    started=time.perf_counter()
    try:main()
    except Exception as exc:
        write(HERE/'freeze_process.json',dict(status='FAIL',seconds=time.perf_counter()-started,error=repr(exc),traceback=traceback.format_exc()))
        raise
    write(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-started))
