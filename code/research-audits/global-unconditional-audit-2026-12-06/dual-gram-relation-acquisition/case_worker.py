"""One bounded case; loads only frozen marked input, never provenance."""
import hashlib
import json
from pathlib import Path
import sys
import time
import traceback

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
started=time.monotonic()
from solver import solve
import_seconds=time.monotonic()-started


def main():
    index=int(sys.argv[1]);outpath=Path(sys.argv[2])
    freeze=json.loads((ROOT/'freeze.json').read_text())
    for name,digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
    panel=json.loads((ROOT/'panel.json').read_text());case=panel['cases'][index]
    try:
        result=solve(case)
        record=dict(status='completed',result=result,import_seconds=import_seconds,
                    worker_seconds=time.monotonic()-started)
        code=0
    except Exception as exc:
        record=dict(status='failed',id=case['id'],error=repr(exc),traceback=traceback.format_exc(),
                    import_seconds=import_seconds,worker_seconds=time.monotonic()-started)
        code=1
    with outpath.open('x') as out:json.dump(record,out,indent=2);out.write('\n')
    return code


if __name__=='__main__':raise SystemExit(main())
