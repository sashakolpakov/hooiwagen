"""One constructor execution and one exclusive seal, only after review."""
import sys,time
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
SOURCES=['PROTOCOL.md','SOURCE_REVIEW.md','field.py','lll.py','solver.py','build_panel.py',
         'record_io.py','worker.py','freeze.py','run_panel.py','run_once.py','check_independent.py']
def main():
    started=time.monotonic()
    assert not (ROOT/'panel.json').exists() and not (ROOT/'freeze.json').exists() and not (ROOT/'run').exists()
    assert all((ROOT/p).is_file() for p in SOURCES)
    t=time.monotonic()
    from build_panel import build
    panel=build();constructor=time.monotonic()-t
    write(ROOT/'panel.json',panel)
    files=[dict(path=p,sha256=digest(ROOT/p),bytes=(ROOT/p).stat().st_size) for p in SOURCES+['panel.json']]
    record=dict(status='SEALED',files=files,constructor_seconds=constructor,
        constructor_and_prepublication_seconds=time.monotonic()-started,
        budgets=dict(producer_seconds=15,checker_seconds=20,aggregate_seconds=40,lll_iterations_per_case=20000))
    write(ROOT/'freeze.json',record)
    print('sealed',digest(ROOT/'freeze.json'))
if __name__=='__main__':main()
