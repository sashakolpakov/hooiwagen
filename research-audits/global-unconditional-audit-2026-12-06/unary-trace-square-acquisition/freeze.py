"""Exclusive source seal and one constructor invocation after review only."""
import sys,time
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
SOURCES=['PROPOSAL.md','PROTOCOL.md','SOURCE_REVIEW.md','exact.py','field.py','lll.py','search.py','solver.py',
         'build_panel.py','controls.py','record_io.py','worker.py','run_panel.py','run_once.py','freeze.py','check_independent.py']
DEPENDENCIES=['../sparse-factor-unary-theta/panel.json','../sparse-factor-unary-theta/freeze.json',
              '../arithmetic-rounded-products/run/case_4.json','../arithmetic-rounded-products/run/case_4_process.json',
              '../arithmetic-rounded-products/run/case_6.json','../arithmetic-rounded-products/run/case_6_process.json']
def main():
    started=time.monotonic()
    assert not (ROOT/'panel.json').exists() and not (ROOT/'freeze.json').exists() and not (ROOT/'run').exists()
    assert all((ROOT/p).is_file() for p in SOURCES+DEPENDENCIES)
    t=time.monotonic()
    from build_panel import build
    panel=build();constructor=time.monotonic()-t;write(ROOT/'panel.json',panel)
    files=[dict(path=p,sha256=digest(ROOT/p),bytes=(ROOT/p).stat().st_size) for p in SOURCES+DEPENDENCIES+['panel.json']]
    write(ROOT/'freeze.json',dict(status='SEALED',files=files,constructor_seconds=constructor,
          constructor_and_prepublication_seconds=time.monotonic()-started,
          budgets=dict(main_case_seconds=30,controls_seconds=5,checker_seconds=90,aggregate_seconds=155,
                       coefficient_lll_seconds=10,lll_iterations=20000,child_seconds=5,child_nodes=100000)))
    print('sealed',digest(ROOT/'freeze.json'))
if __name__=='__main__':main()
