"""New call to a pinned bounded core; no saved answer is an input."""
import importlib.util,json,sys,time,traceback
from pathlib import Path
from record_io import write
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
def main():
    prefix=Path(sys.argv[1]);data=json.loads(prefix.with_suffix('.input.json').read_text());started=time.perf_counter()
    spec=importlib.util.spec_from_file_location('pinned_unary_core',HERE.parent/'sparse-factor-unary-theta/solver.py');module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    def checkpoint(result):write(prefix.with_suffix('.checkpoint.json'),result,exclusive=False)
    try:result=module.solve(data,checkpoint);status='PASS'
    except Exception as error:result=dict(status='ERROR',error=repr(error),traceback=traceback.format_exc());status='FAIL'
    write(prefix.with_suffix('.json'),dict(process_status=status,result=result,worker_seconds=time.perf_counter()-started))
    return int(status!='PASS')
if __name__=='__main__':raise SystemExit(main())
