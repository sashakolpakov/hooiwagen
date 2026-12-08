"""One exclusive source seal and original-input construction, before timing."""
import sys,time
from pathlib import Path
from build_panel import build
from record_io import write,digest_file
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
SOURCES=['PROTOCOL.md','SOURCE_REVIEW.md','arithmetic.py','matrices.py','solver.py','build_panel.py','record_io.py','worker.py','freeze.py','run_panel.py','run_once.py','check_independent.py']
def main():
    started=time.perf_counter(); root=Path(__file__).resolve().parent
    assert not(root/'freeze.json').exists() and not(root/'panel.json').exists() and not(root/'run').exists()
    for name in SOURCES: assert(root/name).is_file(),name
    write(root/'panel.json',build())
    hashes={name:digest_file(root/name) for name in SOURCES+['panel.json']}
    write(root/'freeze.json',{'status':'SEALED','files':hashes,'limits':{'producer_seconds':15,'checker_seconds':15,'outer_seconds':35},'source_input_and_hash_seconds':time.perf_counter()-started})
if __name__=='__main__': main()
