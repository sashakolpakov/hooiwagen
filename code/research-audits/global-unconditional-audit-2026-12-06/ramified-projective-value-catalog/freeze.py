"""Exclusive one-time construction/seal, only after source review."""
import time
from pathlib import Path
from build_panel import build
from record_io import write,digest_file
SOURCES=['PROTOCOL.md','SOURCE_REVIEW.md','field.py','solver.py','build_panel.py','record_io.py','worker.py','freeze.py','run_panel.py','run_once.py','check_independent.py']
def main():
    started=time.perf_counter(); root=Path(__file__).resolve().parent
    assert not(root/'freeze.json').exists() and not(root/'panel.json').exists() and not(root/'run').exists()
    for name in SOURCES: assert(root/name).is_file(),name
    write(root/'panel.json',build())
    hashes={name:digest_file(root/name) for name in SOURCES+['panel.json']}
    write(root/'freeze.json',{'status':'SEALED','files':hashes,'limits':{'producer_seconds':30,'checker_seconds':60,'outer_seconds':95},'source_input_and_hash_seconds':time.perf_counter()-started})
if __name__=='__main__': main()
