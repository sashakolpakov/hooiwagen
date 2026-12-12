"""Single bounded producer process; complete cases are durable checkpoints."""
import json,sys,time,traceback
from pathlib import Path
from record_io import write,digest_file
from solver import solve
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
def main():
    root=Path(__file__).resolve().parent; started=time.perf_counter()
    panel=json.loads((root/'panel.json').read_text()); completed=[]
    for j,inp in enumerate(panel['cases']):
        try:
            result=solve(inp); record={'input':inp,'result':result}
        except Exception:
            write(root/'run'/f'case_{j}_error.json',{'input':inp,'traceback':traceback.format_exc()}); raise
        write(root/'run'/f'case_{j}.json',record); completed.append(record)
    write(root/'run'/'results.json',{'status':'COMPLETE','panel_sha256':digest_file(root/'panel.json'),'cases':completed,'producer_seconds':time.perf_counter()-started})
if __name__=='__main__': main()
