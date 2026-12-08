"""One producer process; each final kernel is published exactly once."""
import json,sys,time,traceback
from pathlib import Path
from record_io import write,digest
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'
def read(p):return json.loads(p.read_text())
def main():
    started=time.monotonic();panel=read(ROOT/'panel.json');ph=digest(ROOT/'panel.json');count=[0]
    controls_ref=None;kernel_ref=None;source_hashes={k:v['sha256'] for k,v in panel['sources'].items()}
    def checkpoint(result):
        k=count[0];count[0]+=1
        write(RUN/f'checkpoint_{k:04d}.json',dict(panel_sha256=ph,source_sha256=source_hashes,result=result))
    def save_kernel(result):
        nonlocal kernel_ref
        target=RUN/'kernel.json';write(target,dict(panel_sha256=ph,source_sha256=source_hashes,result=result))
        kernel_ref=dict(path=target.name,sha256=digest(target));return kernel_ref
    try:
        for source in panel['sources'].values():assert digest(ROOT/source['path'])==source['sha256']
        from controls import run
        target=RUN/'controls.json';write(target,dict(panel_sha256=ph,result=run()))
        controls_ref=dict(path=target.name,sha256=digest(target))
        from solver import solve
        prior=read(ROOT/panel['sources']['acquisition_case']['path'])['result']
        oldpower=read(ROOT/panel['sources']['power_row']['path'])['result']
        result=solve(panel['original_input'],prior,oldpower,save_kernel,checkpoint)
        record=dict(status='completed',result=result)
    except BaseException as exc:
        traceback.print_exc();record=dict(status='failed',error=repr(exc))
    record.update(panel_sha256=ph,source_sha256=source_hashes,controls=controls_ref,kernel=kernel_ref,
                  checkpoint_count=count[0],internal_seconds=time.monotonic()-started)
    write(RUN/'producer.json',record);return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
