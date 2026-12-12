"""Seal and run the fixed certificate once under an aggregate70-second cap."""
import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
FILES=['PROTOCOL.md','certificate.py','check_independent.py','run_panel.py','run_once.py',
       '../mixed-tensor-ransac-acquisition/panel.json','../mixed-tensor-ransac-acquisition/freeze.json',
       '../mixed-tensor-pointwise-diagnostic/results.json','../mixed-tensor-pointwise-diagnostic/process.json',
       '../normalized-norm-relation-acquisition/run/results.json']
def main():
    assert not (ROOT/'freeze.json').exists() and not (ROOT/'results.json').exists()
    provenance=dict(sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in FILES})
    old=json.loads((ROOT/'../normalized-norm-relation-acquisition/run/results.json').read_text())['cases'][2]
    diagnostic=json.loads((ROOT/'../mixed-tensor-pointwise-diagnostic/process.json').read_text())
    provenance['inherited_input_preprocessing_seconds']=old['process']['seconds']
    provenance['preceding_full_diagnostic_seconds']=diagnostic['seconds']
    with (ROOT/'freeze.json').open('x') as out:json.dump(provenance,out,indent=2);out.write('\n')
    started=time.monotonic();p=subprocess.Popen([sys.executable,'-B',str(ROOT/'run_panel.py')],cwd=ROOT,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True)
    status='exited'
    try:out,err=p.communicate(timeout=70)
    except subprocess.TimeoutExpired:status='timeout';os.killpg(p.pid,signal.SIGKILL);out,err=p.communicate()
    for name,data in [('stdout',out),('stderr',err)]:
        with (ROOT/name).open('xb') as f:f.write(data)
    record=dict(status=status,returncode=p.returncode,cap_seconds=70,seconds=time.monotonic()-started,
        freeze_sha256=hashlib.sha256((ROOT/'freeze.json').read_bytes()).hexdigest())
    with (ROOT/'process.json').open('x') as out:json.dump(record,out,indent=2);out.write('\n')
    print(json.dumps(record));return 0 if status=='exited' and p.returncode==0 else 1
if __name__=='__main__':raise SystemExit(main())
