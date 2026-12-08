"""One arithmetic acquisition and one independent verification, separately capped."""
import json,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def execute(script,stem):
    start=time.monotonic();p=subprocess.Popen([sys.executable,'-B',str(ROOT/script)],cwd=ROOT,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    status='exited'
    try:out,err=p.communicate(timeout=30)
    except subprocess.TimeoutExpired:status='timeout';p.kill();out,err=p.communicate()
    for suffix,data in [('stdout',out),('stderr',err)]:
        with (ROOT/(stem+'.'+suffix)).open('xb') as f:f.write(data)
    return dict(status=status,returncode=p.returncode,seconds=time.monotonic()-start,cap_seconds=30)
def main():
    started=time.monotonic();acquired=execute('certificate.py','acquisition')
    checked=execute('check_independent.py','independent')
    ok=all(r['status']=='exited' and r['returncode']==0 for r in (acquired,checked))
    if ok:
        result=json.loads((ROOT/'results.json').read_text());verification=json.loads((ROOT/'independent_results.json').read_text())
        ok=result['minimum_certified'] and verification['verification']=='PASS'
    summary=dict(status='PASS' if ok else 'FAIL',acquisition_process=acquired,checking_process=checked,seconds=time.monotonic()-started)
    with (ROOT/'summary.json').open('x') as out:json.dump(summary,out,indent=2);out.write('\n')
    return 0 if ok else 1
if __name__=='__main__':raise SystemExit(main())
