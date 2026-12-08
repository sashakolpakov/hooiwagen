"""Seal and execute one separately capped analytic calculation."""
import hashlib,json,os,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def main():
    assert not (ROOT/'freeze.json').exists() and not (ROOT/'results.json').exists()
    files=['PROTOCOL.md','calculate.py','run_once.py','../mixed-tensor-ransac-acquisition/panel.json']
    freeze=dict(sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files})
    with (ROOT/'freeze.json').open('x') as out:json.dump(freeze,out,indent=2);out.write('\n')
    start=time.monotonic()
    p=subprocess.Popen([sys.executable,'-B',str(ROOT/'calculate.py')],cwd=ROOT,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True)
    status='exited'
    try:stdout,stderr=p.communicate(timeout=30)
    except subprocess.TimeoutExpired:
        status='timeout';os.killpg(p.pid,signal.SIGKILL);stdout,stderr=p.communicate()
    for name,data in [('stdout',stdout),('stderr',stderr)]:
        with (ROOT/name).open('xb') as out:out.write(data)
    result=dict(status=status,returncode=p.returncode,seconds=time.monotonic()-start,cap_seconds=30,
        freeze_sha256=hashlib.sha256((ROOT/'freeze.json').read_bytes()).hexdigest())
    with (ROOT/'process.json').open('x') as out:json.dump(result,out,indent=2);out.write('\n')
    print(json.dumps(result));return 0 if status=='exited' and p.returncode==0 else 1

if __name__=='__main__':raise SystemExit(main())
