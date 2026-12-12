"""Exclusive 200-second process-group cap; never reruns a frozen directory."""
import hashlib,json,os
from pathlib import Path
import signal,subprocess,sys,time
from record_io import write_json_exclusive
ROOT=Path(__file__).resolve().parent


def main():
    freeze=json.loads((ROOT/'freeze.json').read_text())
    for name,digest in freeze['sha256'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
    run=ROOT/'run';run.mkdir();started=time.monotonic()
    p=subprocess.Popen([sys.executable,'-B',str(ROOT/'run_panel.py')],cwd=ROOT,
                       stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True)
    status='exited'
    try:out,err=p.communicate(timeout=200)
    except subprocess.TimeoutExpired:status='timeout';os.killpg(p.pid,signal.SIGKILL);out,err=p.communicate()
    for name,data in [('stdout',out),('stderr',err)]:
        with (run/name).open('xb') as f:f.write(data)
    record=dict(status=status,returncode=p.returncode,cap_seconds=200,seconds=time.monotonic()-started,
                freeze_sha256=hashlib.sha256((ROOT/'freeze.json').read_bytes()).hexdigest())
    write_json_exclusive(run/'process.json',record)
    print(json.dumps(record));return 0 if status=='exited' and p.returncode==0 else 1


if __name__=='__main__':raise SystemExit(main())
