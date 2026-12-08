"""Enforce frozen hashes, exclusive outputs and one aggregate process cap."""
import hashlib,json,os,pathlib,signal,subprocess,sys,time

def main():
    root=pathlib.Path(__file__).resolve().parent
    seal=json.loads((root/'freeze.json').read_text())
    for name,digest in seal['sha256'].items():
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,(name,'changed after freeze')
    assert not(root/'run').exists() and not(root/'process.json').exists()
    started=time.perf_counter()
    with (root/'process.stdout').open('x') as stdout,(root/'process.stderr').open('x') as stderr:
        process=subprocess.Popen([sys.executable,'-B',str(root/'run_panel.py')],cwd=root,
                                 stdout=stdout,stderr=stderr,start_new_session=True)
        try:
            code=process.wait(timeout=30);status='PASS' if code==0 else 'FAIL'
        except subprocess.TimeoutExpired:
            os.killpg(process.pid,signal.SIGKILL);code=process.wait();status='TIMEOUT'
    record={'status':status,'returncode':code,'wall_seconds':time.perf_counter()-started,
            'cap_seconds':30,'cap_includes_startup_and_independent_checks':True}
    with (root/'process.json').open('x') as handle:json.dump(record,handle,indent=2,sort_keys=True)
    print(json.dumps(record,sort_keys=True));return 0 if status=='PASS' else 1

if __name__=='__main__':raise SystemExit(main())
