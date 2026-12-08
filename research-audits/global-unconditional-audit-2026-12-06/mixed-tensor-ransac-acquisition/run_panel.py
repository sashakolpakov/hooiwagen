"""One fixed four-input normalized comparison; all failed work remains recorded."""
import hashlib,json
from pathlib import Path
import subprocess,sys,time
from record_io import write_json_exclusive
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent;RUN=ROOT/'run'


def execute(command,seconds,stem):
    started=time.monotonic();p=subprocess.Popen(command,cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    status='exited'
    try:out,err=p.communicate(timeout=seconds)
    except subprocess.TimeoutExpired:status='timeout';p.kill();out,err=p.communicate()
    for suffix,data in [('stdout',out),('stderr',err)]:
        with (RUN/(stem+'.'+suffix)).open('xb') as f:f.write(data)
    return dict(status=status,returncode=p.returncode,seconds=time.monotonic()-started,cap_seconds=seconds)


def main():
    started=time.monotonic();panel=json.loads((ROOT/'panel.json').read_text());cases=[]
    for index,case in enumerate(panel['cases']):
        target=RUN/f'case_{index}.json'
        process=execute([sys.executable,'-B',str(ROOT/'case_worker.py'),str(index),str(target)],45,f'case_{index}')
        if target.exists():
            data=None
            try:data=target.read_bytes();case_record=json.loads(data)
            except (ValueError,OSError) as error:
                case_record=dict(status='malformed_record',error=repr(error),sha256=hashlib.sha256(data).hexdigest() if data is not None else None)
        else:case_record=dict(status='no_completed_record')
        record=dict(id=case['id'],index=index,process=process,
                    record=case_record,
                    checkpoints={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in RUN.glob(f'case_{index}.*.json')})
        cases.append(record)
        write_json_exclusive(RUN/f'case_attempt_{index}.json',record)
        with (RUN/'case_records.jsonl').open('a') as out:out.write(json.dumps(record)+'\n')
    result=dict(panel_sha256=hashlib.sha256((ROOT/'panel.json').read_bytes()).hexdigest(),cases=cases,
                acquisition_process_seconds=time.monotonic()-started)
    write_json_exclusive(RUN/'results.json',result)
    checking=execute([sys.executable,'-B',str(ROOT/'check_independent.py')],90,'independent')
    verified=checking['status']=='exited' and checking['returncode']==0
    failures=[c['id'] for c in cases if c['process']['status']!='exited' or c['process']['returncode']!=0 or c['record']['status']!='completed']
    summary=dict(verification='PASS' if verified else 'FAIL',checking_process=checking,
                 failed_or_timed_out_cases=failures,seconds=time.monotonic()-started)
    write_json_exclusive(RUN/'summary.json',summary)
    return 0 if verified and not failures else 1


if __name__=='__main__':raise SystemExit(main())
