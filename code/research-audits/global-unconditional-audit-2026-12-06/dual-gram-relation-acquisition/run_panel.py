"""All case attempts and independent checking, inside the aggregate group."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
RUN=ROOT/'run'


def execute(command,seconds,stem):
    started=time.monotonic()
    process=subprocess.Popen(command,cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    status='exited'
    try:out,err=process.communicate(timeout=seconds)
    except subprocess.TimeoutExpired:
        status='timeout';process.kill();out,err=process.communicate()
    (RUN/(stem+'.stdout')).write_bytes(out);(RUN/(stem+'.stderr')).write_bytes(err)
    return dict(status=status,returncode=process.returncode,seconds=time.monotonic()-started,cap_seconds=seconds)


def main():
    started=time.monotonic();panel=json.loads((ROOT/'panel.json').read_text());cases=[]
    for index,case in enumerate(panel['cases']):
        target=RUN/f'case_{index}.json'
        process=execute([sys.executable,'-B',str(ROOT/'case_worker.py'),str(index),str(target)],20,f'case_{index}')
        record=dict(id=case['id'],index=index,process=process)
        if target.exists():record['record']=json.loads(target.read_text())
        else:record['record']=dict(status='no_completed_record')
        cases.append(record)
        with (RUN/'case_records.jsonl').open('a') as out:out.write(json.dumps(record)+'\n')
    results=dict(panel_sha256=hashlib.sha256((ROOT/'panel.json').read_bytes()).hexdigest(),
                 cases=cases,acquisition_process_seconds=time.monotonic()-started)
    with (RUN/'results.json').open('x') as out:json.dump(results,out,indent=2);out.write('\n')
    checking=execute([sys.executable,'-B',str(ROOT/'check_independent.py')],35,'independent')
    checks_passed=checking['status']=='exited' and checking['returncode']==0
    scientific_failures=[c['id'] for c in cases if c['process']['status']!='exited' or c['process']['returncode']!=0]
    summary=dict(verification='PASS' if checks_passed else 'FAIL',checking_process=checking,
                 failed_or_timed_out_cases=scientific_failures,seconds=time.monotonic()-started)
    with (RUN/'summary.json').open('x') as out:json.dump(summary,out,indent=2);out.write('\n')
    return 0 if checks_passed and not scientific_failures else 1


if __name__=='__main__':raise SystemExit(main())
