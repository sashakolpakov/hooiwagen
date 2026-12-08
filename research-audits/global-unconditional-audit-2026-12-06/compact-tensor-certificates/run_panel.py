"""One frozen execution, including independent verification under the same cap."""
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter
import traceback

started=perf_counter()
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
from verifier import run_case

HERE=Path(__file__).resolve().parent
OUT=HERE/'run';OUT.mkdir()
panel=json.loads((HERE/'panel.json').read_text())
setup=perf_counter()-started
matches=[];statuses=[]
with (OUT/'results.jsonl').open('x') as handle:
    for case in panel:
        print(json.dumps({'started':case['name']}),flush=True)
        try:
            result=run_case(case,case.get('work_limit',2000000),case.get('bit_limit',200000))
        except BaseException:
            result={'status':'error','traceback':traceback.format_exc(),'excludes':None}
        match=result['status']==case['expected_status']
        if 'expected_excludes' in case:match=match and result.get('excludes')==case['expected_excludes']
        matches.append(match);statuses.append(result['status'])
        record={'name':case['name'],'matches_preregistered_status':match,'result':result}
        handle.write(json.dumps(record,sort_keys=True)+'\n');handle.flush()
    main_seconds=perf_counter()-started

checks={}
for script in ('check_kernels.py','check_amplification.py'):
    begin=perf_counter()
    process=subprocess.run([sys.executable,'-B',str(HERE/script)],cwd=HERE,text=True,capture_output=True)
    (OUT/(script+'.stdout')).write_text(process.stdout)
    (OUT/(script+'.stderr')).write_text(process.stderr)
    checks[script]={'returncode':process.returncode,'seconds':perf_counter()-begin,
                    'status':'PASS' if process.returncode==0 else 'FAIL'}
passed=all(matches) and all(c['status']=='PASS' for c in checks.values())
summary={'status':'PASS' if passed else 'FAIL','cases':len(panel),
         'all_statuses_match':all(matches),'statuses':statuses,
         'setup_seconds':setup,'main_phase_seconds':main_seconds,
         'independent_checks':checks,'total_seconds':perf_counter()-started}
with (OUT/'summary.json').open('x') as handle:
    json.dump(summary,handle,indent=2,sort_keys=True);handle.write('\n')
print(json.dumps(summary,sort_keys=True))
sys.exit(0 if passed else 1)
