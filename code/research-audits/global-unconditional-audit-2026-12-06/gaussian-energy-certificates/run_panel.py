"""Single fixed construction run, then independent checking; no overwrite."""
import json,pathlib,subprocess,sys,time
from solver import compile_case

def main():
    started=time.perf_counter();root=pathlib.Path(__file__).resolve().parent
    out=root/'run';out.mkdir()
    panel=json.loads((root/'panel.json').read_text());rows=[]
    with (out/'results.jsonl').open('x') as handle,(out/'started.jsonl').open('x') as starts:
        for case in panel:
            starts.write(json.dumps({'name':case['name'],'elapsed_seconds':time.perf_counter()-started})+'\n');starts.flush()
            try:result=compile_case(case)
            except BaseException as error:
                result={'status':'error','error_type':type(error).__name__,'reason':str(error)}
            row={'name':case['name'],'result':result,'matches_expected':result['status']==case['expected']}
            rows.append(row);handle.write(json.dumps(row,sort_keys=True)+'\n');handle.flush()
    phase=time.perf_counter();check=subprocess.run(
        [sys.executable,'-B',str(root/'check_independent.py')],cwd=root,capture_output=True,text=True)
    (out/'checker.stdout').write_text(check.stdout);(out/'checker.stderr').write_text(check.stderr)
    passed=all(row['matches_expected'] for row in rows) and check.returncode==0
    summary={'status':'PASS' if passed else 'FAIL','cases':len(rows),
             'all_statuses_match':all(row['matches_expected'] for row in rows),
             'construction_case_seconds':sum(row['result'].get('seconds',0) for row in rows),
             'checker_seconds_including_startup':time.perf_counter()-phase,
             'checker_returncode':check.returncode,'worker_seconds':time.perf_counter()-started,
             'statuses':[row['result']['status'] for row in rows]}
    with (out/'summary.json').open('x') as handle:json.dump(summary,handle,indent=2,sort_keys=True)
    print(json.dumps(summary,sort_keys=True));return 0 if passed else 1

if __name__=='__main__':raise SystemExit(main())
