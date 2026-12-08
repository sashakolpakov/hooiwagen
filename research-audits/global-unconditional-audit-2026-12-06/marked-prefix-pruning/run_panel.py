"""Single serial matched panel, with individually killed process groups."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from time import perf_counter,time
from backend import atomic_json,check_witness,COUNTERS

HERE=Path(__file__).resolve().parent
OUT=HERE/'run'
OUT.mkdir()
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
panel=json.loads((HERE/'panel.json').read_text())
aggregate_deadline=float(sys.argv[1])
started=perf_counter()

def process_group(command,folder,cap):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    wall=perf_counter();cap=max(0.001,min(cap,aggregate_deadline-time()))
    with (folder/'worker.stdout').open('w') as stdout,(folder/'worker.stderr').open('w') as stderr:
        p=subprocess.Popen(command,stdout=stdout,stderr=stderr,cwd=HERE,start_new_session=True)
        atomic_json(OUT/'active_group.json',{'pid':p.pid})
        timeout=False
        try:p.wait(timeout=cap)
        except subprocess.TimeoutExpired:
            timeout=True
            os.killpg(p.pid,signal.SIGKILL);p.wait()
        finally:atomic_json(OUT/'active_group.json',{'pid':None})
    record=dict(status='TIMEOUT' if timeout else ('PASS' if p.returncode==0 else 'FAIL'),
                returncode=p.returncode,wall_seconds=perf_counter()-wall,cap_seconds=cap)
    atomic_json(folder/'process.json',record)
    return record

def mode_call(index,prepared,prepared_path,folder,mode,limit=100000):
    folder.mkdir(parents=True)
    check_witness(panel[index]['gram'],*prepared['initial'])
    atomic_json(folder/'checkpoint.json',prepared['initial']+[[0]*len(COUNTERS)])
    command=[sys.executable,'-B',str(HERE/'worker.py'),'search',str(index),str(folder),
             '--prepared',str(prepared_path),'--mode',str(mode),'--node-limit',str(limit),
             '--soft-deadline',str(int((time()+2.70)*1000))]
    process=process_group(command,folder,3)
    if process['status']=='PASS' and (folder/'result.json').exists():
        answer=json.loads((folder/'result.json').read_text())
    else:
        best,witness,counts=json.loads((folder/'checkpoint.json').read_text())
        answer=dict(status='incomplete',minimum=None,incumbent=best,witness=witness,
                    counts=dict(zip(COUNTERS,counts)),counter_scope='last atomic checkpoint; lower bounds only',
                    initial_bound=prepared['initial'][0],mode=mode,node_limit=limit,
                    reason=process['status'],shared_basis_sha256=prepared['basis_sha256'])
    check_witness(panel[index]['gram'],answer['incumbent'],answer['witness'])
    answer['witness_verified_original_gram']=True
    answer['reference_minimum']=panel[index]['reference_minimum']
    answer['complete_answer_matches_reference']=(answer['minimum']==answer['reference_minimum']) if answer['status']=='complete' else None
    answer['process']=process
    atomic_json(folder/'reported.json',answer)
    return answer

report={'cases':[],'budget_checks':[],'checks':{},'status':'running'}
prepared_cases={}
for index,fixture in enumerate(panel):
    if time()>=aggregate_deadline:
        report['cases'].append({'name':fixture['name'],'status':'unstarted: aggregate cap'})
        continue
    print(json.dumps({'start_fixture':fixture['name']}),flush=True)
    folder=OUT/fixture['name'];setup=folder/'setup';setup.mkdir(parents=True)
    command=[sys.executable,'-B',str(HERE/'worker.py'),'prepare',str(index),str(setup)]
    process=process_group(command,setup,10)
    case={'name':fixture['name'],'dimension':len(fixture['gram']),
          'degree':fixture['degree'],'setup_process':process,'modes':[]}
    if process['status']=='PASS' and (setup/'prepared.json').exists():
        prepared=json.loads((setup/'prepared.json').read_text());prepared_cases[index]=prepared
        case['setup']=dict(metadata=prepared['metadata'],timing_ms=prepared['timing_ms'],
                           verification_seconds=prepared['verification_seconds'],
                           gp_process_seconds=prepared['gp_process_seconds'],
                           total_seconds=prepared['total_seconds'],
                           initial_bound=prepared['initial'][0],basis_sha256=prepared['basis_sha256'])
        for mode in range(4):
            if time()>=aggregate_deadline:
                case['modes'].append({'mode':mode,'status':'unstarted: aggregate cap'});continue
            answer=mode_call(index,prepared,setup/'prepared.json',folder/f'mode-{mode}',mode)
            case['modes'].append(answer)
    else:
        case['status']='shared preparation did not complete'
        g=fixture['gram'];col=min(range(len(g)),key=lambda j:g[j][j])
        initial=[int(i==col) for i in range(len(g))]
        check_witness(g,g[col][col],initial)
        case['fallback_incumbent']=g[col][col];case['fallback_witness']=initial
    report['cases'].append(case)
    atomic_json(OUT/'results.json',report)
    print(json.dumps({'finished_fixture':fixture['name'],'setup':process['status'],
                      'modes':[a['status'] for a in case['modes']]}),flush=True)

if 0 in prepared_cases:
    prepared=dict(prepared_cases[0]);h=prepared['gram'];basis=prepared['basis']
    column=max(range(len(h)),key=lambda j:h[j][j])
    prepared['initial']=[h[column][column],[row[column] for row in basis]]
    path=OUT/'budget_prepared.json';atomic_json(path,prepared)
    for limit in range(9):
        for mode in range(4):
            if time()>=aggregate_deadline:break
            folder=OUT/'budget'/f'limit-{limit}-mode-{mode}'
            answer=mode_call(0,prepared,path,folder,mode,limit)
            report['budget_checks'].append(answer)
            atomic_json(OUT/'results.json',report)

for name in ('independent_tiny.py','check_artifacts.py'):
    if time()>=aggregate_deadline:
        report['checks'][name]={'status':'unstarted: aggregate cap'};continue
    atomic_json(OUT/'results.json',report)
    report['checks'][name]=process_group([sys.executable,'-B',str(HERE/name)],OUT/name.removesuffix('.py'),10)
verified=all(r['status']=='PASS' for r in report['checks'].values()) and len(report['checks'])==2
verified=verified and all(case.get('setup_process',{}).get('status')!='FAIL' for case in report['cases'])
verified=verified and all(r.get('process',{}).get('status')!='FAIL' and
                         r.get('complete_answer_matches_reference') is not False
                         for case in report['cases'] for r in case.get('modes',[]))
verified=verified and all(r.get('process',{}).get('status')!='FAIL' and
                         r.get('complete_answer_matches_reference') is not False
                         for r in report['budget_checks'])
report['verification_status']='PASS' if verified else 'FAIL'
report['status']='finished';report['wall_seconds']=perf_counter()-started
atomic_json(OUT/'results.json',report)
print(json.dumps({'status':'finished','seconds':report['wall_seconds'],
                  'cases':len(report['cases']),'budget_checks':len(report['budget_checks']),
                  'verification':report['verification_status']}),flush=True)
sys.exit(0 if verified else 1)
