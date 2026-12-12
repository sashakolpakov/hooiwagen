"""Post hoc arithmetic optimization; compare with the immutable first panel."""
import hashlib,json,subprocess,sys
from pathlib import Path
from time import perf_counter
from orbit_cone import prepare,energy
from orbit_cone_v2 import solve_prepared
HERE=Path(__file__).resolve().parent


def worker(index):
    case=json.loads((HERE/'fixtures.json').read_text())[index]
    p=prepare(case['gram'],case['action'],case['degree'])
    r=solve_prepared(p,mode='lex',node_limit=100000,time_limit=19)
    shell=r.pop('shell')
    assert energy(case['gram'],r['witness'])==r['incumbent']
    r['shell_size']=len(shell)
    r['shell_sha256']=hashlib.sha256(json.dumps(shell,separators=(',',':')).encode()).hexdigest()
    r['verified_basis_sha256']=hashlib.sha256(json.dumps(p['basis']).encode()).hexdigest()
    r['witness_checks']='PASS'
    print(json.dumps(r))


def main():
    old=json.loads((HERE/'freeze.json').read_text())
    assert all(hashlib.sha256((HERE/name).read_bytes()).hexdigest()==value for name,value in old.items())
    freeze={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
            for name in ['V2_PROTOCOL.md','orbit_cone_v2.py','benchmark_v2.py','fixtures.json','results.json','orbit_cone.py']}
    (HERE/'v2_freeze.json').write_text(json.dumps(freeze,indent=2)+'\n')
    previous=json.loads((HERE/'results.json').read_text())['cases']
    output=dict(post_hoc_optimization=True,source_sha256=freeze,cases=[])
    for i,case in enumerate(previous):
        start=perf_counter()
        try:
            run=subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'worker',str(i)],capture_output=True,text=True,timeout=20)
            result=json.loads(run.stdout) if run.returncode==0 else dict(status='error',stderr=run.stderr,stdout=run.stdout)
        except subprocess.TimeoutExpired:
            result=dict(status='timeout',wall_cap_seconds=20)
        result['process_seconds']=perf_counter()-start
        baseline=next(r for r in case['runs'] if r['mode']=='lex')
        if result['status']=='complete':
            for field in ['minimum','shell_size','shell_sha256','verified_basis_sha256','counts','retained_leaves']:
                assert result[field]==baseline[field],(case['name'],field,result[field],baseline[field])
            result['frozen_lex_comparison']='PASS'
        output['cases'].append(dict(name=case['name'],run=result))
        (HERE/'v2_results.json').write_text(json.dumps(output,indent=2)+'\n')
        print(case['name'],result['status'],result.get('counts',{}).get('enumeration_nodes'),round(result.get('enumeration_seconds',0),5),flush=True)

if __name__=='__main__':
    if len(sys.argv)>1: worker(int(sys.argv[2]))
    else: main()
