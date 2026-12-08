"""Additional known nonprincipal-ideal fixture; see NONFREE_PROTOCOL.md."""
import hashlib,json,subprocess,sys
from pathlib import Path
from time import perf_counter
from sympy import Matrix
from orbit_cone import integer_matrix,prepare,solve_prepared,energy
from benchmark import shift
HERE=Path(__file__).resolve().parent

def worker(mode):
    n,p,w=32,193,94
    B=Matrix.eye(n); B[0,0]=p
    for j in range(1,n):B[0,j]=-pow(w,j,p)
    g=integer_matrix(B.T*B)
    action=integer_matrix(B.inv()*Matrix(shift(n))*B)
    prepared=prepare(g,action,n)
    r=solve_prepared(prepared,mode=mode,node_limit=100000,time_limit=19)
    assert energy(g,r['witness'])==r['incumbent']
    shell=r.pop('shell')
    r['shell_size']=len(shell)
    r['shell_sha256']=hashlib.sha256(json.dumps(shell,separators=(',',':')).encode()).hexdigest()
    r['witness_checked']=True
    print(json.dumps(r))

def main():
    rows=[]
    for mode in ['none','lex']:
        start=perf_counter()
        try:
            run=subprocess.run([sys.executable,'-B',__file__,'worker',mode],capture_output=True,text=True,timeout=20)
            r=json.loads(run.stdout) if run.returncode==0 else {'status':'error','stdout':run.stdout,'stderr':run.stderr}
        except subprocess.TimeoutExpired:
            r={'status':'timeout','wall_cap_seconds':20}
        r.update(mode=mode,process_seconds=perf_counter()-start); rows.append(r)
    complete=[r for r in rows if r['status']=='complete']
    if len(complete)==2:
        assert complete[0]['minimum']==complete[1]['minimum']
        assert complete[0]['shell_sha256']==complete[1]['shell_sha256']
    report={'fixture':'degree32 ideal (193,X-94), coefficient metric','runs':rows,
            'complete_shell_comparison':'PASS' if len(complete)==2 else 'not available',
            'source_sha256':{f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in ['NONFREE_PROTOCOL.md','check_nonfree.py','orbit_cone.py']}}
    (HERE/'nonfree_results.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    if len(sys.argv)>1:worker(sys.argv[2])
    else:main()
