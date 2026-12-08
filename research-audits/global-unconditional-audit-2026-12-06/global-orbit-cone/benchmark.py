"""Frozen ten-case comparison; every solver process has a separate time cap."""
import hashlib,json,subprocess,sys
from pathlib import Path
from random import Random
from time import perf_counter
from sympy import Matrix
from orbit_cone import energy,identity,integer_matrix,matmul,prepare,solve_prepared,transpose
HERE=Path(__file__).resolve().parent


def shift(n,tracks=1):
    return tuple(tuple((1 if i%n==j%n+1 else -1 if i%n==0 and j%n==n-1 else 0)
                       if i//n==j//n else 0 for j in range(n*tracks)) for i in range(n*tracks))


def convolution(f):
    n=len(f)
    return tuple(tuple(f[(i-j)%n]*(1 if i>=j else -1) for j in range(n)) for i in range(n))


def fixtures():
    rng=Random(20261206); cases=[]
    specs=[('filter',n,None) for n in (2,4,8,16)]
    specs += [('graph',n,q) for n in (2,4,8) for q in (8,16)]
    for kind,n,q in specs:
        if kind=='filter':
            f=[rng.randint(-3,3) for _ in range(n)]
            ff=matmul(transpose(convolution(f)),convolution(f))
            g=tuple(tuple(ff[i][j]+int(i==j) for j in range(n)) for i in range(n)); j=shift(n)
        else:
            f=[rng.randrange(q) for _ in range(n)]; fm=convolution(f)
            b=tuple(tuple(int(i==k) if i<n else fm[i-n][k] if k<n else q*int(i==k)
                          for k in range(2*n)) for i in range(2*n))
            g=matmul(transpose(b),b); j=shift(n,2)
        d=len(g); scramble=[list(row) for row in identity(d)]
        for _ in range(12):
            target,source=rng.sample(range(d),2); coefficient=rng.choice((-2,-1,1,2))
            for row in scramble: row[target]+=coefficient*row[source]
        gs=matmul(transpose(scramble),matmul(g,scramble))
        js=integer_matrix(Matrix(scramble).inv()*Matrix(j)*Matrix(scramble))
        cases.append(dict(name=f'{kind}-n{n}'+(f'-q{q}' if q else ''),degree=n,
                          gram=gs,action=js,filter_or_slope=f,modulus=q,scramble=scramble))
    return cases


def worker(index,mode):
    case=json.loads((HERE/'fixtures.json').read_text())[index]
    p=prepare(case['gram'],case['action'],case['degree'])
    result=solve_prepared(p,mode=mode,node_limit=100000,time_limit=19)
    shell=result.pop('shell')
    assert any(result['witness']) and energy(case['gram'],result['witness'])==result['incumbent']
    if result['status']=='complete': assert shell and len(shell)%(2*case['degree'])==0
    result['shell_size']=len(shell)
    result['shell_sha256']=hashlib.sha256(json.dumps(shell,separators=(',',':')).encode()).hexdigest()
    result['verified_basis_sha256']=hashlib.sha256(json.dumps(p['basis']).encode()).hexdigest()
    result['witness_checks']='PASS'
    print(json.dumps(result))


def main():
    cases=fixtures()
    (HERE/'fixtures.json').write_text(json.dumps(cases,indent=2)+'\n')
    frozen={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
            for name in ['PROTOCOL.md','orbit_cone.py','benchmark.py','fixtures.json']}
    (HERE/'freeze.json').write_text(json.dumps(frozen,indent=2)+'\n')
    result=dict(source_sha256=frozen,cases=[])
    for index,case in enumerate(cases):
        runs=[]
        for mode in ['none','coordinate','lex']:
            start=perf_counter()
            try:
                run=subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'worker',str(index),mode],
                                   capture_output=True,text=True,timeout=20)
                record=json.loads(run.stdout) if run.returncode==0 else dict(status='error',stderr=run.stderr,stdout=run.stdout)
            except subprocess.TimeoutExpired:
                record=dict(status='timeout',wall_cap_seconds=20)
            record.update(mode=mode,process_seconds=perf_counter()-start); runs.append(record)
        row=dict(name=case['name'],runs=runs)
        complete=[r for r in runs if r['status']=='complete']
        if len(complete)>1:
            assert len({r['minimum'] for r in complete})==1,row
            assert len({r['shell_sha256'] for r in complete})==1,row
            assert len({r['verified_basis_sha256'] for r in complete})==1,row
            row['complete_shell_comparison']='PASS'
        result['cases'].append(row)
        (HERE/'results.json').write_text(json.dumps(result,indent=2)+'\n')
        print(case['name'],[(r['mode'],r['status'],r.get('minimum'),r.get('counts',{}).get('enumeration_nodes')) for r in runs],flush=True)

if __name__=='__main__':
    if len(sys.argv)>1: worker(int(sys.argv[2]),sys.argv[3])
    else: main()
