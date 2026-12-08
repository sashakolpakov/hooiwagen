"""Input validation, bounded metric reduction, and exact rational orbit charts."""
import json,shutil,subprocess,time
from math import lcm
from exact import *

def validate(data,work):
    n=int(data['n']);assert n>=2 and n&(n-1)==0
    original=matrix(data['G']);j=matrix(data['J']);d=2*n
    assert original.nrows()==original.ncols()==j.nrows()==j.ncols()==d
    assert original==original.transpose();integer(j)
    assert power(j,n)==-eye(d) and j.transpose()*original*j==original
    denominator=lcm(*(frac(x).denominator for row in original.tolist() for x in row))
    g=matrix(integer(original*denominator).tolist());gs(g)
    work.charge('input_validation');work.see(frows(g)+frows(j))
    best_index=min(range(d),key=lambda k:g[k,k]);witness=[int(i==best_index) for i in range(d)]
    return g,j,denominator,content(g),witness

def reduce(g,j,work,timeout=5):
    started=time.perf_counter();d=g.nrows();u=eye(d);timed_out=False;error=None
    literal='['+';'.join(','.join(str(int(x)) for x in row) for row in g.tolist())+']'
    script='g='+literal+';u=matid('+str(d)+');print("basis=",vector('+str(d)+',i,vector('+str(d)+',j,u[i,j])));\nu=qflllgram(g);if(abs(matdet(u))!=1,error("nonunimodular"));print("basis=",vector('+str(d)+',i,vector('+str(d)+',j,u[i,j])));print("complete=1");\n'
    try:
        p=subprocess.run([shutil.which('gp') or 'gp','-q','-f','-s','512000000'],input=script,text=True,capture_output=True,timeout=timeout)
        stdout,stderr=p.stdout,p.stderr
        if p.returncode:error='GP exit '+str(p.returncode)
    except subprocess.TimeoutExpired as e:
        timed_out=True;stdout=e.stdout or '';stderr=e.stderr or ''
        if isinstance(stdout,bytes):stdout=stdout.decode()
        if isinstance(stderr,bytes):stderr=stderr.decode()
    accepted=0;rejected=[]
    for line in stdout.splitlines():
        if not line.startswith('basis='):continue
        try:
            candidate=matrix(json.loads(line[6:]));assert candidate.nrows()==candidate.ncols()==d
            integer(candidate);assert abs(candidate.det())==1
        except (ValueError,AssertionError,TypeError) as exc:
            rejected.append(repr(exc));continue
        u=candidate;accepted+=1;work.charge('verified_metric_basis_checkpoints')
    h=u.transpose()*g*u;action=u.inv()*j*u;integer(action)
    mu,piv=gs(h)
    lll=all(abs(mu[i][k])<=F(1,2) for i in range(d) for k in range(i)) and all(piv[i]>=(F(3,4)-mu[i][i-1]**2)*piv[i-1] for i in range(1,d))
    complete=not timed_out and error is None and not rejected and 'complete=1' in stdout and lll
    col=min(range(d),key=lambda k:h[k,k]);witness=column(u,col)
    return u,action,dict(U=mrows(u),gram=mrows(h),action=mrows(action),unimodular_verified=True,
        lll_complete=complete,lll_conditions=lll,timed_out=timed_out,error=error,
        basis_checkpoints=accepted,rejected_basis_records=rejected,gs_pivots=[str(x) for x in piv],seconds=time.perf_counter()-started,
        stdout=stdout,stderr=stderr,witness=[int(x) for x in witness],witness_energy=int(h[col,col]))

def chart(g,j,u,reduced_action,field):
    n=field.n;d=2*n;work=field.work
    def orbit(v):
        cols=[]
        for _ in range(n):cols.append(column(v,0));v=reduced_action*v;work.charge('chart_orbit_steps')
        return matrix(list(map(list,zip(*cols))))
    first=orbit(matrix([[int(i==0)] for i in range(d)]));assert first.rank()==n
    index=next(k for k in range(d) if hstack(first,matrix([[int(i==k)] for i in range(d)])).rank()>n)
    second=orbit(matrix([[int(i==index)] for i in range(d)]));local=hstack(first,second);c=u*local
    assert c.rank()==d
    ci=c.inv();s=field.matrix(field.zeta);assert j*c==c*blockdiag(s,s)
    gram=c.transpose()*g*c
    h=[[tuple(frac(gram[a*n,b*n+k]) for k in range(n)) for b in range(2)] for a in range(2)]
    assert h[1][0]==field.conj(h[0][1]) and all(h[a][a]==field.conj(h[a][a]) for a in range(2))
    blocks=[[field.matrix(h[a][b]).transpose() for b in range(2)] for a in range(2)]
    expected=matrix([[blocks[a][b][i,k] for b in range(2) for k in range(n)] for a in range(2) for i in range(n)])
    assert expected==gram
    determinant=field.add(field.mul(h[0][0],h[1][1]),field.neg(field.mul(h[0][1],h[1][0])))
    invdet=field.inv(determinant)
    hi=[[field.mul(invdet,x) for x in row] for row in [[h[1][1],field.neg(h[0][1])],[field.neg(h[1][0]),h[0][0]]]]
    work.charge('rational_orbit_charts');work.see(frows(c)+frows(ci))
    return c,ci,h,hi,dict(first_seed=0,second_seed=index,C=mrows(c),C_inverse=mrows(ci),gram=mrows(gram),H=h,H_inverse=hi)
