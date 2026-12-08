"""Versioned adapter of ../public-line-cone/gp_exact_search.py.

No qfminim call. GP LLL and its triangular form are independently verified.
Node/time stops return an attaining incumbent and never certify optimality.
"""
from fractions import Fraction
import json,shutil,subprocess
from time import perf_counter
from flint import fmpz_mat


def energy(g,x):
    return sum(x[i]*g[i][j]*x[j] for i in range(len(g)) for j in range(len(g)))


def solve(gram,node_limit=100000,timeout=20):
    started=perf_counter();g=tuple(tuple(int(x) for x in row) for row in gram);d=len(g)
    assert d and all(len(row)==d for row in g) and all(g[i][j]==g[j][i] for i in range(d) for j in range(d))
    col=min(range(d),key=lambda j:g[j][j]);initial=tuple(int(i==col) for i in range(d));bound=energy(g,initial)
    assert bound>0
    literal='['+';'.join(','.join(map(str,row)) for row in g)+']'
    script='''default(realprecision,100);
gram=GRAM;
reduction=qflllgram(gram);
if(abs(matdet(reduction))!=1,error("nonunimodular reduction"));
h=reduction~*gram*reduction;
tri=qfgaussred(h);
D=matsize(gram)[1];
coords=vector(D)~;
best=vecmin(vector(D,j,h[j,j]));
col=1;while(h[col,col]!=best,col++);
winner=reduction[,col];
nodes=0;stopped=0;
print("basis=",vector(D,i,vector(D,j,reduction[i,j])));
print("tri=",vector(D,i,vector(D,j,Str(tri[i,j]))));
print("initial=",[best,Vec(winner)]);
visit(level,used)={
  nodes++;if(nodes>LIMIT,stopped=1;return());
  if(!level,if(used>0 && used<best,best=used;winner=reduction*coords);return());
  my(slack=best-1-used);if(slack<0,return());
  my(off=sum(i=level+1,D,tri[level,i]*coords[i]));
  my(b=denominator(off),a=numerator(off),rad=sqrtint(floor(slack*b^2/tri[level,level])));
  my(lo=ceil((-rad-a)/b),hi=floor((rad-a)/b));
  for(v=lo,hi,
    coords[level]=v;
    visit(level-1,used+tri[level,level]*(v+off)^2);
    if(stopped,return());
  );
};
visit(D,0);
if(winner~*gram*winner!=best,error("witness energy mismatch"));
print("result=",[if(stopped,"incomplete","complete"),best,Vec(winner),nodes]);
'''.replace('GRAM',literal).replace('LIMIT',str(int(node_limit)))
    timed_out=False
    try:
        process=subprocess.run([shutil.which('gp') or 'gp','-q','-f','-s','512000000'],input=script,text=True,capture_output=True,timeout=timeout)
        stdout,stderr=process.stdout,process.stderr
        if process.returncode:raise RuntimeError(stderr)
    except subprocess.TimeoutExpired as exc:
        timed_out=True;stdout=exc.stdout or '';stderr=exc.stderr or ''
        if isinstance(stdout,bytes):stdout=stdout.decode()
    values={}
    for line in stdout.splitlines():
        if not line.startswith(('basis=','tri=','initial=','result=')):continue
        try:values[line.split('=',1)[0]]=json.loads(line.split('=',1)[1])
        except json.JSONDecodeError:
            if not timed_out:raise
    checked=False
    if all(k in values for k in ['basis','tri','initial']):
        U=values['basis'];T=[[Fraction(x) for x in row] for row in values['tri']]
        assert len(U)==d and all(len(row)==d for row in U)
        assert all(isinstance(x,int) for row in U for x in row) and abs(int(fmpz_mat(U).det()))==1
        H=[[int(v) for v in row] for row in (fmpz_mat(U).transpose()*fmpz_mat(g)*fmpz_mat(U)).tolist()]
        assert all(T[k][k]>0 for k in range(d))
        def coeff(k,i):return Fraction(0) if i<k else Fraction(1) if i==k else T[k][i]
        assert all(sum(T[k][k]*coeff(k,i)*coeff(k,j) for k in range(d))==H[i][j] for i in range(d) for j in range(d))
        candidate_bound,candidate=values['initial'];candidate=tuple(candidate)
        assert any(candidate) and energy(g,candidate)==candidate_bound
        bound,initial=candidate_bound,candidate;checked=True
    if timed_out:
        return dict(status='incomplete',reason='external time limit',minimum=None,incumbent=bound,witness=initial,preparation_verified=checked,preparation=values,seconds=perf_counter()-started)
    if not checked or 'result' not in values:raise RuntimeError('Incomplete GP response: '+stderr[-1000:])
    status,best,winner,nodes=values['result'];winner=tuple(winner)
    assert status in ['complete','incomplete'] and any(winner) and all(isinstance(x,int) for x in winner)
    assert energy(g,winner)==best and best<=bound
    return dict(status=status,reason=None if status=='complete' else 'node limit',minimum=best if status=='complete' else None,
                incumbent=best,witness=winner,initial_bound=bound,enumeration_nodes=nodes,preparation_verified=True,preparation=values,seconds=perf_counter()-started)
