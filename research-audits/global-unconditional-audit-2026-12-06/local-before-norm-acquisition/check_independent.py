"""Independent exact certificate checker; imports no producer or old core.

Field arithmetic uses Q(i)[r]/(r^2-2), unlike the producer's zeta basis.
The kernel uses diagonal-coordinate substitution, not a permanent.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, lcm
from pathlib import Path
import copy
import hashlib
import json
import os
import re
import sys
import tempfile
import time
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

ZERO=(F(0),)*4
ONE=(F(1),F(0),F(0),F(0))
I=(F(0),F(1),F(0),F(0))
R=(F(0),F(0),F(1),F(0))
ZETA=(F(0),F(0),F(1,2),F(1,2))

def ga(a,b):return (a[0]+b[0],a[1]+b[1])
def gm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def gi(a):
    n=a[0]*a[0]+a[1]*a[1];assert n
    return (a[0]/n,-a[1]/n)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def sc(a,c):return tuple(x*c for x in a)
def mul(a,b):
    ac=gm(a[:2],b[:2]);bd=gm(a[2:],b[2:])
    return ga(ac,(2*bd[0],2*bd[1]))+ga(gm(a[:2],b[2:]),gm(a[2:],b[:2]))
def inv(a):
    aa=gm(a[:2],a[:2]);bb=gm(a[2:],a[2:]);den=gi((aa[0]-2*bb[0],aa[1]-2*bb[1]))
    return gm(a[:2],den)+tuple(-v for v in gm(a[2:],den))
def div(a,b):return mul(a,inv(b))
def cj(a):return (a[0],-a[1],a[2],-a[3])
def pw(a,k):
    out=ONE
    for _ in range(k):out=mul(out,a)
    return out
def fs(xs):
    out=ZERO
    for x in xs:out=add(out,x)
    return out
def E(x):
    x=[F(v) for v in x];assert len(x)==4
    return (x[0],x[2],(x[1]-x[3])/2,(x[1]+x[3])/2)
def zc(a):return (a[0],a[2]+a[3],a[1],a[3]-a[2])
BASIS=tuple(pw(ZETA,j) for j in range(4))
PI=sub(ONE,ZETA)
def nr(a):
    assert cj(a)==a
    return a[0]*a[0]-2*a[2]*a[2]
def totally_positive(a):
    assert cj(a)==a and a[0]>0 and nr(a)>0
def mat(rows):return sp.Matrix([[sp.Rational(F(x).numerator,F(x).denominator) for x in row] for row in rows])
def rows(m):return [[F(m[i,j]) for j in range(m.cols)] for i in range(m.rows)]
def ints(m):return all(F(v).denominator==1 for v in m)
def mm(a):return sp.Matrix.hstack(*(sp.Matrix(zc(mul(a,b))) for b in BASIS))
def flatten(c):return list(zc(c[0])+zc(c[1]))
def coeff(v):return E(list(v[:4])),E(list(v[4:]))
def val(x,y):return mul(pw(x,2),y),mul(x,pw(y,2))
def eqfield(a,b):assert E(a)==b
def gs(g):
    g=rows(g);n=len(g);mu=[[F(0) for _ in range(n)] for _ in range(n)];ds=[]
    for i in range(n):
        for j in range(i):mu[i][j]=(g[i][j]-sum(mu[i][k]*mu[j][k]*ds[k] for k in range(j)))/ds[j]
        ds.append(g[i][i]-sum(mu[i][k]**2*ds[k] for k in range(i)));assert ds[-1]>0
    return mu,ds
def index_of_columns(a):
    assert ints(a)
    s=smith_normal_form(a.applyfunc(int),domain=sp.ZZ)
    vals=[abs(int(s[i,i])) for i in range(min(s.shape))]
    assert len(vals)>=a.rows and all(vals[:a.rows])
    out=1
    for v in vals[:a.rows]:out*=v
    return out
def equal_lattices(a,b):
    assert a.rows==a.cols==b.rows==b.cols and a.det() and b.det()
    assert ints(a.inv()*b) and ints(b.inv()*a)
def check_lattice(rec,gen):
    assert mat(rec['generators'])==gen
    den=lcm(*(F(v).denominator for v in gen));assert rec['denominator']==den
    a=gen*den;h=mat(rec['integer_basis']);b=mat(rec['basis'])
    assert ints(a) and h.shape==(gen.rows,gen.rows) and ints(h) and h.det()
    assert b==h/den and ints(h.inv()*a)
    assert abs(int(h.det()))==index_of_columns(a)
    return b
def check_ideal(rec,gens):
    assert [E(x) for x in rec['field_generators']]==gens
    gen=sp.Matrix.hstack(*(sp.Matrix(zc(mul(x,b))) for x in gens for b in BASIS))
    b=check_lattice(rec,gen);assert b.shape==(4,4)
    n=abs(F(b.det()));assert F(rec['norm'])==n
    return n,b
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def write_exclusive(path,obj):
    path=Path(path);fd,name=tempfile.mkstemp(prefix=path.name+'.tmp.',dir=path.parent)
    with os.fdopen(fd,'w') as out:
        json.dump(obj,out,indent=2,sort_keys=True);out.write('\n');out.flush();os.fsync(out.fileno())
    os.link(name,path);os.unlink(name)

def fixture(case):
    s=sp.zeros(4)
    for j in range(3):s[j+1,j]=1
    s[0,3]=-1;j=sp.diag(s,s)
    if case==0:
        r=s-s**3;a=sp.eye(4)+r;g=3*sp.eye(4)+r;q=2**60
        t=sp.eye(8);t[:4,4:]=-a
        gram=t.T*sp.diag(q*g,g)*t
        return dict(id='non_gaussian_local_cubic',gram=gram,action=j,cap=2**22)
    return dict(id='isotropic_complete_bank_decline',gram=sp.eye(8),action=j,cap=2)

def check_input(data,case):
    expected=fixture(case)
    assert data['id']==expected['id'] and int(data['cap'])==expected['cap']
    g=mat(data['gram']);j=mat(data['action']);assert g==expected['gram'] and j==expected['action']
    assert g==g.T and ints(g) and ints(j);gs(g)
    assert j**4==-sp.eye(8) and j.T*g*j==g
    return g,j

def recover_h(g):
    tr=sp.Matrix(4,4,lambda i,k:mul(BASIS[i],BASIS[k])[0])
    h=[]
    for a in range(2):
        row=[]
        for b in range(2):row.append(E(list(tr.inv()*g[4*a:4*a+4,4*b])))
        h.append(row)
    assert all(h[b][a]==cj(h[a][b]) for a in range(2) for b in range(2))
    for i in range(8):
        for j in range(8):assert mul(mul(BASIS[i%4],h[i//4][j//4]),cj(BASIS[j%4]))[0]==g[i,j]
    return h

def diagonal_kernel(h):
    a=h[0][0];t=div(h[1][0],a);d=sub(h[1][1],div(mul(h[0][1],h[1][0]),a))
    totally_positive(a);totally_positive(d)
    # x=u-t*v; coefficients indexed by the exponent of u.
    pol=[{2:ONE,1:sc(t,F(-2)),0:pw(t,2)},{1:ONE,0:neg(t)}]
    out=[]
    for p in pol:
        line=[]
        for q in pol:
            line.append(fs(div(mul(p[k],cj(q[k])),sc(mul(pw(a,k),pw(d,3-k)),F(comb(3,k)))) for k in p if k in q))
        out.append(line)
    return out

def pair(c,d,k):return fs(mul(mul(c[i],k[i][j]),cj(d[j])) for i in range(2) for j in range(2))

def check_acquisition(rec):
    points=[(ZERO,ONE),(ONE,ONE),(ONE,ZERO),(PI,ONE)]
    assert [(E(x),E(y)) for x,y in rec['points']]==points
    values=[val(x,y) for x,y in points]
    assert [(E(x),E(y)) for x,y in rec['values']]==values
    gen=sp.Matrix.hstack(*(sp.Matrix(flatten((mul(a,b),mul(c,b)))) for a,c in values for b in BASIS))
    v=check_lattice(rec['module'],gen)
    explicit=sp.Matrix.hstack(*(sp.Matrix(flatten((mul(a,b),mul(c,b)))) for a,c in [(ONE,ONE),(PI,ZERO)] for b in BASIS))
    equal_lattices(v,explicit);assert abs(v.det())==2
    # Every F(x,y) satisfies u-v=xy(x-y)=0 modulo pi. The displayed
    # module has index2, so this proves containment on all O^2.
    for col in range(v.cols):
        a,b=coeff(list(v[:,col]));assert all(x.denominator==1 for x in zc(div(sub(a,b),PI)))
    digits=[ZERO,ONE,PI,add(ONE,PI)]
    lower=[val(digits[i],digits[j]) for i in range(4) for j in range(4-i)]
    simplex=sp.Matrix.hstack(*(sp.Matrix(flatten((mul(a,b),mul(c,b)))) for a,c in lower for b in BASIS))
    assert ints(simplex) and ints(v.inv()*simplex) and index_of_columns(simplex)==2
    blocks=[]
    for col in range(8):
        a,b=coeff(list(v[:,col]));blocks.append(mm(a).row_join(mm(b)))
    constraints=sp.Matrix.vstack(*blocks)
    assert mat(rec['coefficient_constraints'])==constraints and constraints.shape==(32,8)
    rb=mat(rec['row_basis']);assert ints(rb) and rb.shape==(8,8)
    assert ints(rb.inv()*constraints.T) and abs(int(rb.det()))==index_of_columns(constraints.T)
    dual=mat(rec['dual_basis']);assert dual==rb.T.inv() and ints(constraints*dual)
    analytic=sp.Matrix.hstack(*(sp.Matrix(flatten((mul(a,b),mul(c,b))))
                  for a,c in [(inv(PI),neg(inv(PI))),(ZERO,ONE)] for b in BASIS))
    equal_lattices(dual,analytic)
    return v,dual

def replay_lll(original):
    """Rebuild each Gram from the original form and current integer rows."""
    n=original.rows;u=sp.eye(n);k=1
    counts=dict(iterations=0,swaps=0,size_reductions=0,gs_recomputations=0,max_gram_rational_bits=0,max_transform_bits=1)
    def recompute():
        g=u*original*u.T;mu,d=gs(g);counts['gs_recomputations']+=1
        counts['max_gram_rational_bits']=max(counts['max_gram_rational_bits'],*(max(abs(F(x).numerator).bit_length(),F(x).denominator.bit_length()) for x in g))
        counts['max_transform_bits']=max(counts['max_transform_bits'],*(abs(int(x)).bit_length() for x in u))
        return g,mu,d
    g,mu,d=recompute()
    while k<n and counts['iterations']<20000:
        counts['iterations']+=1
        for j in reversed(range(k)):
            x=mu[k][j]+F(1,2);z=x.numerator//x.denominator
            if z:
                for l in range(n):u[k,l]-=z*u[j,l]
                counts['size_reductions']+=1;g,mu,d=recompute()
        if d[k]+mu[k][k-1]**2*d[k-1]>=F(3,4)*d[k-1]:k+=1
        else:
            u.row_swap(k,k-1);counts['swaps']+=1;g,mu,d=recompute();k=max(1,k-1)
    return u,g,mu,d,counts,'complete' if k==n else 'incomplete_step_budget'

def check_lll(rec,trace):
    u=mat(rec['transform']);g=mat(rec['gram'])
    assert ints(u) and abs(u.det())==1 and u*trace*u.T==g
    mu,d=gs(g);assert mat(rec['mu'])==mat(mu) and [F(x) for x in rec['pivots']]==d
    ru,rg,rm,rd,counts,status=replay_lll(trace)
    assert (u,g,mu,d)==(ru,rg,rm,rd) and rec['counts']==counts and rec['status']==status
    if status=='complete':
        assert all(abs(mu[i][j])<=F(1,2) for i in range(8) for j in range(i))
        assert all(d[i]>=(F(3,4)-mu[i][i-1]**2)*d[i-1] for i in range(1,8))
    return u,counts

def check_kernel(rec,h):
    k=diagonal_kernel(h)
    assert [[E(x) for x in row] for row in rec]==k
    assert all(k[j][i]==cj(k[i][j]) for i in range(2) for j in range(2))
    return k

def check_candidate(rec,index,c,v,k,cap):
    assert rec['index']==index and tuple(E(x) for x in rec['coefficients'])==c and c!=(ZERO,ZERO)
    cn,cb=check_ideal(rec['coefficient_ideal'],list(c))
    values=[]
    for col in range(8):
        a,b=coeff(list(v[:,col]));values.append(add(mul(c[0],a),mul(c[1],b)))
    vn,vb=check_ideal(rec['value_ideal'],values);assert ints(vb)
    kap=pair(c,c,k);totally_positive(kap);nk=nr(kap)
    eqfield(rec['kappa'],kap)
    assert F(rec['trace_norm'])==kap[0] and F(rec['norm_kappa'])==nk
    sc0=nk*cap**6/cn;sv=nk*cap**6/vn
    assert F(rec['score_coefficient'])==sc0 and F(rec['score_value'])==sv
    assert rec['accepted']==(sv<1)
    return sv<1

def fourth_ceil(n):
    x=isqrt(isqrt(n))
    while x**4<n:x+=1
    assert x**4>=n and (x==0 or (x-1)**4<n)
    return x

def check_child(rec,beta,g,j):
    b=mat(rec['basis']);p=mat(rec['parameter_basis'])
    assert b.shape==(8,4) and p.shape==(4,4) and p.det() and ints(b) and ints(p)
    if beta is None:
        assert rec['kind']=='infinity' and rec['slope'] is None and rec['parameter_lattice'] is None
        assert p==sp.eye(4) and b==p.col_join(sp.zeros(4))
    else:
        assert rec['kind']=='finite';eqfield(rec['slope'],beta)
        mb=mm(beta);gen=sp.eye(4).row_join(mb.T)
        row_module=check_lattice(rec['parameter_lattice'],gen)
        assert p==row_module.T.inv() and b==(mb*p).col_join(p)
    # Independent primitivity proves full original-module intersection.
    smith=smith_normal_form(b.applyfunc(int),domain=sp.ZZ)
    assert all(abs(int(smith[i,i]))==1 for i in range(4))
    gram=b.T*g*b;act=p.inv()*mm(ZETA)*p
    assert mat(rec['gram'])==gram and mat(rec['action'])==act and ints(act)
    assert j*b==b*act and act**4==-sp.eye(4);gs(gram)
    determinant=int(gram.det());assert determinant>0 and ints(gram)
    grid=gcd(*(int(gram[i,i]) for i in range(4)),*(2*int(gram[i,j]) for i in range(4) for j in range(i)))
    lower=((fourth_ceil(determinant)+grid-1)//grid)*grid
    assert rec['bound']==dict(determinant=determinant,energy_grid=grid,lower=lower)
    ix=min(range(4),key=lambda x:(gram[x,x],x));word=[int(x) for x in b[:,ix]]
    energy=F((sp.Matrix(word).T*g*sp.Matrix(word))[0])
    assert rec['witness_column']==ix and rec['original_word']==word and F(rec['energy'])==energy
    return lower,energy,word

def numeric_bits(obj):
    if isinstance(obj,bool):return int(obj).bit_length()
    if isinstance(obj,int):return abs(obj).bit_length()
    if isinstance(obj,str) and re.fullmatch(r'-?\d+(?:/\d+)?',obj):
        x=F(obj);return max(abs(x.numerator).bit_length(),x.denominator.bit_length())
    if isinstance(obj,list):return max([0]+[numeric_bits(v) for v in obj])
    if isinstance(obj,dict):return max([0]+[numeric_bits(v) for k,v in obj.items() if k!='max_recorded_numeric_bits'])
    return 0

def isotropic_reference(v,candidates):
    words=[[0]*8]
    for i in range(8):
        for sign in [-1,1]:
            x=[0]*8;x[i]=sign;words.append(x)
    for i in range(8):
        for j in range(i):
            for a,b in product([-1,1],repeat=2):
                x=[0]*8;x[i]=a;x[j]=b;words.append(x)
    assert len(words)==129 and len({tuple(x) for x in words})==129
    vi=v.inv();seen=[False]*len(candidates)
    for word in words:
        assert sum(a*a for a in word)<=2
        x,y=coeff(word);vv=val(x,y);assert ints(vi*sp.Matrix(flatten(vv)))
        for j,rec in enumerate(candidates):
            c=tuple(E(a) for a in rec['coefficients']);a=add(mul(c[0],vv[0]),mul(c[1],vv[1]))
            assert all(z.denominator==1 for z in zc(a))
            if a!=ZERO:seen[j]=True
            if rec['accepted']:assert a==ZERO
    assert all(seen)
    vals=[val(ONE,ONE),val(ZETA,ONE)]
    two=sp.Matrix.hstack(*(sp.Matrix(flatten((mul(a,b),mul(c,b)))) for a,c in vals for b in BASIS))
    equal_lattices(two,v)
    assert not any(rec['accepted'] for rec in candidates)
    return len(words)

def verify_result(data,rec,case,complete=True):
    g,j=check_input(data,case);assert rec['original_input']==data
    assert rec['status'] in ('UNKNOWN','EXACT') and float(rec['elapsed_seconds'])>=0
    assert rec['max_recorded_numeric_bits']==numeric_bits(rec)
    inc=rec['incumbent'];iw=sp.Matrix(inc['original_word'])
    assert iw.shape==(8,1) and ints(iw) and any(iw)
    assert F(inc['energy'])==F((iw.T*g*iw)[0])>0
    ix=min(range(8),key=lambda x:(g[x,x],x));best=F(g[ix,ix]);bestword=[int(x==ix) for x in range(8)]
    work=dict(projective_points=0,value_image_columns=0,coefficient_integrality_rows=0,
              kernel_entries=0,permanent_terms=0,candidate_rows=0,ideal_acquisitions=0,child_acquisitions=0)
    if 'value_acquisition' not in rec:
        assert not complete and rec['status']=='UNKNOWN' and rec['work']==work
        return dict(status='PARTIAL',validated_upper_bound=str(inc['energy'])),None
    h=recover_h(g);assert [[E(x) for x in row] for row in rec['hermitian']]==h
    v,dual=check_acquisition(rec['value_acquisition'])
    work.update(projective_points=4,value_image_columns=16,coefficient_integrality_rows=32)
    k=check_kernel(rec['kernel'],h)
    cs=[coeff(list(dual[:,i])) for i in range(8)]
    trace=sp.Matrix(8,8,lambda a,b:pair(cs[a],cs[b],k)[0]);assert trace==trace.T;gs(trace)
    assert mat(rec['trace_gram'])==trace
    work.update(kernel_entries=4,permanent_terms=24)
    context=dict(g=g,j=j,h=h,v=v,dual=dual,k=k,trace=trace)
    if 'lll' not in rec:
        assert not complete and rec['status']=='UNKNOWN' and rec['work']==work
        assert F(inc['energy'])==best and inc['original_word']==bestword
        return dict(status='PARTIAL',validated_upper_bound=str(best)),context
    u,counts=check_lll(rec['lll'],trace)
    reduced=dual*u.T;assert mat(rec['reduced_coefficients'])==reduced
    candidates=rec['candidates'];assert len(candidates)<=8
    passing=[]
    for i,candidate in enumerate(candidates):
        c=coeff(list(reduced[:,i]))
        if check_candidate(candidate,i,c,v,k,int(data['cap'])):passing.append(i)
    work.update(candidate_rows=len(candidates),ideal_acquisitions=2*len(candidates))
    children=rec['children'];assert len(children)<=3
    if 'passing_rows' in rec:assert len(candidates)==8 and rec['passing_rows']==passing
    slopes=[]
    if 'selected_row' in rec:
        assert len(candidates)==8 and passing and rec['selected_row']==passing[0]
        c=coeff(list(reduced[:,passing[0]]));slopes=[None,ZERO]
        if c[0]!=ZERO and c[1]!=ZERO:
            beta=neg(div(c[1],c[0]))
            if beta not in slopes:slopes.append(beta)
        assert len(children)<=len(slopes)
        bounds=[]
        for ch,beta in zip(children,slopes):
            bound,energy,word=check_child(ch,beta,g,j);bounds.append(bound)
            if energy<best:best,bestword=energy,word
        work['child_acquisitions']=len(children)
        if complete:assert len(children)==len(slopes)
        exact=len(children)==len(slopes) and best<=int(data['cap']) and all(b>=best for b in bounds)
        assert rec['acquisition_status']=='certified_cover'
    else:
        assert not children;exact=False
        if complete:assert not passing and rec['acquisition_status']=='no_passing_row'
    assert rec['work']==work
    assert F(inc['energy'])==best and inc['original_word']==bestword
    if complete:
        assert rec['phase']=='complete' and len(candidates)==8 and rec['status']==('EXACT' if exact else 'UNKNOWN')
    if rec['status']=='EXACT':assert exact and F(rec['minimum'])==best
    reference=isotropic_reference(v,candidates) if case==1 else 0
    report=dict(status='PASS' if complete else 'PARTIAL',outcome=rec['status'],
                validated_upper_bound=str(best),passing_rows=passing,children=len(children),
                lll_status=rec['lll']['status'],lll_replayed_iterations=counts['iterations'],
                lower_simplex_points=10,projective_points=4,complete_ball_points=reference,
                candidate_rows=len(candidates),recorded_numeric_bits=rec['max_recorded_numeric_bits'])
    if rec['status']=='EXACT':report['minimum']=str(best)
    context.update(result=rec,slopes=slopes)
    return report,context

def corruptions(context):
    rec=context['result'];tests=[]
    def reject(name,fn):
        try:fn()
        except (AssertionError,ValueError,ZeroDivisionError,sp.matrices.exceptions.NonInvertibleMatrixError):tests.append(name);return
        raise AssertionError('corruption accepted: '+name)
    bad=copy.deepcopy(rec['value_acquisition']);bad['module']['basis'][0][0]=str(F(bad['module']['basis'][0][0])+1)
    reject('value_module_content',lambda:check_acquisition(bad))
    bad=copy.deepcopy(rec['kernel']);bad[0][0][0]=str(F(bad[0][0][0])+1)
    reject('local_kernel_normalization',lambda:check_kernel(bad,context['h']))
    if rec['children']:
        ch=copy.deepcopy(rec['children'][-1]);beta=context['slopes'][-1]
    else:
        # A separately constructed axis certificate keeps this corruption
        # meaningful even when all acquired rows decline.
        gram=context['g'][:4,:4];det=int(gram.det())
        grid=gcd(*(int(gram[i,i]) for i in range(4)),*(2*int(gram[i,j]) for i in range(4) for j in range(i)))
        lower=((fourth_ceil(det)+grid-1)//grid)*grid
        ix=min(range(4),key=lambda k:(gram[k,k],k));word=[int(k==ix) for k in range(8)]
        ch=dict(kind='infinity',slope=None,parameter_lattice=None,parameter_basis=rows(sp.eye(4)),
                basis=rows(sp.eye(4).col_join(sp.zeros(4))),gram=rows(gram),action=rows(mm(ZETA)),
                bound=dict(determinant=det,energy_grid=grid,lower=lower),witness_column=ix,
                original_word=word,energy=F(gram[ix,ix]));beta=None
        check_child(ch,beta,context['g'],context['j'])
    ch['basis'][0][0]=str(F(ch['basis'][0][0])+1)
    reject('line_intersection',lambda:check_child(ch,beta,context['g'],context['j']))
    assert len(tests)==3
    return tests

def check_prefixes(paths,data,final,case,panel_hash):
    g,_=check_input(data,case)
    ix=min(range(8),key=lambda k:(g[k,k],k));initial=F(g[ix,ix]);initial_word=[int(k==ix) for k in range(8)]
    last_time=-1.0
    static=('original_input','hermitian','value_acquisition','kernel','trace_gram','lll','reduced_coefficients')
    for index,path in enumerate(paths):
        assert path.name==f'checkpoint_{case}_{index:03d}.json'
        env=read(path);assert env['input_index']==case and env['panel_sha256']==panel_hash
        rec=env['result'];assert rec['original_input']==data
        assert float(rec['elapsed_seconds'])>=last_time;last_time=float(rec['elapsed_seconds'])
        assert rec['max_recorded_numeric_bits']==numeric_bits(rec)
        for key in static:
            if key in rec:assert key in final and rec[key]==final[key]
        assert rec['candidates']==final['candidates'][:len(rec['candidates'])]
        assert rec['children']==final['children'][:len(rec['children'])]
        best=initial;word=initial_word
        for ch in rec['children']:
            if F(ch['energy'])<best:best=F(ch['energy']);word=ch['original_word']
        assert F(rec['incumbent']['energy'])==best and rec['incumbent']['original_word']==word
        for key in ('passing_rows','selected_row','minimum'):
            if key in rec:assert rec[key]==final[key]
        if rec['status']=='EXACT':assert rec['status']==final['status'] and rec['phase']=='complete'
        w=rec['work'];assert w['candidate_rows']==len(rec['candidates']) and w['ideal_acquisitions']==2*len(rec['candidates'])
        assert w['child_acquisitions']==len(rec['children'])
        assert all(w[k]<=final['work'][k] for k in w)
    assert not paths or read(paths[-1])['result']==final

def main():
    started=time.monotonic();root=Path(__file__).resolve().parent
    out=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root/'run'
    result=dict(status='FAIL',cases=[],corruptions=[],method='quadratic Gaussian field; diagonal Fock; Smith image; original-Gram LLL replay')
    try:
        panel=read(root/'panel.json');ph=sha(root/'panel.json');freeze=read(root/'freeze.json')
        assert panel['bank']==['x^2*y','x*y^2'] and len(panel['cases'])==2
        for item in freeze['files']:
            path=root/item['path'];assert path.stat().st_size==item['bytes'] and sha(path)==item['sha256']
        result['frozen_hashes']=len(freeze['files']);result['panel_sha256']=ph
        invpath=out/'initial_inventory.json';inventory=read(invpath)
        for item in inventory['files']:
            p=out/item['path'];assert p.stat().st_size==item['bytes'] and sha(p)==item['sha256']
        result['initial_inventory_hashes']=len(inventory['files'])
        proc=read(out/'producer_process.json')
        assert proc['script']=='worker.py' and proc['cap_seconds']==15
        for name in ('stdout','stderr'):assert sha(out/proc[name])==proc[name+'_sha256']
        complete=proc['exit_code']==0 and not proc['timed_out'] and proc['launch_or_wait_error'] is None
        aggregate=None
        if (out/'results.json').exists():
            aggregate=read(out/'results.json');assert aggregate['panel_sha256']==ph and aggregate['freeze_sha256']==sha(root/'freeze.json')
            result['results_sha256']=sha(out/'results.json')
            assert aggregate['status'] in ('PASS','FAIL')
            complete=complete and aggregate['status']=='PASS'
            assert [a['index'] for a in aggregate['cases']]==[0,1]
            for item in aggregate['cases']:
                assert item['path']==f"case_{item['index']}.json" and sha(out/item['path'])==item['sha256']
        else:complete=False
        contexts=[]
        for i,data in enumerate(panel['cases']):
            paths=sorted(out.glob(f'checkpoint_{i}_*.json'));casepath=out/f'case_{i}.json'
            env=read(casepath) if casepath.exists() else None
            if env is not None:
                assert env['input_index']==i and env['panel_sha256']==ph
                if aggregate is not None:assert env['status']==aggregate['cases'][i]['status']
            if env is not None and env['status']=='completed':
                report,context=verify_result(data,env['result'],i,True)
                check_prefixes(paths,data,env['result'],i,ph);assert paths
                report['case_sha256']=sha(casepath)
            else:
                complete=False
                if env is not None:
                    assert env['status']=='failed' and env['original_input']==data
                    assert env['checkpoint_count']==len(paths)
                if paths:
                    last=read(paths[-1]);assert last['input_index']==i and last['panel_sha256']==ph
                    report,context=verify_result(data,last['result'],i,last['result']['phase']=='complete')
                    check_prefixes(paths,data,last['result'],i,ph)
                    report['checkpoint_sha256']=sha(paths[-1]);report['status']='PARTIAL'
                else:
                    check_input(data,i);report=dict(status='PARTIAL',reason='no complete result/checkpoint');context=None
            report['index']=i;report['checkpoints']=len(paths);result['cases'].append(report)
            if context is not None and 'result' in context:contexts.append(context)
        if contexts:
            selected=next((c for c in contexts if c['result']['children']),contexts[0])
            result['corruptions']=corruptions(selected)
        else:complete=False
        result['status']='PASS' if complete else 'PARTIAL'
    except BaseException as exc:
        import traceback
        traceback.print_exc();result['status']='FAIL';result['error']=repr(exc)
    result['seconds']=time.monotonic()-started
    write_exclusive(out/'independent_results.json',result)
    print(json.dumps(result,sort_keys=True))
    return int(result['status']=='FAIL')

if __name__=='__main__':
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
    raise SystemExit(main())
