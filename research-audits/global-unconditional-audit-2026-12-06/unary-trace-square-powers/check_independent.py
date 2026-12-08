"""Independent power verifier; no producer or historical module imports.

Exact utility, root, saturation and child-tree routines are copied from
the pinned earlier independent source and used only for NEW readout.
Earlier acquisition and coefficient LLL are bound by their saved PASS.
Power kernels use direct coefficient convolution in a diagonal metric.
"""
from fractions import Fraction as Q
from math import gcd, lcm, isqrt, comb
from itertools import product
from pathlib import Path
import copy, hashlib, json, os, sys, tempfile, time, traceback
from flint import fmpq, fmpq_mat, fmpz_mat
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
START=time.monotonic(); COUNTS={}; CACHE={}
def charge(k,n=1): COUNTS[k]=COUNTS.get(k,0)+n
def guard():
    if time.monotonic()-START>87: raise TimeoutError('independent soft deadline')
def rat(x):
    if isinstance(x,(Q,int,str)): return Q(x)
    return Q(int(x.numerator),int(x.denominator))
def matrix(a): return fmpq_mat([[fmpq(rat(x).numerator,rat(x).denominator) for x in r] for r in a])
def rows(a): return [[rat(x) for x in r] for r in a.tolist()]
def ident(n): return matrix([[int(i==j) for j in range(n)] for i in range(n)])
def column(a,j): return tuple(rat(a[i,j]) for i in range(a.nrows()))
def cols(cs): return matrix(list(zip(*cs)))
def isint(a): return all(rat(x).denominator==1 for r in a.tolist() for x in r)
def integer(a):
    assert isint(a)
    return fmpz_mat([[int(x) for x in r] for r in a.tolist()])
def power(a,k):
    r=ident(a.nrows())
    while k:
        if k&1: r=r*a
        a=a*a; k//=2
    return r
def enc(a):
    if isinstance(a,Q): return str(a)
    if isinstance(a,(tuple,list)): return [enc(x) for x in a]
    if isinstance(a,dict): return {k:enc(v) for k,v in a.items()}
    return a
def dh(a): return hashlib.sha256(json.dumps(enc(a),separators=(',',':')).encode()).hexdigest()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p): return json.loads(Path(p).read_text())
def eq(a,b): assert enc(a)==b,(enc(a),b)
def same(a,b): assert matrix(a)==matrix(b)
def bitmax(a):
    if isinstance(a,(Q,int,str)):
        try:
            x=Q(a); return max(abs(x.numerator).bit_length(),x.denominator.bit_length())
        except (ValueError,ZeroDivisionError): return 0
    if isinstance(a,dict): return max([0]+[bitmax(v) for v in a.values()])
    if isinstance(a,(list,tuple)): return max([0]+[bitmax(v) for v in a])
    return 0
def norm(g,v): return rat((matrix([v])*g*matrix([[x] for x in v]))[0,0])
def grid(g):
    assert isint(g)
    return gcd(*(int(g[i,j])*(1 if i==j else 2) for i in range(g.nrows()) for j in range(i,g.nrows())))
def ldlt(g):
    a=rows(g); n=len(a); l=[[Q(int(i==j)) for j in range(n)] for i in range(n)]; d=[]
    for k in range(n):
        pivot=a[k][k]; assert pivot>0; d.append(pivot)
        for i in range(k+1,n): l[i][k]=a[i][k]/pivot
        for i in range(k+1,n):
            for j in range(i,n): a[j][i]=a[i][j]=a[i][j]-l[i][k]*l[j][k]*pivot
    for k in range(n): l[k][k]=Q(0)
    return l,d
def ceilroot(a,n):
    lo,hi=0,1<<((a.bit_length()+n-1)//n)
    while lo<hi:
        z=(lo+hi)//2
        if z**n>=a: hi=z
        else: lo=z+1
    return lo
def unary_bound(g,j):
    n=g.nrows(); assert power(j,n)==-ident(n) and j.transpose()*g*j==g
    det=rat(g.det()); assert det.denominator==1 and det>0
    c=grid(g); lower=((ceilroot(det.numerator,n)+c-1)//c)*c
    return dict(determinant=int(det),energy_grid=c,lower=lower)
def sqrtq(x):
    x=rat(x)
    if x<0: return None
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    return Q(a,b) if a*a==x.numerator and b*b==x.denominator else None

class Cyclo:
    def __init__(self,d):
        assert d>=2 and not d&(d-1)
        self.d=d; self.zero=(Q(0),)*d; self.one=(Q(1),)+(Q(0),)*(d-1)
        self.units=[tuple(Q(i==j) for i in range(d)) for j in range(d)]
        self.z=self.units[1]
    def parse(self,a): return tuple(map(Q,a))
    def add(self,a,b): return tuple(x+y for x,y in zip(a,b))
    def neg(self,a): return tuple(-x for x in a)
    def sub(self,a,b): return self.add(a,self.neg(b))
    def scale(self,a,c): return tuple(x*c for x in a)
    def mul(self,a,b):
        support=[(j,v) for j,v in enumerate(b) if v]
        if len(support)==1:
            j,v=support[0]; z=[Q(0)]*self.d
            for i,x in enumerate(a): z[(i+j)%self.d]=x*v*(1 if i+j<self.d else -1)
            return tuple(z)
        if not support: return self.zero
        z=[Q(0)]*self.d
        for k in range(2*self.d-1):
            v=sum(a[i]*b[k-i] for i in range(max(0,k-self.d+1),min(k,self.d-1)+1))
            z[k%self.d]+=v if k<self.d else -v
        return tuple(z)
    def total(self,aa):
        z=self.zero
        for a in aa: z=self.add(z,a)
        return z
    def conjugate(self,a): return (a[0],)+tuple(-a[self.d-k] for k in range(1,self.d))
    def multmat(self,a): return cols([self.mul(a,u) for u in self.units])
    def inverse(self,a): return column(self.multmat(a).inv(),0)
    def divide(self,a,b): return self.mul(a,self.inverse(b))
    def norm_gaussian(self,a):
        if self.d==2: return a
        f=Cyclo(self.d//2); u=a[::2]; v=a[1::2]
        return f.norm_gaussian(f.sub(f.mul(u,u),f.mul(f.z,f.mul(v,v))))
    def real_norm(self,a):
        assert a==self.conjugate(a)
        z=self.norm_gaussian(a); assert z[1]==0 and z[0]>0
        return z[0]
    def value(self,x,y): return self.add(self.mul(x,x),self.mul(self.z,self.mul(y,y))),self.mul(x,y)
    def diagonal_kernel(self,h):
        alpha=h[0][0]; s=self.divide(h[1][0],alpha)
        beta=self.sub(h[1][1],self.divide(self.mul(h[1][0],h[0][1]),alpha))
        mono=[(self.one,self.scale(s,-2),self.mul(s,s)),
              (self.zero,self.one,self.neg(s)),(self.zero,self.zero,self.one)]
        pol=[(self.one,self.scale(s,-2),self.add(self.mul(s,s),self.z)),mono[1]]
        den=[self.mul(alpha,alpha),self.scale(self.mul(alpha,beta),2),self.mul(beta,beta)]
        def contraction(ps):
            return [[self.total(self.divide(self.mul(ps[i][r],self.conjugate(ps[j][r])),den[r])
                                for r in range(3)) for j in range(len(ps))] for i in range(len(ps))]
        return contraction(pol),contraction(mono)
    def pairing(self,a,b,k):
        return self.total(self.mul(self.mul(a[i],k[i][j]),self.conjugate(b[j])) for i in range(2) for j in range(2))
    def gram(self,h):
        n=2*self.d
        return matrix([[self.mul(self.mul(self.units[i%self.d],h[i//self.d][j//self.d]),
                                 self.conjugate(self.units[j%self.d]))[0]
                        for j in range(n)] for i in range(n)])

def raw_lattice(generators):
    den=lcm(*(x.denominator for v in generators for x in v))
    h=fmpz_mat([[int(x*den) for x in v] for v in generators]).hnf()
    rr=[[int(x) for x in r] for r in h.tolist() if any(r)]
    return cols(rr)/fmpq(den)

def check_module(record,generators,replay_batches=True):
    guard(); n=len(generators[0]); den=lcm(*(rat(x).denominator for c in generators for x in c))
    assert record['denominator']==den and record['generator_count']==len(generators)
    assert record['generator_sha256']==dh(generators)
    b=matrix(record['basis']); w=matrix(record['integer_basis'])
    assert b==w/fmpq(den) and b.nrows()==b.ncols()==n and isint(w)
    assert isint(b.inv()*cols(generators))
    if replay_batches:
        previous=[]; records=[]; peak=0
        for offset in range(0,len(generators),128):
            block=[[int(x*den) for x in c] for c in generators[offset:offset+128]]
            peak=max(peak,len(previous)+len(block))
            h=fmpz_mat(previous+block).hnf()
            previous=[[int(x) for x in r] for r in h.tolist() if any(r)]
            records.append(dict(offset=offset,count=len(block),rank=len(previous),basis_sha256=dh(previous)))
        assert record['batches']==records and record['max_retained_columns']==peak
        assert cols(previous)==w
    else:
        a=raw_lattice(generators); assert abs(rat(a.det()))==abs(rat(b.det()))
    assert record['seconds']>=0
    return b

def primitive_child(b):
    assert isint(b)
    s=integer(b).snf()
    assert [abs(int(s[i,i])) for i in range(b.ncols())]==[1]*b.ncols()

def check_saturation(record,m):
    p=matrix(record['parameter_basis']); b=matrix(record['basis'])
    assert b==m*p and p.det()!=0
    primitive_child(b)
    w=check_module(record['row_lattice'],rows(m)); assert p==w.transpose().inv()
    return b,p

def check_lll(rec,original):
    n=original.nrows(); u=ident(n); g=original; events=[]
    counts=dict(iterations=0,swaps=0,size_reductions=0,gs_recomputations=0,
                max_gram_bits=0,max_transform_bits=1)
    def update():
        nonlocal g
        g=u*original*u.transpose(); counts['gs_recomputations']+=1
        counts['max_gram_bits']=max(counts['max_gram_bits'],bitmax(rows(g)))
        counts['max_transform_bits']=max(counts['max_transform_bits'],bitmax(rows(u)))
        return ldlt(g)
    mu,p=update(); k=1; target=rec['counts']['iterations']
    assert 0<=target<=rec['iterations_limit']==20000
    while k<n and counts['iterations']<target:
        guard(); counts['iterations']+=1
        for j in range(k-1,-1,-1):
            t=mu[k][j]+Q(1,2); q=t.numerator//t.denominator
            if q:
                a=rows(u); a[k]=[a[k][i]-q*a[j][i] for i in range(n)]; u=matrix(a)
                events.append(['reduce',k,j,q]); counts['size_reductions']+=1; mu,p=update()
        if p[k]+mu[k][k-1]**2*p[k-1]>=Q(3,4)*p[k-1]:
            events.append(['advance',k]); k+=1
        else:
            a=rows(u); a[k],a[k-1]=a[k-1],a[k]; u=matrix(a)
            events.append(['swap',k]); counts['swaps']+=1; mu,p=update(); k=max(1,k-1)
    assert counts==rec['counts'] and events==rec['events'] and k==rec['stopped_k']
    hh=hashlib.sha256()
    for event in events: hh.update((json.dumps(event,separators=(',',':'))+'\n').encode())
    assert hh.hexdigest()==rec['event_sha256']
    assert u==matrix(rec['transform']) and g==matrix(rec['gram']) and abs(rat(u.det()))==1
    eq(mu,rec['mu']); eq(p,rec['pivots'])
    if rec['status']=='complete': assert k==n
    elif rec['status']=='iteration_limit': assert k<n and target==20000
    else: assert rec['status']=='soft_time_limit' and k<n and target<20000
    assert rec['seconds']>=0 and rec['soft_seconds']>0
    charge('lll_events',len(events)); return u

def check_search(rec,g):
    assert g.nrows()==4
    if rec['identity_basis']:
        assert rec['lll']['status']=='fixed_identity_control'
        u=ident(4); same(rec['lll']['transform'],rows(u)); same(rec['lll']['gram'],rows(g))
    else: u=check_lll(rec['lll'],g)
    h=u*g*u.transpose(); same(rec['reduced_gram'],rows(h)); mu,p=ldlt(h)
    eq(mu,rec['mu']); eq(p,rec['pivots'])
    i=min(range(4),key=lambda k:(g[k,k],k)); best=rat(g[i,i]); word=[int(k==i) for k in range(4)]
    for j in range(4):
        v=[int(x) for x in rows(u)[j]]; q=norm(g,v)
        if q<best: best=q; word=v
    eq(dict(energy=best,word=word),rec['initial'])
    cap=rec['cap']; content=grid(g); x=[0]*4; nodes=leaves=0; improvements=[]; frontier=None
    digest=hashlib.sha256(); stopped=False
    def event(a): digest.update((json.dumps(enc(a),separators=(',',':'))+'\n').encode())
    class Halt(Exception): pass
    def visit(k,used):
        nonlocal nodes,leaves,best,word,frontier,stopped
        if rec['status']!='complete' and nodes==rec['nodes']:
            frontier=dict(level=k,used=used,suffix=x[k+1:]); stopped=True; raise Halt
        assert nodes<rec['node_limit']; nodes+=1
        if nodes%2048==0: guard()
        event(['node',k,used,x[k+1:]])
        bound=min(cap,int(best)-1)//content*content
        if used>bound: event(['overcap']); return
        if k<0:
            leaves+=1
            if any(x):
                v=[int(z) for z in column(u.transpose()*matrix([[z] for z in x]),0)]
                q=norm(g,v); assert q==used and q>0
                if q<best:
                    best=q; word=v
                    item=dict(node=nodes,energy=q,word=v,reduced_word=x[:]); improvements.append(item)
                    event(['improve',item])
            return
        center=sum(mu[j][k]*x[j] for j in range(k+1,4)); r=(Q(bound)-used)/p[k]
        if r<0: return
        a,b=center.numerator,center.denominator; z=r*b*b; radius=isqrt(z.numerator//z.denominator)
        lo=(-a-radius+b-1)//b; hi=(-a+radius)//b
        event(['interval',lo,hi,center,r])
        if lo<=hi: assert (lo+center)**2<=r and (hi+center)**2<=r
        assert (lo-1+center)**2>r and (hi+1+center)**2>r
        for v in range(lo,hi+1): x[k]=v; visit(k-1,used+p[k]*(v+center)**2)
        x[k]=0
    try: visit(3,Q(0))
    except Halt: pass
    if rec['status']=='complete': assert not stopped
    elif rec['status']=='node_limit': assert stopped and nodes==rec['node_limit']
    else: assert rec['status']=='soft_time_limit' and stopped and nodes<rec['node_limit']
    assert nodes==rec['nodes'] and leaves==rec['leaves'] and digest.hexdigest()==rec['tree_sha256']
    eq(frontier,rec['frontier']); eq(improvements,rec['improvements']); eq(best,rec['energy']); assert word==rec['word']
    # An unmarked ordinary Gram has no unary determinant lower bound.
    lower=content
    if rec['status']=='complete': lower=max(lower,min(int(best),(cap//content+1)*content))
    assert rec['lower']==lower
    assert rec['seconds']>=0 and norm(g,word)==best
    charge('search_nodes',nodes)
    return lower,best,word

def gaussian_roots(a):
    r=sqrtq(a[0]*a[0]+a[1]*a[1]); out=[]
    if r is not None:
        u=sqrtq((r+a[0])/2); v=sqrtq((r-a[0])/2)
        if u is not None and v is not None:
            f=Cyclo(2)
            for s,t in product((1,-1),repeat=2):
                z=(s*u,t*v)
                if f.mul(z,z)==a: out.append(z)
    return sorted(set(out))

def roots_via_sqrt2(a):
    """Separate representation for Q(zeta8)=Q(i)(sqrt(2))."""
    c=Cyclo(2); big=Cyclo(4)
    A=(a[0],a[2]); B=((a[1]-a[3])/2,(a[1]+a[3])/2); pairs=[]
    if B==c.zero:
        pairs += [(u,c.zero) for u in gaussian_roots(A)]
        pairs += [(c.zero,v) for v in gaussian_roots(c.scale(A,Q(1,2)))]
    else:
        discr=c.sub(c.mul(A,A),c.scale(c.mul(B,B),2))
        for t in gaussian_roots(discr):
            for u in gaussian_roots(c.scale(c.add(A,t),Q(1,2))):
                assert u!=c.zero
                pairs.append((u,c.divide(B,c.scale(u,2))))
    out=[]
    for u,v in pairs:
        z=(u[0],v[0]+v[1],u[1],v[1]-v[0])
        if big.mul(z,z)==a: out.append(z)
    return sorted(set(out))

def check_square(trace,f,a):
    assert len(trace)==1; rec=trace[0]
    assert rec['degree']==f.d; eq(a,rec['input']); branches=rec['branches']; out=[]
    if a==f.zero:
        assert rec['kind']=='zero' and not branches; out=[f.zero]
    elif f.d==2:
        assert rec['kind']=='gaussian' and not branches
        r=sqrtq(a[0]*a[0]+a[1]*a[1]); eq(r,rec['norm_square_root'])
        if r is not None: eq([sqrtq((r+a[0])/2),sqrtq((r-a[0])/2)],rec['half_sum_roots'])
        else: assert 'half_sum_roots' not in rec
        out=gaussian_roots(a)
    else:
        small=Cyclo(f.d//2); aa=a[::2]; bb=a[1::2]; eq([aa,bb],rec['lower_parts'])
        def lift(u,v): return tuple(x for pair in zip(u,v) for x in pair)
        if bb==small.zero:
            assert rec['kind']=='pure_lower' and len(branches)==2
            for z,(label,arg) in zip(branches,[('lower',aa),('pure_generator',small.divide(aa,small.z))]):
                assert z['label']==label
                for r in check_square(z['trace'],small,arg):
                    out.append(lift(r,small.zero) if label=='lower' else lift(small.zero,r))
        else:
            assert rec['kind']=='mixed' and branches[0]['label']=='discriminant'
            discr=small.sub(small.mul(aa,aa),small.mul(small.z,small.mul(bb,bb)))
            ts=check_square(branches[0]['trace'],small,discr); assert len(branches)==1+len(ts)
            for branch,t in zip(branches[1:],ts):
                assert branch['label']=='half_sum'; eq(t,branch['t'])
                arg=small.scale(small.add(aa,t),Q(1,2))
                for u in check_square(branch['trace'],small,arg):
                    assert u!=small.zero
                    out.append(lift(u,small.divide(bb,small.scale(u,2))))
        out=sorted(set(out)); assert all(f.mul(z,z)==a for z in out)
    assert len(out)<=2; eq(out,rec['roots'])
    if f.d==4: assert out==roots_via_sqrt2(a)
    charge('square_root_calls'); return out

def check_roots(rec,f,a,b,c):
    if a==f.zero:
        if b==f.zero:
            assert c!=f.zero and rec==dict(kind='infinity_only',slopes=[None],square_trace=[])
            return [None]
        slopes=[None,f.neg(f.divide(c,b))]
        assert rec==dict(kind='linear_with_infinity',slopes=enc(slopes),square_trace=[])
        return slopes
    assert rec['kind']=='quadratic'
    linear=f.divide(b,a); constant=f.divide(c,a)
    delta=f.sub(f.mul(linear,linear),f.scale(constant,4))
    eq(linear,rec['linear']); eq(constant,rec['constant']); eq(delta,rec['discriminant'])
    rr=check_square(rec['square_trace'],f,delta)
    slopes=[f.scale(f.sub(z,linear),Q(1,2)) for z in rr]
    eq(slopes,rec['slopes'])
    for z in slopes: assert f.add(f.add(f.mul(z,z),f.mul(linear,z)),constant)==f.zero
    if len(slopes)==2: assert f.mul(slopes[0],slopes[1])==constant
    return slopes

def check_child(ch,beta,t,g,j,f):
    d=f.d
    m=matrix([r[:d] for r in rows(t)]) if beta is None else t*matrix(rows(f.multmat(beta))+rows(ident(d)))
    eq(beta,ch['slope']); assert ch['kind']==('infinity' if beta is None else 'finite')
    same(ch['rational_line'],rows(m)); b,p=check_saturation(ch['saturation'],m)
    same(ch['basis'],rows(b)); gram=b.transpose()*g*b; same(ch['gram'],rows(gram)); ldlt(gram)
    action=p.inv()*f.multmat(f.z)*p
    same(ch['action'],rows(action)); assert isint(action) and power(j,2)*b==b*action
    bound=unary_bound(gram,action); assert ch['bound']==bound
    k=min(range(d),key=lambda i:(gram[i,i],i)); word=[int(x) for x in column(b,k)]
    assert ch['witness_column']==k and ch['word']==word; eq(norm(g,word),ch['energy'])
    charge('saturated_children'); return b,gram,bound

POWERS=(2,4,8)

def field_power(f,a,n):
    assert n>=0
    out=f.one
    while n:
        if n&1: out=f.mul(out,a)
        a=f.mul(a,a); n//=2
    return out

def diagonal_power_norms(f,h,quadratic,maximum=8):
    """Expand every degree-2s coefficient; no invariant recurrence."""
    assert len(quadratic)==3
    alpha=h[0][0]
    t=f.divide(h[1][0],alpha)
    beta=f.sub(h[1][1],f.mul(h[0][1],t))
    aa,bb,cc=quadratic
    local=(aa,f.sub(bb,f.scale(f.mul(aa,t),2)),
           f.add(f.sub(f.mul(aa,f.mul(t,t)),f.mul(bb,t)),cc))
    ia=f.inverse(alpha); ib=f.inverse(beta)
    ap=[f.one]; bp=[f.one]
    for j in range(2*maximum):
        ap.append(f.mul(ap[-1],ia)); bp.append(f.mul(bp[-1],ib))
    coefficients=[f.one]; norms=[]
    for s in range(maximum+1):
        guard(); val=f.zero
        for j,a in enumerate(coefficients):
            term=f.mul(f.mul(a,f.conjugate(a)),f.mul(ap[2*s-j],bp[j]))
            val=f.add(val,f.scale(term,Q(1,comb(2*s,j))))
            charge('coefficient_contraction_slots')
        assert val==f.conjugate(val)
        norms.append(val)
        if s<maximum:
            nxt=[f.zero]*(len(coefficients)+2)
            for j,a in enumerate(coefficients):
                for k,b in enumerate(local):
                    nxt[j+k]=f.add(nxt[j+k],f.mul(a,b))
                    charge('coefficient_convolution_products')
            coefficients=nxt
    return norms

def power_invariants(f,h,quadratic,norms):
    aa,bb,cc=quadratic
    detq=f.sub(f.mul(aa,cc),f.scale(f.mul(bb,bb),Q(1,4)))
    deth=f.sub(f.mul(h[0][0],h[1][1]),f.mul(h[0][1],h[1][0]))
    delta=f.divide(f.mul(detq,f.conjugate(detq)),f.mul(deth,deth))
    assert delta==f.conjugate(delta)
    return norms[1],delta

def check_power(record,f,h,abc,ideal_norm,cap,base_score=None):
    assert ideal_norm>0 and cap>0
    eq(abc,record['quadratic']);eq(ideal_norm,record['ideal_norm'])
    assert record['cap']==cap
    ns=diagonal_power_norms(f,h,abc)
    eq(ns,record['values'])
    kappa,delta=power_invariants(f,h,abc,ns)
    eq(kappa,record['kappa']);eq(delta,record['delta'])
    det_h=f.sub(f.mul(h[0][0],h[1][1]),f.mul(h[0][1],h[1][0]))
    det_a=f.sub(f.mul(abc[0],abc[2]),f.scale(f.mul(abc[1],abc[1]),Q(1,4)))
    eq(det_h,record['metric_determinant']);eq(det_a,record['quadratic_determinant'])
    steps=[dict(s=s,coefficient=Q(4*s*s,(2*s-1)*(2*s+1))) for s in range(1,8)]
    eq(steps,record['steps'])
    base=f.real_norm(ns[1])*cap**f.d/ideal_norm
    eq(base,record['base_score'])
    if base_score is not None: assert base==base_score
    scores=[]
    for s in POWERS:
        nk=f.real_norm(ns[s]);den=ideal_norm**s;exponent=f.d*s
        score=nk*cap**exponent/den
        scores.append(dict(power=s,norm_T=nk,value_ideal_norm_power=den,
                           cap_exponent=exponent,score=score,naive_score=base**s,accepted=score<1))
        charge('power_score_tests')
    eq(scores,record['scores'])
    if 'max_recorded_numeric_bits' in record:
        assert record['max_recorded_numeric_bits']==bitmax({k:v for k,v in record.items() if k!='max_recorded_numeric_bits'})
    return [r['power'] for r in scores if r['accepted']],ns

def check_controls(rec):
    assert rec['status']=='PASS' and len(rec['cases'])==4
    f=Cyclo(2);o=f.one;z=f.zero;i=f.z;eye=[[o,z],[z,o]]
    fixtures=[('pure_content',eye,(f.scale(o,2),z,z),Q(4)),
              ('balanced_product',eye,(z,o,z),Q(1)),
              ('two_squares',eye,(o,z,o),Q(1)),
              ('coupled_complex',[[f.scale(o,2),f.add(o,i)],[f.sub(o,i),f.scale(o,3)]],
               (o,i,f.scale(o,2)),Q(1))]
    invariants=[(Q(4),Q(0)),(Q(1,2),Q(1,16)),(Q(2),Q(1)),(Q(27,16),Q(81,256))]
    for k,(label,h,abc,jn) in enumerate(fixtures):
        row=rec['cases'][k];assert row['id']==label;eq(h,row['hermitian'])
        ideal=row['value_ideal'];gens=[f.mul(a,b) for a in abc for b in f.units]
        ib=check_module(ideal,gens);assert abs(rat(ib.det()))==jn
        eq(jn,ideal['norm']);passing,ns=check_power(row,f,h,abc,jn,1)
        kap,de=invariants[k];eq(f.scale(o,kap),row['kappa']);eq(f.scale(o,de),row['delta'])
        if k==0:
            assert ns==[f.scale(o,4**s) for s in range(9)] and not passing
            assert all(Q(x['score'])==1 for x in row['scores'])
        elif k==1: assert ns==[f.scale(o,Q(1,comb(2*s,s))) for s in range(9)]
        elif k==2:
            rr=check_roots(row['readout'],f,*abc);assert set(rr)=={i,f.neg(i)}
        else: assert ns[2]==f.scale(o,Q(621,256))
    assert rec['seconds']>=0 and rec['max_recorded_numeric_bits']==bitmax(rec['cases'])
    return dict(controls=4,power_tests=12,maximum_power=8,root_control='both roots +i and -i')

def checked_word(data,record):
    word=record['word'];n=len(data['gram'])
    assert len(word)==n and any(word) and all(Q(x).denominator==1 for x in word)
    energy=norm(matrix(data['gram']),word);assert energy>0
    eq(energy,record['energy']);return energy,list(map(int,word))

def check_readout(rec,data,prior,power_refs,complete=True):
    guard();assert rec['original_input']==data and rec['power_rows']==power_refs
    g=matrix(data['gram']);j=matrix(data['action']);n=g.nrows();f=Cyclo(n//2)
    t=matrix(prior['chart']['matrix']);cap=int(data['cap'])
    lower=prior['lower'];best,word=checked_word(data,prior['incumbent'])
    def accept(v):
        nonlocal best,word
        assert len(v)==n and any(v) and all(Q(x).denominator==1 for x in v)
        q=norm(g,v);assert q>0
        if q<best:best=q;word=list(map(int,v))
    def partial():
        q,w=checked_word(data,rec['incumbent'])
        return dict(id=data['id'],complete=False,validated_lower_bound=prior['lower'],validated_upper_bound=str(q))
    assert rec['score_tests']==3*n
    passing=[r['index'] for r in power_refs if r['passing_powers']]
    assert rec['passing_rows']==passing
    limit=(cap//prior['original_bound']['energy_grid']+1)*prior['original_bound']['energy_grid']
    if 'acquisition_status' not in rec:
        assert not complete
        return partial()
    if not passing:
        assert rec['acquisition_status']=='no_passing_power' and not rec['children']
    else:
        selected=passing[0];assert rec['selected_row']==selected
        assert rec['selected_power']==min(power_refs[selected]['passing_powers'])
        a,b=[f.parse(x) for x in prior['candidates'][selected]['coefficients']]
        independent=None;det=None
        for index in passing[1:]:
            c,d=[f.parse(x) for x in prior['candidates'][index]['coefficients']]
            dd=f.sub(f.mul(a,d),f.mul(b,c))
            if dd!=f.zero:independent=index;det=dd;break
        if independent is not None:
            assert rec['acquisition_status']=='independent_zero_rows'
            assert rec['independent_rows']==[selected,independent] and not rec['children']
            eq(det,rec['independence_determinant']);lower=max(lower,limit)
        else:
            if 'readout' not in rec:assert not complete;return partial()
            assert rec['acquisition_status']=='certified_cover'
            slopes=check_roots(rec['readout'],f,a,b,f.mul(a,f.z));assert len(slopes) in (0,2)
            if not slopes:
                assert not rec['children'];lower=max(lower,limit)
            else:
                checked=[]
                for ch,beta in zip(rec['children'],slopes):
                    checked.append(check_child(ch,beta,t,g,j,f));accept(ch['word'])
                if len(checked)<2:assert not complete;return partial()
                assert len(rec['children'])==2
                if 'paired_map' not in rec:assert not complete;return partial()
                b0,g0,lo0=checked[0];b1,g1,lo1=checked[1];iso=matrix(rec['paired_map'])
                assert isint(iso) and abs(rat(iso.det()))==1 and b1*iso==j*b0
                assert iso.transpose()*g1*iso==g0
                lower=max(lower,min(limit,lo0['lower'],lo1['lower']))
                needed=(n==8 and lower<best)
                if 'child_search' in rec:
                    assert needed
                    ss=rec['child_search'];assert ss['cap']==cap and ss['node_limit']==100000
                    assert ss['seconds_limit']==5 and not ss['identity_basis'] and ss['lll']['soft_seconds']==2
                    sl,sb,sw=check_search(ss,g0)
                    accept([int(x) for x in column(b0*matrix([[x] for x in sw]),0)])
                    lower=max(lower,min(limit,sl))
                    if ss['improvements']:
                        last=ss['improvements'][-1]
                        orig=[int(x) for x in column(b0*matrix([[x] for x in last['word']]),0)]
                        assert rec['active_child_improvement']==dict(search=last,original_word=orig)
                elif needed and not complete:return partial()
                else:assert not needed
    assert lower<=best and rec['lower']==lower
    eq(dict(word=word,energy=best),rec['incumbent'])
    if complete:
        assert rec['phase']=='complete' and rec['status']==('EXACT' if lower==best else 'UNKNOWN')
        if lower==best:eq(best,rec['minimum'])
        else:assert 'minimum' not in rec
    assert rec['max_recorded_numeric_bits']==max([bitmax(rec)]+[r['max_recorded_numeric_bits'] for r in rec['power_rows']])
    return dict(id=data['id'],complete=complete,status=rec['status'],lower=lower,upper=str(best),passing_rows=len(passing))

OLD=ROOT.parent/'unary-trace-square-acquisition'
RUN=ROOT/'run'

def file_refs(base,items):
    for item in items:
        path=base/item['path'];assert path.stat().st_size==item['bytes'] and sha(path)==item['sha256']
    return len(items)

def verify_bindings():
    seal=read(ROOT/'freeze.json');panel=read(ROOT/'panel.json');aggregate=read(RUN/'results.json')
    frozen=file_refs(ROOT,seal['files'])
    inventory=file_refs(RUN,read(RUN/'initial_inventory.json')['files'])
    assert panel['powers']==list(POWERS) and panel['control_count']==4
    assert aggregate['panel_sha256']==sha(ROOT/'panel.json') and aggregate['freeze_sha256']==sha(ROOT/'freeze.json')
    names=('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json','run/completion.json')
    assert panel['prior_bindings']=={x:sha(OLD/x) for x in names}
    old_panel=read(OLD/'panel.json');old_seal=read(OLD/'freeze.json')
    old_agg=read(OLD/'run/results.json');old_ind=read(OLD/'run/independent_results.json')
    old_outer=read(OLD/'run/outer_process.json');old_end=read(OLD/'run/completion.json')
    assert all(x['status']=='PASS' for x in (old_agg,old_ind,old_outer,old_end))
    assert old_end['outer_process_sha256']==sha(OLD/'run/outer_process.json')
    assert old_ind['results_sha256']==sha(OLD/'run/results.json')
    assert old_ind['freeze_sha256']==old_agg['freeze_sha256']==sha(OLD/'freeze.json')
    assert old_ind['panel_sha256']==old_agg['panel_sha256']==sha(OLD/'panel.json')
    assert panel['cases']==old_panel['cases'] and len(panel['cases'])==len(panel['source_cases'])==2
    assert panel['inherited_costs']==dict(prior_outer_seconds=old_outer['outer_seconds'],
        prior_constructor_seconds=old_seal['constructor_seconds'],
        prior_prepublication_seconds=old_seal['constructor_and_prepublication_seconds'],
        earlier_source_envelopes=[p['inherited'] for p in old_panel['provenance']])
    prior=[]
    for i in range(2):
        path=OLD/f'run/case_{i}.json';entry=panel['source_cases'][i]
        assert entry==dict(path=f'../unary-trace-square-acquisition/run/case_{i}.json',sha256=sha(path))
        assert old_agg['cases'][i]['sha256']==sha(path)
        envelope=read(path);r=envelope['result'];data=panel['cases'][i]
        assert envelope['status']=='completed' and envelope['panel_sha256']==sha(OLD/'panel.json')
        assert r['original_input']==data and len(data['gram'])==(8,32)[i]
        assert r['status']=='UNKNOWN' and r['acquisition_status']=='no_passing_row' and not r['passing_rows']
        assert len(r['candidates'])==(8,32)[i] and all(not row['accepted'] for row in r['candidates'])
        assert old_ind['cases'][i]['complete'] and old_ind['cases'][i]['status']=='UNKNOWN'
        assert old_ind['cases'][i]['lower']==r['lower'] and old_ind['cases'][i]['upper']==r['incumbent']['energy']
        checked_word(data,r['incumbent']);prior.append(r)
    assert len(aggregate['power_processes'])==len(aggregate['readout_processes'])==len(aggregate['cases'])==2
    def process(rec,args,name,cap):
        assert rec==read(RUN/(name+'_process.json')) and rec['arguments']==args
        assert abs(rec['cap_seconds']-cap)<1e-8 and rec['elapsed_seconds']>=0
        for k in ('stdout','stderr'):
            assert rec[k]==name+'.'+k and sha(RUN/rec[k])==rec[k+'_sha256']
    for i,p in enumerate(aggregate['power_processes']):process(p,['worker.py','power',str(i)],f'power_case_{i}',25)
    process(aggregate['controls_process'],['worker.py','controls'],'controls',5)
    for i,p in enumerate(aggregate['readout_processes']):
        if p is not None:
            assert aggregate['readout_authorized']
            process(p,['worker.py','readout',str(i)],f'readout_case_{i}',30-aggregate['power_processes'][i]['elapsed_seconds'])
    return panel,prior,aggregate,dict(frozen_files_checked=frozen,inventory_files_checked=inventory)

def process_good(rec):
    return rec is not None and rec['exit_code']==0 and not rec['timed_out'] and rec['launch_or_wait_error'] is None

def load_saved(path):
    try:return read(path),None
    except (OSError,ValueError) as exc:return None,repr(exc)

def check_row_files(panel,prior):
    checked={};errors=[]
    for path in sorted(RUN.glob('power_row_*.json')):
        guard();envelope,error=load_saved(path)
        if envelope is None:
            errors.append(dict(path=path.name,sha256=sha(path),error=error));continue
        i=envelope['input_index'];k=envelope['row_index'];assert i in (0,1) and 0<=k<(8,32)[i]
        assert path.name==f'power_row_{i}_{k:03d}.json' and (i,k) not in checked
        assert envelope['panel_sha256']==sha(ROOT/'panel.json')
        assert envelope['source_case_sha256']==panel['source_cases'][i]['sha256']
        saved=prior[i]['candidates'][k];r=envelope['result'];f=Cyclo((4,16)[i])
        h=[[f.parse(x) for x in row] for row in prior[i]['hermitian']]
        a,b=[f.parse(x) for x in saved['coefficients']];abc=(a,b,f.mul(a,f.z))
        assert r['source_row_index']==k and r['source_row_sha256']==dh(saved) and r['field_degree']==f.d
        eq(f.parse(saved['kappa']),r['kappa'])
        passing,ns=check_power(r,f,h,abc,Q(saved['value_ideal']['norm']),int(panel['cases'][i]['cap']),Q(saved['score']))
        checked[i,k]=dict(path=path.name,sha256=sha(path),index=k,passing_powers=passing,
                          max_recorded_numeric_bits=r['max_recorded_numeric_bits'])
        charge('main_rows_checked')
    return checked,errors

def check_power_progress(r,i,panel,prior,checked,complete=False):
    assert r['original_input']==panel['cases'][i] and r['status']=='UNKNOWN'
    assert r['lower']==prior[i]['lower'] and r['incumbent']==prior[i]['incumbent'] and not r['children']
    checked_word(panel['cases'][i],r['incumbent'])
    refs=r['power_rows'];assert len(refs)<=(8,32)[i] and r['score_tests']==3*len(refs)
    for k,ref in enumerate(refs):assert ref==checked[i,k]
    if complete:
        assert r['power_phase_complete'] is True and r['phase']=='powers_complete'
        assert len(refs)==(8,32)[i]
    assert r['max_recorded_numeric_bits']==max([bitmax(r)]+[x['max_recorded_numeric_bits'] for x in refs])
    return refs

def verify_artifacts(panel,prior,aggregate,checked):
    power_records=[];power_refs=[];readout_records=[];errors=[]
    for i in range(2):
        envelope,error=load_saved(RUN/f'power_case_{i}.json')
        if envelope is None:
            errors.append(dict(path=f'power_case_{i}.json',error=error));power_records.append(None);power_refs.append([]);continue
        assert envelope['input_index']==i and envelope['mode']=='power'
        assert envelope['panel_sha256']==sha(ROOT/'panel.json') and envelope['source_case_sha256']==panel['source_cases'][i]['sha256']
        if envelope['status']=='completed':
            assert envelope['authorization_sha256'] is None
            refs=check_power_progress(envelope['result'],i,panel,prior,checked,True)
        else:refs=[]
        power_records.append(envelope);power_refs.append(refs)
    control,error=load_saved(RUN/'controls.json')
    controls_complete=control is not None and control.get('status')=='completed'
    controls_report=None
    if (RUN/'controls.json').exists():assert aggregate['controls_sha256']==sha(RUN/'controls.json')
    else:assert aggregate['controls_sha256'] is None
    if controls_complete:
        assert control['panel_sha256']==sha(ROOT/'panel.json') and control['internal_seconds']>=0
        controls_report=check_controls(control['result'])
    else:errors.append(dict(path='controls.json',error=error or control.get('status')))
    powers_complete=all(p is not None and p.get('status')=='completed' for p in power_records)
    authorized=powers_complete and controls_complete and all(process_good(p) for p in aggregate['power_processes']) and process_good(aggregate['controls_process'])
    assert aggregate['readout_authorized']==authorized
    auth_hash=None
    if authorized:
        auth_hash=sha(RUN/'readout_authorization.json');assert aggregate['authorization_sha256']==auth_hash
        expected=dict(score_tests=120,powers=[dict(path=f'power_case_{i}.json',sha256=sha(RUN/f'power_case_{i}.json')) for i in range(2)],
                      controls_sha256=sha(RUN/'controls.json'),panel_sha256=sha(ROOT/'panel.json'))
        assert read(RUN/'readout_authorization.json')==expected
        assert len(checked)==40
    else:assert aggregate['authorization_sha256'] is None and not (RUN/'readout_authorization.json').exists()
    reports=[];checkpoint_counts=[]
    for i in range(2):
        cps={}
        for mode in ('power','readout'):
            paths=sorted(RUN.glob(f'{mode}_checkpoint_{i}_*.json'));cps[mode]=[]
            for k,path in enumerate(paths):
                assert path.name==f'{mode}_checkpoint_{i}_{k:04d}.json'
                cp=read(path);assert cp['input_index']==i and cp['mode']==mode
                assert cp['panel_sha256']==sha(ROOT/'panel.json') and cp['source_case_sha256']==panel['source_cases'][i]['sha256']
                assert cp['authorization_sha256']==(None if mode=='power' else auth_hash)
                if mode=='power':check_power_progress(cp['result'],i,panel,prior,checked)
                else:
                    assert authorized
                    r=cp['result'];assert r['original_input']==panel['cases'][i] and r['power_rows']==power_refs[i]
                    assert r['passing_rows']==[x['index'] for x in power_refs[i] if x['passing_powers']]
                    checked_word(panel['cases'][i],r['incumbent'])
                cps[mode].append(cp)
        checkpoint_counts.append({m:len(v) for m,v in cps.items()})
        pe=power_records[i]
        if pe is not None and 'checkpoint_count' in pe:
            if pe['status']=='completed':assert pe['checkpoint_count']==len(cps['power'])
            else:assert pe['checkpoint_count']>=len(cps['power'])
        ref=aggregate['cases'][i];assert ref['index']==i and ref['path']==f'case_{i}.json'
        assert ref['sha256']==sha(RUN/ref['path']);case=read(RUN/ref['path'])
        assert ref['status']==case['status'] and case['input_index']==i and case['original_input']==panel['cases'][i]
        assert case['panel_sha256']==sha(ROOT/'panel.json')
        ppath=RUN/f'power_case_{i}.json';assert case['power']['path']==ppath.name
        assert case['power']['sha256']==sha(ppath) and case['power']['status']==(pe['status'] if pe is not None else 'malformed')
        re=None;rp=aggregate['readout_processes'][i]
        if rp is not None:
            re,error=load_saved(RUN/f'readout_case_{i}.json')
            assert case['readout']['path']==f'readout_case_{i}.json' and case['readout']['sha256']==sha(RUN/case['readout']['path'])
            if re is not None:
                assert re['input_index']==i and re['mode']=='readout'
                assert re['panel_sha256']==sha(ROOT/'panel.json') and re['source_case_sha256']==panel['source_cases'][i]['sha256']
                if 'authorization_sha256' in re:assert re['authorization_sha256']==auth_hash
                if 'checkpoint_count' in re:
                    if re['status']=='completed':assert re['checkpoint_count']==len(cps['readout'])
                    else:assert re['checkpoint_count']>=len(cps['readout'])
            else:errors.append(dict(path=f'readout_case_{i}.json',error=error))
        else:assert case['readout'] is None
        seconds=aggregate['power_processes'][i]['elapsed_seconds']+(rp['elapsed_seconds'] if rp is not None else 0)
        assert abs(case['combined_case_process_seconds']-seconds)<1e-8
        complete=re is not None and re.get('status')=='completed' and process_good(rp)
        assert case['status']==('completed' if complete else 'partial')
        if re is not None and re.get('status')=='completed':
            assert case['result']==re['result'] and case['last_checkpoint'] is None
            report=check_readout(re['result'],panel['cases'][i],prior[i],power_refs[i],True)
            if not complete:report['complete']=False
        else:
            if re is not None and cps['readout']:
                selected=cps['readout'][-1]['result'];mode='readout'
            elif pe is not None and pe.get('status')=='completed':selected=pe['result'];mode=None
            elif cps['power']:selected=cps['power'][-1]['result'];mode='power'
            else:selected=None;mode=None
            assert case['result']==selected
            if mode is not None:
                path=RUN/f'{mode}_checkpoint_{i}_{len(cps[mode])-1:04d}.json'
                assert case['last_checkpoint']==dict(path=path.name,sha256=sha(path))
            else:assert case['last_checkpoint'] is None
            if selected is not None and mode=='readout':
                report=check_readout(selected,panel['cases'][i],prior[i],power_refs[i],False)
            else:
                best=prior[i]['incumbent']['energy']
                if selected is not None:best=str(checked_word(panel['cases'][i],selected['incumbent'])[0])
                report=dict(id=panel['cases'][i]['id'],complete=False,validated_lower_bound=prior[i]['lower'],validated_upper_bound=best)
        report['checkpoints']=checkpoint_counts[-1];reports.append(report);readout_records.append(re)
    return reports,controls_report,control,errors

def negative_controls(envelope):
    if envelope is None or envelope.get('status')!='completed':return []
    original=envelope['result'];rejected=[]
    def expect(name,rec):
        try:check_controls(rec)
        except AssertionError:rejected.append(name)
        else:raise AssertionError('corruption was accepted: '+name)
    r=copy.deepcopy(original);r['cases'][1]['steps'][0]['coefficient']='1'
    expect('wrong_s2_recurrence_coefficient',r)
    r=copy.deepcopy(original);assert Q(r['cases'][0]['ideal_norm'])==4
    r['cases'][0]['scores'][0]['value_ideal_norm_power']='4'
    expect('wrong_nonunit_ideal_exponent',r)
    r=copy.deepcopy(original);assert len(r['cases'][2]['readout']['slopes'])==2
    r['cases'][2]['readout']['slopes'].pop()
    expect('missing_root_of_x2_plus_y2',r)
    return rejected

def atomic_write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.tmp',dir=path.parent)
    try:
        with os.fdopen(fd,'w') as f:
            json.dump(enc(value),f,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno())
        os.link(tmp,path)
    except BaseException:
        # Preserve an unpublished temporary as failure evidence.
        raise
    else:os.unlink(tmp)

def main():
    report=dict(status='PARTIAL',cases=[],counts={})
    code=0
    try:
        panel,prior,aggregate,binding=verify_bindings()
        report.update(binding,panel_sha256=sha(ROOT/'panel.json'),freeze_sha256=sha(ROOT/'freeze.json'),results_sha256=sha(RUN/'results.json'))
        checked,row_errors=check_row_files(panel,prior)
        cases,controls,control_envelope,errors=verify_artifacts(panel,prior,aggregate,checked)
        report.update(cases=cases,controls=controls,artifact_errors=row_errors+errors,verified_row_files=len(checked),
                      inherited_costs=panel['inherited_costs'],producer_status=aggregate['status'])
        baseline=dict(COUNTS);report['corruptions']=negative_controls(control_envelope)
        report['counts_before_corruptions']=baseline;report['counts_including_corruptions']=dict(COUNTS)
        passed=aggregate['status']=='PASS' and all(c['complete'] for c in cases) and controls is not None
        passed=passed and len(checked)==40 and not row_errors and not errors and len(report['corruptions'])==3
        if passed:
            assert baseline['main_rows_checked']==40 and baseline['power_score_tests']==132
            assert baseline['coefficient_contraction_slots']==44*81
            assert baseline['coefficient_convolution_products']==44*192
        report['status']='PASS' if passed else 'PARTIAL'
        report['producer_work_counters']='producer instrumentation; direct independent operation counts are separate'
    except TimeoutError as exc:
        report.update(status='PARTIAL',reason=repr(exc),counts=dict(COUNTS));code=0
    except BaseException as exc:
        report.update(status='FAIL',error=repr(exc),traceback=traceback.format_exc(),counts=dict(COUNTS));code=1
    if report['status']=='PARTIAL':
        # Only directly checked original-coordinate words are retained.
        bounds=[]
        try:
            panel=read(ROOT/'panel.json')
            for i,data in enumerate(panel['cases']):
                prior=read(ROOT/panel['source_cases'][i]['path'])['result']
                best,_=checked_word(data,prior['incumbent'])
                for path in sorted(RUN.glob(f'*checkpoint_{i}_*.json')):
                    cp=read(path)
                    assert cp['input_index']==i and cp['panel_sha256']==sha(ROOT/'panel.json')
                    assert cp['source_case_sha256']==panel['source_cases'][i]['sha256']
                    r=cp['result'];assert r['original_input']==data
                    q,_=checked_word(data,r['incumbent']);best=min(best,q)
                bounds.append(dict(id=data['id'],validated_upper_bound=str(best),inherited_lower_bound=prior['lower']))
            report['partial_original_word_bounds']=bounds
        except BaseException as exc:report['partial_word_binding_error']=repr(exc)
    report['seconds']=time.monotonic()-START
    atomic_write(RUN/'independent_results.json',report)
    return code

if __name__=='__main__':raise SystemExit(main())

