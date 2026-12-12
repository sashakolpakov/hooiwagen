"""Independent verifier; imports no producer or historical experiment.

Cross-polarizations acquire the value image, diagonal coordinates give
the Fock kernel, and tower norms plus a separate sqrt(2) chart verify
field readout. Exact LLL and search prefixes are replayed independently.
"""
from fractions import Fraction as Q
from math import gcd, lcm, isqrt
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

def check_roots(rec,f,a,b):
    if a==f.zero:
        assert b!=f.zero and rec==dict(kind='axes',slopes=[None,enc(f.zero)],square_trace=[])
        return [None,f.zero]
    assert rec['kind']=='quadratic'
    c=f.divide(b,a); delta=f.sub(f.mul(c,c),f.scale(f.z,4))
    eq(c,rec['normalized_linear']); eq(delta,rec['discriminant'])
    rr=check_square(rec['square_trace'],f,delta)
    slopes=[f.scale(f.sub(z,c),Q(1,2)) for z in rr]
    assert len(slopes) in (0,2); eq(slopes,rec['slopes'])
    for z in slopes: assert f.add(f.add(f.mul(z,z),f.mul(c,z)),f.z)==f.zero
    if slopes: assert f.mul(slopes[0],slopes[1])==f.z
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

def check_case(rec,data,complete=True):
    guard(); assert rec['original_input']==data
    g=matrix(data['gram']); j=matrix(data['action']); n=g.nrows(); d=n//2; cap=int(data['cap']); f=Cyclo(d)
    assert n in (8,32) and isint(g) and isint(j) and g==g.transpose(); ldlt(g)
    bound=unary_bound(g,j); assert rec['original_bound']==bound
    i=min(range(n),key=lambda k:(g[k,k],k)); best=rat(g[i,i]); word=[int(k==i) for k in range(n)]; lower=bound['lower']
    def accept(v):
        nonlocal best,word
        assert any(v) and all(Q(x).denominator==1 for x in v)
        q=norm(g,v); assert q>0
        if q<best: best=q; word=list(map(int,v))
    def partial():
        if 'incumbent' in rec:
            v=rec['incumbent']['word']; q=norm(g,v)
            assert len(v)==n and all(Q(x).denominator==1 for x in v)
            assert any(v) and q==Q(rec['incumbent']['energy']) and q>0
            return dict(id=data['id'],complete=False,validated_upper_bound=str(q),validated_lower_bound=lower)
        return dict(id=data['id'],complete=False)
    cs=[]; v=matrix([[int(k==0)] for k in range(n)])
    for k in range(n): cs.append(column(v,0)); v=j*v
    t=cols(cs[::2]+cs[1::2]); assert t.det()!=0; ti=t.inv()
    same(rec['chart']['matrix'],rows(t)); same(rec['chart']['inverse'],rows(ti))
    h=[[f.parse(a) for a in r] for r in rec['hermitian']]
    assert all(h[b][a]==f.conjugate(h[a][b]) for a in range(2) for b in range(2))
    assert f.gram(h)==t.transpose()*g*t
    if 'value_acquisition' not in rec: assert not complete; return partial()
    pointvals=[]; schedule=[]; cross=[]; xy=[(column(ti,k)[:d],column(ti,k)[d:]) for k in range(n)]
    for a in range(n):
        x,y=xy[a]; va=f.value(x,y); schedule.append([a]); pointvals.append(va); cross.append(va)
        for b in range(a+1,n):
            xx,yy=xy[b]
            schedule.append([a,b]); pointvals.append(f.value(f.add(x,xx),f.add(y,yy)))
            cross.append((f.scale(f.add(f.mul(x,xx),f.mul(f.z,f.mul(y,yy))),2),
                          f.add(f.mul(x,yy),f.mul(xx,y))))
    ac=rec['value_acquisition']; assert ac['point_schedule']==schedule and ac['point_count']==n*(n+1)//2
    assert ac['value_sha256']==dh(pointvals)
    gens=[f.mul(a,z)+f.mul(b,z) for a,b in pointvals for z in f.units]
    value=check_module(ac['module'],gens)
    CACHE.setdefault('value_corruption',(copy.deepcopy(ac['module']),gens))
    # Independent full image from original-coordinate quadratic coefficients.
    crossgens=[f.mul(a,z)+f.mul(b,z) for a,b in cross for z in f.units]
    cv=raw_lattice(crossgens); assert abs(rat(cv.det()))==abs(rat(value.det())) and isint(value.inv()*cv)
    constraints=[]
    for k in range(n):
        a=column(value,k)[:d]; b=column(value,k)[d:]
        constraints += [x+y for x,y in zip(rows(f.multmat(a)),rows(f.multmat(b)))]
    assert ac['constraint_sha256']==dh(constraints) and ac['constraint_rows']==n*d
    cr=check_module(ac['constraint_row_lattice'],constraints)
    lam=matrix(ac['dual_basis']); assert lam==cr.transpose().inv() and isint(matrix(constraints)*lam)
    charge('value_points',len(pointvals)); charge('independent_cross_generators',len(crossgens))
    if 'kernel' not in rec: assert not complete; return partial()
    kernel,monokernel=f.diagonal_kernel(h)
    eq(kernel,rec['kernel']['kernel']); eq(monokernel,rec['kernel']['monomial_kernel'])
    eq([[f.one,f.zero,f.z],[f.zero,f.one,f.zero]],rec['kernel']['transform'])
    trace=lam.transpose()*f.gram(kernel)*lam; ldlt(trace); same(rec['trace_gram'],rows(trace))
    if 'lll' not in rec: assert not complete; return partial()
    assert rec['lll']['soft_seconds']==10
    u=check_lll(rec['lll'],trace); coeff=lam*u.transpose(); same(rec['reduced_coefficients'],rows(coeff))
    passing=[]
    for k,row in enumerate(rec['candidates']):
        guard(); assert k<n and row['index']==k
        a,b=column(coeff,k)[:d],column(coeff,k)[d:]; eq([a,b],row['coefficients'])
        images=[f.add(f.mul(a,column(value,s)[:d]),f.mul(b,column(value,s)[d:])) for s in range(n)]
        ig=[f.mul(z,basis) for z in images for basis in f.units]
        ideal=check_module(row['value_ideal'],ig); assert isint(ideal)
        idealnorm=abs(rat(ideal.det())); eq(idealnorm,row['value_ideal']['norm'])
        kap=f.pairing((a,b),(a,b),kernel); eq(kap,row['kappa'])
        kapnorm=f.real_norm(kap); eq(kapnorm,row['norm_kappa']); eq(kap[0],row['trace_norm'])
        assert kap[0]==rat((u*trace*u.transpose())[k,k])
        score=kapnorm*cap**(n//2)/idealnorm; eq(score,row['score']); assert row['accepted']==(score<1)
        if score<1: passing.append((k,a,b))
        charge('candidate_rows')
    work=rec['work']
    assert work['value_points']==len(pointvals) and work['value_columns']==len(gens) and work['coefficient_constraint_rows']==len(constraints)
    assert work.get('candidate_rows',0)==len(rec['candidates'])
    if len(rec['candidates'])<n: assert not complete; return partial()
    if 'passing_rows' not in rec: assert not complete; return partial()
    assert rec['passing_rows']==[x[0] for x in passing]
    limit=(cap//bound['energy_grid']+1)*bound['energy_grid']
    if not passing:
        assert rec['acquisition_status']=='no_passing_row' and not rec['children']
    else:
        k,a,b=passing[0]; assert rec['selected_row']==k
        independent=next((idx for idx,c,z in passing[1:] if f.sub(f.mul(a,z),f.mul(b,c))!=f.zero),None)
        if independent is not None:
            assert rec['acquisition_status']=='independent_zero_rows' and rec['independent_rows']==[k,independent]
            assert not rec['children']; lower=max(lower,limit)
        else:
            assert rec['acquisition_status']=='certified_cover'; slopes=check_roots(rec['readout'],f,a,b)
            if not slopes:
                assert not rec['children']; lower=max(lower,limit)
            else:
                checked=[]
                for ch,beta in zip(rec['children'],slopes):
                    checked.append(check_child(ch,beta,t,g,j,f)); accept(ch['word'])
                if len(checked)<2: assert not complete; return partial()
                assert len(rec['children'])==2
                if 'paired_map' not in rec: assert not complete; return partial()
                b0,g0,lo0=checked[0]; b1,g1,lo1=checked[1]; iso=matrix(rec['paired_map'])
                assert isint(iso) and abs(rat(iso.det()))==1 and b1*iso==j*b0 and iso.transpose()*g1*iso==g0
                lower=max(lower,min(limit,lo0['lower'],lo1['lower']))
                needed=(n==8 and lower<best)
                if 'child_search' in rec:
                    assert needed
                    assert rec['child_search']['cap']==cap and rec['child_search']['node_limit']==100000
                    assert rec['child_search']['seconds_limit']==5 and not rec['child_search']['identity_basis']
                    assert rec['child_search']['lll']['soft_seconds']==2
                    sl,sb,sw=check_search(rec['child_search'],g0)
                    accept([int(x) for x in column(b0*matrix([[x] for x in sw]),0)])
                    lower=max(lower,min(limit,sl))
                    im=rec['child_search']['improvements']
                    if im:
                        last=im[-1]; orig=[int(x) for x in column(b0*matrix([[x] for x in last['word']]),0)]
                        assert rec['active_child_improvement']==dict(search=last,original_word=orig)
                elif needed and not complete: return partial()
                else: assert not needed
    assert lower<=best; assert rec['lower']==lower
    eq(dict(word=word,energy=best),rec['incumbent'])
    if complete:
        assert rec['phase']=='complete' and rec['status']==('EXACT' if lower==best else 'UNKNOWN')
        if lower==best: eq(best,rec['minimum'])
        else: assert 'minimum' not in rec
    assert rec['max_recorded_numeric_bits']==bitmax(rec)
    return dict(id=data['id'],complete=complete,status=rec['status'],lower=lower,upper=str(best),passing_rows=len(passing))

def check_square_control(rec):
    f=Cyclo(4); delta=f.mul(f.sub(f.one,f.z),f.sub(f.one,f.z))
    eq(delta,rec['discriminant']); rr=check_square(rec['trace'],f,delta)
    slopes=[f.scale(f.add(f.add(f.one,f.z),r),Q(1,2)) for r in rr]
    eq(slopes,rec['slopes']); assert set(slopes)=={f.one,f.z}

def check_controls(rec):
    assert rec['status']=='PASS'
    m=matrix(rows(2*ident(4))+[[0]*4 for _ in range(4)])
    same(rec['fractional']['matrix'],rows(m)); b,p=check_saturation(rec['fractional']['saturation'],m)
    assert p==ident(4)/fmpq(2) and b==matrix(rows(ident(4))+[[0]*4 for _ in range(4)])
    check_square_control(rec['square'])
    f=Cyclo(4); eq(f.z,rec['nonsquare']['discriminant'])
    assert check_square(rec['nonsquare']['trace'],f,f.z)==[] and rec['nonsquare']['roots']==[]
    g=matrix([[5,4,0,0],[4,5,0,0],[0,0,3,1],[0,0,1,3]])
    assert rec['tree']['search']['cap']==3 and rec['tree']['search']['node_limit']==10000
    assert rec['tree']['search']['seconds_limit']==2 and rec['tree']['search']['identity_basis']
    same(rec['tree']['gram'],rows(g)); lo,best,word=check_search(rec['tree']['search'],g)
    inv=g.inv()
    assert all(Q(3)*rat(inv[i,i])<4 for i in range(4))
    energies=[norm(g,v) for v in product((-1,0,1),repeat=4) if any(v)]
    assert min(energies)==best==lo==2 and norm(g,word)==2
    charge('control_box_words',81)
    CACHE['controls']=copy.deepcopy(rec)
    return dict(controls=4,complete_box_words=81,minimum=str(best))

def corruptions():
    outcomes=[]
    def rejected(name,fn):
        try: fn()
        except (AssertionError,ValueError,ZeroDivisionError): outcomes.append(name)
        else: raise AssertionError('accepted corruption: '+name)
    if 'value_corruption' in CACHE:
        rec,gens=CACHE['value_corruption']; rec=copy.deepcopy(rec)
        for key in ('basis','integer_basis'):
            for row in rec[key]: row[0]=str(2*Q(row[0]))
        rejected('value_content',lambda:check_module(rec,gens))
    if 'controls' in CACHE:
        c=CACHE['controls']; bad=copy.deepcopy(c['square']); bad['slopes']=bad['slopes'][:1]
        rejected('missing_nonaxis_root',lambda:check_square_control(bad))
        s=copy.deepcopy(c['fractional']['saturation']); s['parameter_basis']=enc(rows(ident(4)))
        s['basis']=c['fractional']['matrix']
        rejected('integral_parameter_restriction',lambda:check_saturation(s,matrix(c['fractional']['matrix'])))
    return outcomes

def verify_bindings(run):
    panel=read(ROOT/'panel.json'); freeze=read(ROOT/'freeze.json'); result=read(run/'results.json')
    assert freeze['status']=='SEALED'
    for item in freeze['files']:
        p=ROOT/item['path']; assert sha(p)==item['sha256'] and p.stat().st_size==item['bytes']
    assert result['panel_sha256']==sha(ROOT/'panel.json') and result['freeze_sha256']==sha(ROOT/'freeze.json')
    oldpath=ROOT.parent/'sparse-factor-unary-theta/panel.json'; old=read(oldpath)
    assert panel['source_panel_sha256']==sha(oldpath) and panel['source_freeze_sha256']==sha(oldpath.parent/'freeze.json')
    for name,digest in panel['inherited_source_hashes'].items():
        assert old['source_hashes'][name]==digest==sha(ROOT.parent/name)
    picked={c['id']:c for c in old['cases']}
    for k,key in enumerate(('saved-unary-4','saved-unary-6')):
        src=picked[key]; prov=panel['provenance'][k]
        assert prov['source_id']==key and prov['source_original_input']==src
        assert prov['inherited']==next(c for c in old['inherited_case_costs'] if c['id']==key)
        source_index=(4,6)[k]
        source_process=read(ROOT.parent/f'arithmetic-rounded-products/run/case_{source_index}_process.json')
        source_child=read(ROOT.parent/f'arithmetic-rounded-products/run/case_{source_index}.json')['result']['children'][0]
        assert prov['inherited']['source_case_seconds']==source_process['seconds']
        same(src['G'],source_child['gram']); same(src['J'],source_child['action'])
        g=matrix(src['G']); j=matrix(src['J'])
        if k: g=g*(3*ident(g.nrows())+j+j.inv())
        same(panel['cases'][k]['gram'],rows(g)); same(panel['cases'][k]['action'],rows(j))
        expected=6 if k==0 else (int(min(g[i,i] for i in range(g.nrows())))-1)//grid(g)*grid(g)
        assert panel['cases'][k]['cap']==expected
        assert prov['construction']==('unchanged' if k==0 else 'G*(3I+J+J^-1)')
    assert panel['control_count']==4 and panel['bank']==['x^2+w*y^2','x*y']
    inventory=read(run/'initial_inventory.json')
    for item in inventory['files']:
        p=run/item['path']; assert p.is_file() and sha(p)==item['sha256'] and p.stat().st_size==item['bytes']
    for index,label in enumerate(('case_0','case_1','controls')):
        proc=read(run/(label+'_process.json')); assert proc==result['processes'][index]
        assert proc['arguments']==['worker.py',('0','1','controls')[index]]
        assert proc['cap_seconds']==(5 if label=='controls' else 30) and proc['elapsed_seconds']>=0
        assert sha(run/proc['stdout'])==proc['stdout_sha256'] and sha(run/proc['stderr'])==proc['stderr_sha256']
        if result['status']=='PASS':
            assert proc['exit_code']==0 and not proc['timed_out'] and proc['launch_or_wait_error'] is None
    return panel,result,len(freeze['files']),len(inventory['files'])

def check_checkpoints(run,index,data,record,last):
    files=sorted(run.glob(f'checkpoint_{index}_*.json'))
    assert [p.name for p in files]==[f'checkpoint_{index}_{i:04d}.json' for i in range(len(files))]
    if 'checkpoint_count' in record: assert record['checkpoint_count']==len(files)
    previous_lower=0; previous_upper=None; previous_candidates=0; previous_children=0
    phase_rank={'chart':0,'acquired':1,'reduced':2,'candidates':3,'children':4,'paired':5,'child_improvement':6,'complete':7}
    previous_phase=-1
    for p in files:
        cp=read(p); assert cp['input_index']==index and cp['panel_sha256']==sha(ROOT/'panel.json')
        r=cp['result']; assert r['original_input']==data and r['phase'] in phase_rank
        rank=phase_rank[r['phase']]; assert rank>=previous_phase; previous_phase=rank
        assert r['candidates']==last['candidates'][:len(r['candidates'])]
        assert r['children']==last['children'][:len(r['children'])]
        assert len(r['candidates'])>=previous_candidates and len(r['children'])>=previous_children
        previous_candidates=len(r['candidates']); previous_children=len(r['children'])
        inc=r['incumbent']; q=norm(matrix(data['gram']),inc['word'])
        assert len(inc['word'])==len(data['gram']) and all(Q(x).denominator==1 for x in inc['word'])
        assert any(inc['word']) and q==Q(inc['energy']) and q>0
        assert previous_upper is None or q<=previous_upper
        assert previous_lower<=r['lower']<=q; previous_lower=r['lower']; previous_upper=q
        for key in ('chart','hermitian','value_acquisition','kernel','trace_gram','lll','reduced_coefficients','readout','paired_map'):
            if key in r: assert r[key]==last[key]
    if files: assert read(files[-1])['result']==last
    return len(files)

def publish(path,value):
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.independent.',suffix='.tmp',dir=path.parent)
    with os.fdopen(fd,'w') as out:
        json.dump(value,out,sort_keys=True,indent=2); out.write('\n'); out.flush(); os.fsync(out.fileno())
    os.link(tmp,path); os.unlink(tmp)

def main():
    run=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'run'
    report=dict(status='PARTIAL',cases=[],controls=None,corruptions=[],counts=COUNTS)
    try:
        panel,res,fh,ih=verify_bindings(run)
        report.update(results_sha256=sha(run/'results.json'),panel_sha256=sha(ROOT/'panel.json'),
                      freeze_sha256=sha(ROOT/'freeze.json'),frozen_files_checked=fh,inventory_files_checked=ih,
                      producer_field_operation_counters='instrumentation; independent mathematical counts listed separately')
        complete=True
        assert len(res['cases'])==2
        for i,item in enumerate(res['cases']):
            guard(); assert item['index']==i and item['path']==f'case_{i}.json'
            assert item['sha256']==sha(run/item['path']) and item['process_sha256']==sha(run/item['process_path'])
            record=read(run/item['path']); assert record['input_index']==i and record['panel_sha256']==sha(ROOT/'panel.json')
            assert record['status']==item['status']
            if record['status']=='completed':
                r=record['result']; checked=check_case(r,panel['cases'][i],True)
                checked['checkpoints']=check_checkpoints(run,i,panel['cases'][i],record,r)
            else:
                complete=False; files=sorted(run.glob(f'checkpoint_{i}_*.json'))
                if files:
                    cp=read(files[-1]); r=cp['result']; checked=check_case(r,panel['cases'][i],False)
                    checked['checkpoints']=check_checkpoints(run,i,panel['cases'][i],record,r)
                    if record.get('last_checkpoint'):
                        assert record['last_checkpoint']==files[-1].name and record['last_checkpoint_sha256']==sha(files[-1])
                else: checked=dict(id=panel['cases'][i]['id'],complete=False,reason='no completed mathematical checkpoint')
                checked['producer_status']=record['status']
            report['cases'].append(checked)
        cp=run/res['controls_path']
        if cp.exists():
            assert sha(cp)==res['controls_sha256']; cr=read(cp); assert cr['panel_sha256']==sha(ROOT/'panel.json')
            if cr['status']=='completed': report['controls']=check_controls(cr['result'])
            else: complete=False; report['controls']=dict(producer_status=cr['status'])
        else: complete=False
        report['corruptions']=corruptions()
        report['status']='PASS' if complete and res['status']=='PASS' and len(report['corruptions'])==3 else 'PARTIAL'
    except TimeoutError as exc:
        report['status']='PARTIAL'; report['reason']=str(exc)
    except BaseException as exc:
        report['status']='FAIL'; report['error']=repr(exc); traceback.print_exc()
    report['seconds']=time.monotonic()-START
    publish(run/'independent_results.json',report)
    return 1 if report['status']=='FAIL' else 0

if __name__=='__main__': raise SystemExit(main())
