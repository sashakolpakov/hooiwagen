"""Independent native-basis and exact intrinsic sharp certificate checker.

Exact utility definitions are copied from prior independent code, never
imported or executed from an old experiment. New sign certificates are
checked by rational polynomial identities, not producer division replay.
Source construction is incomplete until the main/schema review lands.
"""
from fractions import Fraction as Q
from math import gcd,lcm,isqrt,comb
from itertools import product
from pathlib import Path
import copy,hashlib,json,os,sys,tempfile,time,traceback
from flint import fmpq,fmpq_mat,fmpz_mat
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
RUN=ROOT/'run'
START=time.monotonic();COUNTS={};CACHE={}
def charge(k,n=1):COUNTS[k]=COUNTS.get(k,0)+n
def guard():
    if time.monotonic()-START>87:raise TimeoutError('independent soft deadline')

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

def field_power(f,a,n):
    assert n>=0
    out=f.one
    while n:
        if n&1: out=f.mul(out,a)
        a=f.mul(a,a); n//=2
    return out

def checked_word(data,record):
    word=record['word'];n=len(data['gram'])
    assert len(word)==n and any(word) and all(Q(x).denominator==1 for x in word)
    energy=norm(matrix(data['gram']),word);assert energy>0
    eq(energy,record['energy']);return energy,list(map(int,word))

def file_refs(base,items):
    for item in items:
        path=base/item['path'];assert path.stat().st_size==item['bytes'] and sha(path)==item['sha256']
    return len(items)

def process_good(rec):
    return rec is not None and rec['exit_code']==0 and not rec['timed_out'] and rec['launch_or_wait_error'] is None

def load_saved(path):
    try:return read(path),None
    except (OSError,ValueError) as exc:return None,repr(exc)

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


def ptrim(a):
    a=list(map(rat,a))
    while a and not a[-1]:a.pop()
    return tuple(a)


def padd(a,b):
    return ptrim([(a[i] if i<len(a) else Q(0))+(b[i] if i<len(b) else Q(0))
                  for i in range(max(len(a),len(b)))])


def pscale(a,c):return ptrim([x*c for x in a])


def pmul(a,b):
    if not a or not b:return ()
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    charge('polynomial_coefficient_products',len(a)*len(b))
    return ptrim(out)


def pderivative(a):return ptrim([i*a[i] for i in range(1,len(a))])


def peval(a,t):
    value=Q(0)
    for x in reversed(a):value=value*t+x
    charge('polynomial_endpoint_evaluations')
    return value


def sign(a):return int(a>0)-int(a<0)


def variation(signs):
    nz=[s for s in signs if s]
    assert all(s in (-1,1) for s in nz)
    return sum(a!=b for a,b in zip(nz,nz[1:]))


def real_minimal_polynomial(degree=16):
    # Fixed p8 followed by C16=C8^2-2, independently of the producer's
    # step-by-step Chebyshev addition recurrence.
    assert degree in (8,16)
    p8=tuple(map(Q,(2,0,-16,0,20,0,-8,0,1)))
    return p8 if degree==8 else padd(pmul(p8,p8),(Q(-2),))


def field_automorphism(f,value,exponent):
    assert exponent%2==1
    out=[Q(0)]*f.d
    for j,x in enumerate(value):
        k=(j*exponent)%(2*f.d)
        out[k%f.d]+=x*(1 if k<f.d else -1)
    charge('field_automorphisms')
    return tuple(out)


def embed_lower(value):
    return tuple(x for a in value for x in (a,Q(0)))


def tau(value):return tuple(x if i%2==0 else -x for i,x in enumerate(value))


def real_conversion(value,polynomial):
    f=Cyclo(32);assert value==f.conjugate(value)
    g=ptrim(polynomial);assert len(g)<=16
    if 'theta_power_matrix' not in CACHE:
        theta=f.add(f.z,f.conjugate(f.z));powers=[f.one]
        for _ in range(15):powers.append(f.mul(powers[-1],theta))
        CACHE['theta_power_matrix']=cols(powers)
    coordinates=matrix([[x] for x in list(g)+[Q(0)]*(16-len(g))])
    assert column(CACHE['theta_power_matrix']*coordinates,0)==value
    charge('real_field_conversions')
    return g


def exact_native_basis(original,transform):
    n=original.nrows();assert original.ncols()==n and original==original.transpose()
    assert transform.nrows()==transform.ncols()==n and isint(transform)
    assert isint(original) and abs(rat(transform.det()))==1
    reduced=transform*original*transform.transpose()
    mu,pivots=ldlt(reduced)
    delta=Q(127,128);eta=Q(33,64)
    for i in range(n):
        for j in range(i):assert abs(mu[i][j])<=eta
        if i:assert pivots[i]+mu[i][i-1]**2*pivots[i-1]>=delta*pivots[i-1]
    charge('exact_size_inequalities',n*(n-1)//2)
    charge('exact_lovasz_inequalities',n-1)
    return reduced,mu,pivots


def integer_support_bound(g):
    n=g.nrows();assert g==g.transpose()
    radii=[sum(abs(rat(g[i,j])) for j in range(n) if j!=i) for i in range(n)]
    gap=min(rat(g[i,i])-radii[i] for i in range(n))
    diagonal=min(rat(g[i,i]) for i in range(n))
    return dict(row_radii=radii,gap=gap,least_diagonal=diagonal,
                lower=min(diagonal,2*gap) if gap>0 else Q(0))


def primitive_polynomial(a):
    assert a and all(x.denominator==1 for x in a)
    assert gcd(*(abs(int(x)) for x in a))==1


def check_signed_chain(record,p,g):
    """Verify quotient/scale identities; never perform polynomial division."""
    guard();p=ptrim(p);g=ptrim(g);assert len(g)<len(p)
    eq(g,record['query'])
    if not g:
        assert record==dict(kind='zero',query=[],chain=[])
        charge('zero_sign_queries');return []
    assert record['kind']=='nonzero'
    den=lcm(*(x.denominator for x in g));assert record['query_denominator']==den and den>0
    gi=pscale(g,den);eq(gi,record['integer_query'])
    chain=[ptrim(a) for a in record['chain']]
    assert len(chain)>=2 and chain[0]==p and 0<len(chain[1])<len(p)
    assert all(enc(a)==b for a,b in zip(chain,record['chain']))
    for a in chain[1:]:primitive_polynomial(a)
    q0=ptrim(record['initial_quotient']);sc=Q(record['initial_positive_scale']);assert sc>0
    initial=pmul(pderivative(p),gi)
    assert pscale(padd(initial,pscale(pmul(q0,p),-1)),sc)==chain[1]
    assert len(record['steps'])==len(chain)-1
    for i,step in enumerate(record['steps']):
        previous,current=chain[i],chain[i+1]
        quotient=ptrim(step['quotient']);nxt=ptrim(step['next'])
        remainder=padd(previous,pscale(pmul(quotient,current),-1))
        if i==len(chain)-2:
            assert not nxt and step['positive_scale'] is None and not remainder
            assert len(current)==1 and current[0]!=0
        else:
            scale=Q(step['positive_scale']);assert scale>0
            assert nxt==chain[i+2] and 0<len(nxt)<len(current)
            assert pscale(remainder,-scale)==nxt
        charge('verified_remainder_identities')
    charge('verified_signed_chains');return chain


def endpoint_variation(chain,t):
    ss=[sign(peval(a,t)) for a in chain]
    return dict(signs=ss,variation=variation(ss))


def check_query(record,value,indices,p,intervals):
    eq(value,record['element']);g=real_conversion(value,record['polynomial'])
    chain=check_signed_chain(record['certificate'],p,g)
    assert len(record['decisions'])==len(indices);out=[]
    for entry,index in zip(record['decisions'],indices):
        assert entry['interval_index']==index
        if not g:
            assert entry==dict(interval_index=index,left=None,right=None,sign=0);s=0
        else:
            lo,hi=intervals[index]
            left=endpoint_variation(chain,lo);right=endpoint_variation(chain,hi)
            assert entry['left']==left and entry['right']==right
            s=left['variation']-right['variation'];assert s in (-1,1) and entry['sign']==s
        out.append(s);charge('verified_sign_decisions')
    return out


def check_isolation(record):
    p=real_minimal_polynomial();eq(p,record['polynomial'])
    chain=check_signed_chain(record['sturm'],p,(Q(1),));cache={}
    def at(t):
        if t not in cache:cache[t]=endpoint_variation(chain,t)['variation']
        return cache[t]
    def count(lo,hi):
        assert lo<hi and peval(p,lo)!=0 and peval(p,hi)!=0
        return at(lo)-at(hi)
    assert count(Q(-2),Q(2))==16 and count(Q(0),Q(2))==8
    stack=[(Q(-2),Q(2),16)];leaves=[];used=0
    while stack:
        guard();lo,hi,n=stack.pop();assert n>0
        if n==1 and lo*hi>0:leaves.append((lo,hi));continue
        event=record['events'][used];used+=1
        mid=(lo+hi)/2;left=count(lo,mid);right=count(mid,hi)
        eq((lo,hi),event['interval']);eq(mid,event['midpoint'])
        assert event['count']==n and event['left_count']==left and event['right_count']==right
        assert left>=0 and right>=0 and left+right==n
        if right:stack.append((mid,hi,right))
        if left:stack.append((lo,mid,left))
    assert used==len(record['events']);leaves.sort(reverse=True)
    assert len(leaves)==16 and all(a[0]>=b[1] for a,b in zip(leaves,leaves[1:]))
    assert all(count(lo,hi)==1 for lo,hi in leaves)
    assert all(lo>0 for lo,hi in leaves[:8]) and all(hi<0 for lo,hi in leaves[8:])
    eq(leaves,record['intervals']);assert record['odd_exponents']==list(range(1,32,2))
    assert record['root_count']==16 and record['positive_root_count']==8
    charge('shared_root_intervals',16);charge('root_isolation_splits',used)
    return p,leaves


class GateVerifier:
    def __init__(self,h,roots):
        self.f=Cyclo(16);self.big=Cyclo(32);f=self.f;b=self.big
        self.h=h;self.p,self.intervals=roots
        assert h[0][0]==h[1][1] and h[1][0]==f.mul(f.z,h[0][1])
        assert all(h[j][i]==f.conjugate(h[i][j]) for i in range(2) for j in range(2))
        self.c=b.add(embed_lower(h[0][0]),b.mul(b.z,embed_lower(h[0][1])))
        assert self.c!=b.zero and self.c==b.conjugate(self.c)
        self.c_squared=b.mul(self.c,self.c)
        self.det=f.sub(f.mul(h[0][0],h[1][1]),f.mul(h[0][1],h[1][0]));assert self.det!=f.zero
        self.det_squared=f.mul(self.det,self.det)
        self.kernel=f.diagonal_kernel(h)[0]

    def context(self,record):
        eq(self.h,record['hermitian']);eq(self.c,record['metric_element'])
        eq(self.det,record['determinant']);assert record['invariance'] is True

    def check(self,record,coefficients,ideal_norm,cap):
        guard();f=self.f;b=self.big;a,bb=coefficients;assert (a,bb)!=(f.zero,f.zero)
        assert ideal_norm>0 and cap>0
        eq(coefficients,record['coefficients']);eq(Q(ideal_norm),record['ideal_norm']);assert record['cap']==cap
        beta=b.add(b.scale(embed_lower(a),Q(1,2)),
                   b.scale(b.mul(embed_lower(bb),b.conjugate(b.z)),Q(1,4)))
        eq(beta,record['beta']);assert beta!=b.zero
        u=b.parse(record['u']);assert u==b.conjugate(u) and u!=b.zero
        assert b.mul(u,self.c_squared)==b.scale(b.mul(beta,b.conjugate(beta)),4)
        tu=tau(u);eq(tu,record['tau_u'])
        kappa=f.pairing(coefficients,coefficients,self.kernel);eq(kappa,record['kappa'])
        determinant=f.sub(f.mul(f.mul(a,a),f.z),f.scale(f.mul(bb,bb),Q(1,4)))
        delta=f.parse(record['delta'])
        assert f.mul(delta,self.det_squared)==f.mul(determinant,f.conjugate(determinant))
        assert b.add(u,tu)==embed_lower(kappa) and b.mul(u,tu)==embed_lower(delta)
        signs=check_query(record['branch_query'],b.sub(u,tu),list(range(8)),self.p,self.intervals)
        assert len(record['selected'])==8;acc=b.one
        for entry,k,s in zip(record['selected'],range(1,16,2),signs):
            first=field_automorphism(b,u,k);second=field_automorphism(b,tu,k)
            assert second==field_automorphism(b,u,32-k)
            selected=first if s>=0 else second
            eq(dict(exponent=k,sign=s,first=first,second=second,selected=selected),entry)
            acc=b.mul(acc,selected)
        eq(acc,record['sharp_product'])
        score=b.scale(acc,Q(cap**16)/ideal_norm);eq(score,record['normalized_score'])
        final=check_query(record['final_query'],b.sub(score,b.one),[0],self.p,self.intervals)[0]
        assert record['final_sign']==final and record['accepted']==(final<0)
        assert record['status']==('PASS' if final<0 else 'REFUSED_FIXED_DIRECTION')
        assert record['seconds']>=0;charge('complete_gate_certificates')
        return final


def check_image_ideal(record,generators):
    guard();d=len(generators[0]);den=lcm(*(x.denominator for v in generators for x in v))
    assert record['denominator']==den and record['generator_count']==len(generators)
    assert record['generator_sha256']==dh(generators)
    basis=matrix(record['basis']);w=matrix(record['integer_basis'])
    assert basis==w/fmpq(den) and w.nrows()==w.ncols()==d and isint(w)
    source=cols(generators)*fmpq(den);assert isint(source)
    assert isint(w.inv()*source)
    smith=integer(source).snf();diagonal=[abs(int(smith[i,i])) for i in range(d)]
    assert all(diagonal);index=1
    for v in diagonal:index*=v
    assert abs(rat(w.det()))==index
    ideal_norm=Q(index,den**d);eq(ideal_norm,record['norm'])
    assert len(generators)<=128
    hrows=[[int(x) for x in column(w,j)] for j in range(d)]
    assert record['batches']==[dict(offset=0,count=len(generators),rank=d,basis_sha256=dh(hrows))]
    assert record['max_retained_columns']==len(generators) and record['seconds']>=0
    if 'images' in record:eq(generators,record['images']);assert record['image_seconds']>=0
    assert isint(basis)  # The current full dual and all fixed controls are integral-valued.
    charge('smith_image_index_checks');return ideal_norm


def main_image_generators(f,coefficients,value_basis):
    a,b=coefficients;linear=matrix([x+y for x,y in zip(rows(f.multmat(a)),rows(f.multmat(b)))])
    image=linear*value_basis
    return [column(image,k) for k in range(image.ncols())]


def check_control(record,index,verifier):
    f=verifier.f;big=verifier.big;o=f.one;z=f.zero
    scalar=f.add(f.scale(o,2),f.add(f.z,f.conjugate(f.z)))
    specs=[('S_boundary',(o,z),o,0),('P_pass',(z,o),o,-1),
           ('S_plus_2w2P_mixed',(o,f.scale(f.mul(f.z,f.z),2)),o,1),
           ('nonconstant_scalar_P',(z,scalar),scalar,-1)]
    name,coefficients,generator,expected=specs[index]
    assert record['index']==index and record['id']==name;eq(generator,record['generator'])
    generators=[column(f.multmat(generator),j) for j in range(16)]
    jn=check_image_ideal(record['ideal'],generators)
    assert jn==(4 if index==3 else 1)
    final=verifier.check(record,coefficients,jn,1);assert final==expected
    if index==0:
        eq(big.one,record['normalized_score']);assert all(v['sign']==0 for v in record['selected'])
    elif index in (1,3):eq(big.scale(big.one,Q(1,4**8)),record['normalized_score'])
    else:assert [v['sign'] for v in record['selected']]==[1,1,1,-1,-1,-1,-1,-1]
    if index==3:
        symbolic=record['symbolic_norm'];p8=real_minimal_polynomial(8)
        assert [int(x) for x in p8]==symbolic['real_polynomial']
        assert peval(p8,Q(-2))==symbolic['at_minus_two']==2
        assert symbolic['absolute_norm']==4 and rat(f.multmat(generator).det())==4
        eq(Q(4),symbolic['multiplication_determinant'])
    charge('fixed_controls');return final


def check_prepared(record,panel,prior):
    data=panel['original_input'];assert record['original_input']==data==prior['original_input']
    g=matrix(data['gram']);j=matrix(data['action']);assert g.nrows()==g.ncols()==32
    assert j.nrows()==j.ncols()==32 and isint(g) and isint(j) and g==g.transpose();ldlt(g)
    assert power(j,32)==-ident(32) and j.transpose()*g*j==g and int(data['cap'])==8
    v=matrix([[int(i==0)] for i in range(32)]);orbit=[]
    for _ in range(32):orbit.append(column(v,0));v=j*v
    t=cols(orbit[::2]+orbit[1::2]);assert t.det()!=0
    same(record['chart'],rows(t));same(prior['chart']['matrix'],rows(t))
    assert matrix(prior['chart']['inverse'])*t==ident(32)
    f=Cyclo(16);h=[[f.parse(x) for x in rr] for rr in record['hermitian']]
    assert record['hermitian']==prior['hermitian'] and f.gram(h)==t.transpose()*g*t
    k,mono=f.diagonal_kernel(h);eq(k,record['kernel']['kernel']);eq(mono,record['kernel']['monomial_kernel'])
    eq(((f.one,f.zero,f.z),(f.zero,f.one,f.zero)),record['kernel']['transform'])
    assert record['kernel']==prior['kernel']
    acquired=prior['value_acquisition'];assert record['value_basis']==acquired['module']['basis']
    assert record['dual_basis']==acquired['dual_basis'];vb=matrix(record['value_basis']);lam=matrix(record['dual_basis'])
    assert vb.nrows()==vb.ncols()==lam.nrows()==lam.ncols()==32
    trace=lam.transpose()*f.gram(k)*lam;same(record['trace_gram'],rows(trace));same(prior['trace_gram'],rows(trace));ldlt(trace)
    den=lcm(*(x.denominator for rr in rows(trace) for x in rr))
    content=gcd(*(int(x*den) for rr in rows(trace) for x in rr));assert content>0
    assert record['gram_denominator']==den and record['gram_content']==content
    integer_gram=trace*fmpq(den,content);assert isint(integer_gram)
    same(record['integer_gram'],rows(integer_gram))
    assert record['incumbent']==prior['incumbent'];energy,_=checked_word(data,record['incumbent']);assert energy==9
    assert record['inherited_lower']==prior['lower']==3 and record['energy_grid']==grid(g)
    roots=check_isolation(record['roots']);assert record['internal_seconds']>=0
    return dict(data=data,g=g,j=j,t=t,f=f,h=h,value=vb,dual=lam,trace=trace,
                integer_gram=integer_gram,roots=roots,gate=GateVerifier(h,roots))


def check_native(record,certificate,context):
    assert record['native_calls']==1 and record['python_flint']=='0.9.0' and record['flint']=='3.6.0'
    assert record['delta']=='127/128' and record['eta']=='33/64'
    assert record['rep']=='gram' and record['gram']=='exact' and record['transform_requested'] is True
    u=matrix(record['transform']);reduced,mu,piv=exact_native_basis(context['integer_gram'],u)
    same(certificate['transform'],rows(u));same(certificate['reduced_gram'],rows(reduced))
    eq(mu,certificate['mu']);eq(piv,certificate['pivots'])
    eq(Q(127,128),certificate['delta']);eq(Q(33,64),certificate['eta'])
    eq(rat(u.det()),certificate['determinant'])
    buffer=matrix(record['raw_gram']);assert buffer.nrows()==buffer.ncols()==32
    diagnostic=(buffer==reduced);assert certificate['raw_buffer_equal']==diagnostic
    coeff=context['dual']*u.transpose();same(certificate['coefficients'],rows(coeff))
    assert record['native_call_seconds']>=0 and certificate['seconds']>=0
    charge('verified_native_transforms');return coeff,diagnostic


def check_main_row(record,index,coeff,context):
    f=context['f'];v=column(coeff,index);a,b=v[:16],v[16:]
    assert record['index']==index
    generators=main_image_generators(f,(a,b),context['value'])
    jn=check_image_ideal(record['value_ideal'],generators)
    final=context['gate'].check(record,(a,b),jn,8)
    charge('main_rows');return final


def check_readout(record,prepared,context,records,complete=True):
    guard();assert len(records)==32 and [r['index'] for r in records]==list(range(32))
    data=context['data'];g=context['g'];j=context['j'];t=context['t'];f=context['f']
    assert record['original_input']==data
    passing=[r for r in records if r['accepted']]
    assert record['passing_rows']==[r['index'] for r in passing]
    best,word=checked_word(data,prepared['incumbent']);lower=Q(3)
    def accept(v):
        nonlocal best,word
        assert len(v)==32 and any(v) and all(Q(x).denominator==1 for x in v)
        energy=norm(g,v);assert energy>0
        if energy<best:best=energy;word=list(map(int,v))
    def partial():
        energy,w=checked_word(data,record['incumbent'])
        return dict(complete=False,validated_lower_bound='3',validated_upper_bound=str(energy))
    if not passing:
        assert record['acquisition_status']=='no_passing_row' and not record['children']
        assert 'selected_row' not in record
    else:
        first=passing[0];a,b=[f.parse(x) for x in first['coefficients']]
        assert record['selected_row']==first['index']
        content=prepared['energy_grid'];limit=(8//content+1)*content
        independent=None
        for row in passing[1:]:
            c,d=[f.parse(x) for x in row['coefficients']]
            if f.sub(f.mul(a,d),f.mul(b,c))!=f.zero:
                independent=[first['index'],row['index']];break
        if independent is not None:
            assert record['acquisition_status']=='independent_zero_rows'
            assert record['independent_rows']==independent and not record['children']
            lower=max(lower,Q(limit))
        else:
            assert record['acquisition_status']=='certified_cover'
            slopes=check_roots(record['readout'],f,a,b,f.mul(a,f.z))
            if not slopes:
                assert not record['children'];lower=max(lower,Q(limit))
            else:
                assert len(slopes)==2 and len(record['children'])<=2;children=[]
                for ch,beta in zip(record['children'],slopes):
                    basis,gram,bound=check_child(ch,beta,t,g,j,f)
                    support=integer_support_bound(gram);eq(support,ch['support_bound'])
                    lo=max(Q(bound['lower']),support['lower']);eq(lo,ch['certified_lower'])
                    assert lo<=Q(ch['energy']);accept(ch['word']);children.append((basis,gram,lo))
                if len(children)<2:assert not complete;return partial()
                if 'paired_map' not in record:assert not complete;return partial()
                b0,g0,lo0=children[0];b1,g1,lo1=children[1];iso=matrix(record['paired_map'])
                assert isint(iso) and abs(rat(iso.det()))==1 and b1*iso==j*b0
                assert iso.transpose()*g1*iso==g0
                lower=max(lower,min(Q(limit),lo0,lo1))
    eq(lower,record['lower']);eq(dict(word=word,energy=best),record['incumbent']);assert lower<=best
    if complete:
        assert record['phase']=='complete' and record['status']==('EXACT' if lower==best else 'UNKNOWN')
        if lower==best:eq(best,record['minimum'])
        else:assert 'minimum' not in record
    assert record['internal_seconds']>=0
    return dict(complete=complete,status=record['status'],lower=str(lower),upper=str(best),children=len(record['children']))


OLD=ROOT.parent/'unary-trace-square-acquisition'
POW=ROOT.parent/'unary-trace-square-powers'
PHASES=('prepare','native','gates','readout')
CAPS=dict(prepare=5,native=15,gates=60,readout=15)
CONTROL_IDS=['S_boundary','P_pass','S_plus_2w2P_mixed','nonconstant_scalar_P']


def verify_bindings():
    panel=read(ROOT/'panel.json');seal=read(ROOT/'freeze.json');aggregate=read(RUN/'results.json')
    frozen=file_refs(ROOT,seal['files']);inventory=file_refs(RUN,read(RUN/'initial_inventory.json')['files'])
    expected=[];costs={}
    for folder in (OLD,POW):
        for name in ('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json','run/completion.json','run/case_1.json'):
            expected.append(dict(path='../'+folder.name+'/'+name,sha256=sha(folder/name)))
        prior=read(folder/'run/results.json');ind=read(folder/'run/independent_results.json')
        outer=read(folder/'run/outer_process.json');completion=read(folder/'run/completion.json');se=read(folder/'freeze.json')
        assert all(x['status']=='PASS' for x in (prior,ind,outer,completion))
        assert ind['results_sha256']==sha(folder/'run/results.json')
        assert ind['freeze_sha256']==prior['freeze_sha256']==sha(folder/'freeze.json')
        assert ind['panel_sha256']==prior['panel_sha256']==sha(folder/'panel.json')
        assert prior['cases'][1]['sha256']==sha(folder/'run/case_1.json')
        assert completion['outer_process_sha256']==sha(folder/'run/outer_process.json')
        costs[folder.name]=dict(outer_seconds=outer['outer_seconds'],constructor_seconds=se['constructor_seconds'],
                              prepublication_seconds=se['constructor_and_prepublication_seconds'])
    assert panel['bindings']==expected and panel['inherited_costs']==costs
    assert panel['earlier_source_envelopes']==read(POW/'panel.json')['inherited_costs']['earlier_source_envelopes']
    assert panel['source']==dict(path='../unary-trace-square-acquisition/run/case_1.json',sha256=sha(OLD/'run/case_1.json'))
    prior=read(OLD/'run/case_1.json')['result'];assert panel['original_input']==prior['original_input']==read(OLD/'panel.json')['cases'][1]
    assert prior['status']=='UNKNOWN' and Q(prior['lower'])==3 and len(prior['trace_gram'])==32
    energy,_=checked_word(panel['original_input'],prior['incumbent']);assert energy==9
    assert panel['native']==dict(delta='127/128',eta='33/64',rep='gram',gram='exact',transform=True,python_flint='0.9.0',flint='3.6.0')
    assert panel['row_indices']==list(range(32)) and panel['control_ids']==CONTROL_IDS
    assert aggregate['panel_sha256']==sha(ROOT/'panel.json') and aggregate['freeze_sha256']==sha(ROOT/'freeze.json')
    assert aggregate['inherited_costs']==costs and aggregate['earlier_source_envelopes']==panel['earlier_source_envelopes']
    assert seal['budgets']==dict(prepare_seconds=5,native_seconds=15,gates_seconds=60,readout_seconds=15,checker_seconds=90,aggregate_seconds=195)
    return panel,prior,aggregate,dict(frozen_files_checked=frozen,inventory_files_checked=inventory)


def envelope(rec,panel,phase=None):
    assert rec['panel_sha256']==sha(ROOT/'panel.json') and rec['source_sha256']==panel['source']['sha256']
    assert rec['phase'] in PHASES
    if phase is not None:assert rec['phase']==phase
    for name,digest in rec['inputs'].items():assert sha(RUN/name)==digest
    if 'result' in rec:assert rec['max_recorded_numeric_bits']==bitmax(rec['result'])
    if 'status' in rec:
        assert rec['status'] in ('completed','failed') and rec['checkpoint_count']>=0 and rec['internal_seconds']>=0
        if rec['status']=='failed':assert 'error' in rec


def file_ref(name):return dict(path=name,sha256=sha(RUN/name))


def verify_stage_records(panel,aggregate):
    stages=aggregate['stages'];assert len(stages)<=4
    assert [s['phase'] for s in stages]==list(PHASES[:len(stages)])
    assert aggregate['unstarted_stages']==list(PHASES[len(stages):])
    records={};checkpoints={};errors=[]
    for i,stage in enumerate(stages):
        phase=stage['phase'];process=stage['process'];assert process==read(RUN/(phase+'_process.json'))
        assert process['script']=='worker.py' and process['args']==[phase] and process['cap_seconds']==CAPS[phase]
        assert process['elapsed_seconds']>=0
        for k in ('stdout','stderr'):
            assert process[k]==phase+'.'+k and sha(RUN/process[k])==process[k+'_sha256']
        path=RUN/(phase+'.json');rec,error=load_saved(path);records[phase]=rec
        assert stage['record_sha256']==(sha(path) if path.exists() else None)
        if rec is not None:envelope(rec,panel,phase)
        else:errors.append(dict(path=path.name,error=error))
        completed=process_good(process) and rec is not None and rec.get('status')=='completed'
        assert stage['completed']==completed
        if i+1<len(stages):assert completed
        paths=sorted(RUN.glob('checkpoint_'+phase+'_*.json'));cps=[]
        for k,cp_path in enumerate(paths):
            assert cp_path.name==f'checkpoint_{phase}_{k:04d}.json'
            cp,cp_error=load_saved(cp_path)
            if cp is not None:envelope(cp,panel,phase);cps.append(cp)
            else:errors.append(dict(path=cp_path.name,error=cp_error))
        checkpoints[phase]=cps
        if paths:
            last=stage['last_checkpoint'];assert last['path']==paths[-1].name and last['sha256']==sha(paths[-1])
        else:assert stage['last_checkpoint'] is None
        if rec is not None and rec['status']=='completed':assert rec['checkpoint_count']==len(paths)
    if aggregate['status']=='PASS':assert len(stages)==4 and all(s['completed'] for s in stages)
    assert aggregate['producer_envelope_seconds']>=0
    return records,checkpoints,errors
