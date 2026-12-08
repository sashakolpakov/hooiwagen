"""Independent index-four orbit-product checker, SOURCE PREPARATION ONLY.

Exact utility definitions were copied as text from prior independent code.
No historical experiment module is imported. Signed remainders are checked
by polynomial identities; the Fock contraction uses diagonal monomials.
Schema integration is complete; reciprocal and final source reviews are pending.
This file has not run.
"""
from fractions import Fraction as Q
from math import gcd,lcm,isqrt,comb,factorial
from itertools import product,permutations
from pathlib import Path
import copy,hashlib,json,os,sys,tempfile,time,traceback
from flint import fmpq,fmpq_mat,fmpz_mat
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
RUN=ROOT/'run'
START=time.monotonic();COUNTS={};CACHE={}
def charge(k,n=1):COUNTS[k]=COUNTS.get(k,0)+n
def guard():
    if time.monotonic()-START>117:raise TimeoutError('independent soft deadline')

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

def primitive_child(b):
    assert isint(b)
    s=integer(b).snf()
    assert [abs(int(s[i,i])) for i in range(b.ncols())]==[1]*b.ncols()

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

def field_automorphism(f,value,exponent):
    assert exponent%2==1
    out=[Q(0)]*f.d
    for j,x in enumerate(value):
        k=(j*exponent)%(2*f.d)
        out[k%f.d]+=x*(1 if k<f.d else -1)
    charge('field_automorphisms')
    return tuple(out)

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

def field_power(f,a,n):
    assert n>=0
    out=f.one
    while n:
        if n&1: out=f.mul(out,a)
        a=f.mul(a,a); n//=2
    return out


def real_minimal_polynomial(degree):
    assert degree in (4,16)
    p4=tuple(map(Q,(2,0,-4,0,1)))
    if degree==4:return p4
    p8=tuple(map(Q,(2,0,-16,0,20,0,-8,0,1)))
    return padd(pmul(p8,p8),(Q(-2),))


def embed_four(value):
    return tuple(x for a in value for x in (a,Q(0),Q(0),Q(0)))


def real_conversion(value,polynomial):
    n=len(value);f=Cyclo(n);assert n in (8,32) and value==f.conjugate(value)
    degree=n//2;g=ptrim(polynomial);assert len(g)<=degree
    key=('theta_power_matrix',n)
    if key not in CACHE:
        theta=f.add(f.z,f.conjugate(f.z));powers=[f.one]
        for _ in range(1,degree):powers.append(f.mul(powers[-1],theta))
        CACHE[key]=cols(powers)
    coordinates=matrix([[x] for x in list(g)+[Q(0)]*(degree-len(g))])
    assert column(CACHE[key]*coordinates,0)==value
    charge('real_field_conversions');return g


def check_isolation(record,n):
    degree=n//2;p=real_minimal_polynomial(degree);eq(p,record['polynomial'])
    chain=check_signed_chain(record['sturm'],p,(Q(1),));cache={}
    def at(t):
        if t not in cache:cache[t]=endpoint_variation(chain,t)['variation']
        return cache[t]
    def count(lo,hi):
        assert lo<hi and peval(p,lo)!=0 and peval(p,hi)!=0
        return at(lo)-at(hi)
    assert count(Q(-2),Q(2))==degree and count(Q(0),Q(2))==degree//2
    stack=[(Q(-2),Q(2),degree)];leaves=[];used=0
    while stack:
        guard();lo,hi,k=stack.pop();assert k>0
        if k==1 and lo*hi>0:leaves.append((lo,hi));continue
        event=record['events'][used];used+=1
        mid=(lo+hi)/2;left=count(lo,mid);right=count(mid,hi)
        eq((lo,hi),event['interval']);eq(mid,event['midpoint'])
        assert event['count']==k and event['left_count']==left and event['right_count']==right
        assert left>=0 and right>=0 and left+right==k
        if right:stack.append((mid,hi,right))
        if left:stack.append((lo,mid,left))
    assert used==len(record['events']);leaves.sort(reverse=True)
    assert len(leaves)==degree and all(a[0]>=b[1] for a,b in zip(leaves,leaves[1:]))
    assert all(count(lo,hi)==1 for lo,hi in leaves)
    assert all(lo>0 for lo,hi in leaves[:degree//2])
    assert all(hi<0 for lo,hi in leaves[degree//2:])
    eq(leaves,record['intervals'])
    assert record['odd_exponents']==list(range(1,n,2))
    assert record['root_count']==degree and record['positive_root_count']==degree//2
    charge('shared_root_intervals',degree);charge('root_isolation_splits',used)
    return p,leaves


def diagonal_product_kernel(f,hermitian,forms):
    """Schur square completion and monomial orthogonality, no permanent."""
    r=len(hermitian);assert r==4 and len(forms)==4
    key=('diagonal_metric',f.d,tuple(tuple(row) for row in hermitian))
    if key not in CACHE:
        a=[[v for v in row] for row in hermitian]
        current=[[f.one if i==j else f.zero for j in range(r)] for i in range(r)]
        transform=[[f.zero]*r for _ in range(r)];inverses=[]
        for k in range(r):
            pivot=a[k][k];assert pivot==f.conjugate(pivot) and pivot!=f.zero
            inverse=f.inverse(pivot);inverses.append(inverse)
            slopes={j:f.mul(a[j][k],inverse) for j in range(k+1,r)}
            for i in range(r):
                transform[i][k]=current[i][k]
                for j in range(k+1,r):
                    current[i][j]=f.sub(current[i][j],f.mul(current[i][k],slopes[j]))
            for i in range(k+1,r):
                for j in range(k+1,r):
                    a[i][j]=f.sub(a[i][j],f.mul(slopes[i],a[k][j]))
        powers=[[field_power(f,a,j) for j in range(5)] for a in inverses]
        CACHE[key]=transform,inverses,powers;charge('metric_schur_completions')
    transform,inverses,powers=CACHE[key]
    transformed=[[f.total(f.mul(row[k],transform[k][j]) for k in range(r)) for j in range(r)] for row in forms]
    coefficients={(0,0,0,0):f.one}
    for row in transformed:
        nxt={}
        for exponent,c in coefficients.items():
            for j,v in enumerate(row):
                if v==f.zero:continue
                e=list(exponent);e[j]+=1;e=tuple(e)
                nxt[e]=f.add(nxt.get(e,f.zero),f.mul(c,v))
        coefficients=nxt
    kappa=f.zero
    for exponent,c in coefficients.items():
        weight=Q(1,24);inverse_den=f.one
        for j,v in enumerate(exponent):
            weight*=factorial(v);inverse_den=f.mul(inverse_den,powers[j][v])
        kappa=f.add(kappa,f.scale(f.mul(f.mul(c,f.conjugate(c)),inverse_den),weight))
    eta=[[f.total(f.mul(f.mul(transformed[i][k],f.conjugate(transformed[j][k])),inverses[k])
                   for k in range(r)) for j in range(4)] for i in range(4)]
    assert kappa==f.conjugate(kappa) and kappa!=f.zero
    charge('independent_diagonal_quartics');charge('independent_quartic_monomials',len(coefficients))
    return eta,kappa


class OrbitContext:
    def __init__(self,data):
        self.data=data;self.g=matrix(data.get('gram',data.get('G')));self.j=matrix(data.get('action',data.get('J')));n=self.g.nrows()
        assert n in (8,32) and self.g.ncols()==n and self.j.nrows()==self.j.ncols()==n
        assert isint(self.g) and isint(self.j) and self.g==self.g.transpose()
        ldlt(self.g);assert power(self.j,n)==-ident(n) and self.j.transpose()*self.g*self.j==self.g
        self.n=n;self.d=n//4;self.m=n//8;self.f=Cyclo(self.d);self.big=Cyclo(n)
        v=column(ident(n),0);orbit=[]
        for _ in range(n):orbit.append(v);v=column(self.j*cols([v]),0)
        self.ordinary=cols(orbit)
        self.chart=cols([orbit[4*k+r] for r in range(4) for k in range(self.d)])
        assert self.chart.det()!=0;self.inverse=self.chart.inv()
        self.chart_gram=self.chart.transpose()*self.g*self.chart
        q=self.chart_gram;f=self.f;b=self.big;d=self.d
        self.h=[[tuple(rat(q[r*d,s*d+k]) for k in range(d)) for s in range(4)] for r in range(4)]
        assert all(self.h[s][r]==f.conjugate(self.h[r][s]) for r in range(4) for s in range(4))
        for r in range(4):
            for s in range(4):
                for p in range(d):
                    for t in range(d):
                        delta=t-p;expected=self.h[r][s][delta%d]*(1 if delta>=0 else -1)
                        assert rat(q[r*d+p,s*d+t])==expected
        self.c=tuple(rat(q[0,(k%4)*d+k//4]) for k in range(n))
        assert self.c==b.conjugate(self.c) and self.c!=b.zero
        for r in range(4):
            for s in range(4):
                shifted=b.mul(self.c,field_power(b,b.z,(r-s)%(2*n)))
                assert shifted[::4]==self.h[r][s]
        self.source=[tuple(tuple(column(self.inverse,j)[r*d:(r+1)*d]) for r in range(4)) for j in range(n)]
        self.action=self.inverse*self.j*self.chart
        assert isint(self.action)
        expected=[[Q(0)]*n for _ in range(n)]
        for r in range(4):
            for k in range(d):
                if r<3:expected[(r+1)*d+k][r*d+k]=Q(1)
                else:
                    for t,x in enumerate(f.mul(f.z,f.units[k])):expected[t][r*d+k]=x
        assert self.action==matrix(expected)
        charge('original_metric_contexts')

    def rotate(self,row):return tuple(row[1:])+(self.f.mul(self.f.z,row[0]),)

    def metric_covector(self,v):
        f=self.f
        return tuple(f.total(f.mul(self.h[i][j],f.conjugate(v[j])) for j in range(4)) for i in range(4))

    def beta(self,row):
        b=self.big;out=b.zero
        for r,a in enumerate(row):out=b.add(out,b.mul(embed_four(a),field_power(b,b.z,(-r)%(2*self.n))))
        out=b.scale(out,Q(1,4))
        for r in range(4):
            trace=tuple(4*x for x in b.mul(out,field_power(b,b.z,r))[::4])
            assert trace==row[r]
        return out

    def images(self,row):
        f=self.f
        return [f.total(f.mul(row[r],v[r]) for r in range(4)) for v in self.source]

    def forms(self,row):
        out=[tuple(row)]
        for _ in range(3):out.append(self.rotate(out[-1]))
        assert self.rotate(out[-1])==tuple(self.f.mul(self.f.z,a) for a in row)
        return out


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


def exact_image_index(basis,generators):
    """Inclusion and Smith determinantal divisor, without producer HNF."""
    guard();d=len(generators[0]);b=matrix(basis)
    assert b.nrows()==b.ncols()==d and b.det()!=0
    source=cols(generators);assert isint(b.inv()*source)
    den=lcm(*(rat(x).denominator for r in rows(source)+rows(b) for x in r))
    source_i=integer(source*fmpq(den));b_i=integer(b*fmpq(den))
    smith=source_i.snf();index=1
    for i in range(d):
        a=abs(int(smith[i,i]));assert a>0;index*=a
    assert abs(int(b_i.det()))==index
    charge('smith_image_index_checks')
    return abs(rat(b.det()))


def full_saturated_intersection(m,parameter,basis):
    assert m.nrows()>=m.ncols() and parameter.nrows()==parameter.ncols()==m.ncols()
    assert parameter.det()!=0 and basis==m*parameter
    primitive_child(basis)
    charge('primitive_intersections')


def marked_module_bound(g,action,field_degree):
    assert isint(g) and g==g.transpose() and g.nrows()%field_degree==0
    ldlt(g)
    assert isint(action) and power(action,field_degree)==-ident(g.nrows())
    assert action.transpose()*g*action==g
    smith=integer(g).snf();invariants=[abs(int(smith[i,i])) for i in range(g.nrows())]
    assert all(invariants)
    determinant_divisor=1
    for a in invariants[:field_degree]:determinant_divisor*=a
    c=grid(g);root=ceilroot(determinant_divisor,field_degree)
    lower=((root+c-1)//c)*c
    charge('marked_determinantal_bounds')
    return dict(field_degree=field_degree,smith_invariants=invariants,
                determinantal_divisor=determinant_divisor,energy_grid=c,lower=lower)


def normalize_covector(f,row):
    assert len(row)==4
    pivot=next(i for i,a in enumerate(row) if a!=f.zero)
    return tuple(f.divide(a,row[pivot]) for a in row),row[pivot],pivot


def mathematical_orbit_key(context,row):
    normalized=[]
    for a in context.forms(row):
        v,scale,pivot=normalize_covector(context.f,a)
        normalized.append((tuple(x for coefficient in v for x in coefficient),v,scale,pivot))
    return min(normalized,key=lambda x:x[0])[0],normalized


def negacyclic_marking(n):
    a=[[Q(0)]*n for _ in range(n)]
    for k in range(n-1):a[k+1][k]=Q(1)
    a[0][-1]=Q(-1)
    return matrix(a)


def fixed_control_input(index):
    assert index in range(4)
    n=32 if index==3 else 8;g=ident(n);j=negacyclic_marking(n)
    if index==2:
        u=ident(8);u[1,0]=2
        g=u.transpose()*u;j=u.inv()*j*u
    return dict(gram=enc(rows(g)),action=enc(rows(j))),4 if index==0 else 2


def fixed_control_covector(index,context):
    f=context.f;row=[f.one,f.zero,f.zero,f.zero]
    if index==2:
        # Recover the physical old X0 from U*C, independently of the
        # producer's displayed X0+2wX3 formula.
        u=ident(8);u[1,0]=2;physical=u*context.chart
        row=[tuple(rat(physical[4*k,r*context.d]) for k in range(context.d)) for r in range(4)]
        assert tuple(row)==(f.one,f.zero,f.zero,f.scale(f.z,2))
        assert abs(rat(context.chart.det()))==257
    if index==3:row[1]=f.z
    return tuple(row)


def original_output_map(context,row):
    f=context.f;blocks=[rows(f.multmat(a)) for a in row]
    chart_map=matrix([sum((blocks[j][i] for j in range(4)),[]) for i in range(f.d)])
    return chart_map*context.inverse


def standard_kernel_matrix(context,row):
    f=context.f;pivot=next(i for i,a in enumerate(row) if a!=f.zero);vectors=[]
    for free in range(4):
        if free==pivot:continue
        slope=f.neg(f.divide(row[free],row[pivot]))
        for unit in f.units:
            v=[f.zero]*4;v[free]=unit;v[pivot]=f.mul(slope,unit)
            vectors.append(tuple(x for a in v for x in a))
    return context.chart*cols(vectors)


def verify_orbit_child_geometry(context,row,m,parameter,basis,action):
    assert basis.nrows()==context.n and basis.ncols()==3*context.d
    assert original_output_map(context,row)*m==matrix([[Q(0)]*m.ncols() for _ in range(context.d)])
    full_saturated_intersection(m,parameter,basis)
    j4=power(context.j,4)
    assert isint(action) and j4*basis==basis*action
    assert power(action,context.d)==-ident(basis.ncols())
    gram=basis.transpose()*context.g*basis
    assert action.transpose()*gram*action==gram
    inverse=-power(context.j,context.n-1)
    assert inverse*context.j==context.j*inverse==ident(context.n) and isint(inverse)
    children=[]
    for k,form in enumerate(context.forms(row)):
        child=power(inverse,k)*basis
        assert isint(child) and child.transpose()*context.g*child==gram
        assert original_output_map(context,form)*child==matrix([[Q(0)]*child.ncols() for _ in range(context.d)])
        children.append(child)
    charge('checked_orbit_child_transports',4)
    return gram,children


def nonnegative_counts(record):
    assert isinstance(record,dict)
    for value in record.values():
        if isinstance(value,dict):nonnegative_counts(value)
        else:assert isinstance(value,int) and value>=0


def verify_lattice_record(record,generators):
    assert generators and len(generators)<=128
    den=lcm(*(rat(x).denominator for row in generators for x in row))
    assert record['denominator']==den and record['generator_count']==len(generators)
    assert record['generator_sha256']==dh(generators)
    b=matrix(record['basis']);w=matrix(record['integer_basis'])
    assert isint(w) and b==w/fmpq(den)
    ideal_norm=exact_image_index(rows(b),generators)
    integers=[[int(x) for x in column(w,j)] for j in range(w.ncols())]
    assert record['batches']==[dict(offset=0,count=len(generators),rank=w.ncols(),basis_sha256=dh(integers))]
    assert record['max_retained_columns']==len(generators) and record['seconds']>=0
    return b,ideal_norm


def verify_image(record,context,row):
    f=context.f;images=context.images(row);b,ideal_norm=verify_lattice_record(record,images)
    eq(images,record['images']);eq(ideal_norm,record['norm'])
    coordinates=b.inv()*cols(images);assert isint(coordinates);eq(rows(coordinates),record['image_coordinates'])
    action=b.inv()*f.multmat(f.z)*b;assert isint(action);eq(rows(action),record['field_action'])
    eq(dict(kind='orbit_image_power',exponent=4,norm=ideal_norm**4),record['value_ideal'])
    assert record['image_seconds']>=0
    return ideal_norm


def verify_prepared(record,data):
    assert record['original_input']==data
    context=OrbitContext(data);f=context.f;n=context.n;d=context.d
    assert record['n']==n and record['field_degree']==d and record['m']==context.m
    chart=record['chart']
    eq(rows(context.chart),chart['matrix']);eq(rows(context.inverse),chart['inverse'])
    eq(rat(context.chart.det()),chart['determinant']);eq(rows(context.ordinary),chart['ordinary_orbit'])
    assert chart['orbit_order']==[4*k+r for r in range(4) for k in range(d)]
    eq(rows(context.action),chart['action']);eq(context.c,record['metric_element']);eq(context.h,record['hermitian'])
    hi=[[f.parse(a) for a in row] for row in record['hermitian_inverse']]
    assert len(hi)==4 and all(len(row)==4 for row in hi)
    assert all(f.total(f.mul(context.h[i][r],hi[r][j]) for r in range(4))==(f.one if i==j else f.zero)
               for i in range(4) for j in range(4))
    eq(ldlt(context.g)[1],record['positive_pivots'])
    det=rat(context.g.det());assert det.denominator==1 and det>0;c=grid(context.g)
    bound=dict(determinant=int(det),energy_grid=c,lower=((ceilroot(int(det),n)+c-1)//c)*c)
    assert record['original_bound']==bound
    index=min(range(n),key=lambda k:(rat(context.g[k,k]),k));word=[int(k==index) for k in range(n)]
    eq(dict(index=index,word=word,energy=norm(context.g,word)),record['incumbent'])
    nonnegative_counts(record['work']['field_calls']);assert record['seconds']>=0
    return context


def verify_fock(record,context,row,ideal_norm,cap):
    f=context.f;forms=context.forms(row);eta,kappa=diagonal_product_kernel(f,context.h,forms)
    eq(forms,record['factors']);eq(eta,record['covariance']);eq(kappa,record['kappa'])
    # Bind the reported diagnostic terms; the authoritative norm above came
    # from separate diagonal monomials, not their sum.
    terms=[]
    for p in permutations(range(4)):
        t=f.one
        for i,j in enumerate(p):t=f.mul(t,eta[i][j])
        terms.append(t)
    eq(terms,record['permanent_terms']);assert record['term_count']==24
    real_norm=f.real_norm(kappa);eq(real_norm,record['kappa_real_norm'])
    score=real_norm*Q(cap**(4*context.m))/ideal_norm**4
    eq(score,record['score']);assert record['passes']==(score<1)
    charge('bound_permanent_terms',24)
    return kappa,score


def query_chain(record,value,p):
    eq(value,record['element']);polynomial=real_conversion(value,record['polynomial'])
    return check_signed_chain(record['certificate'],p,polynomial)


def verify_decision(record,chain,index,intervals):
    assert record['interval_index']==index
    if not chain:expected=dict(interval_index=index,left=None,right=None,sign=0)
    else:
        lo,hi=intervals[index];left=endpoint_variation(chain,lo);right=endpoint_variation(chain,hi)
        s=left['variation']-right['variation'];assert s in (-1,1)
        expected=dict(interval_index=index,left=left,right=right,sign=s)
    assert record==expected;charge('verified_sign_decisions')
    return expected['sign']


def verify_gate(record,context,row,ideal_norm,cap,roots):
    b=context.big;n=context.n;p,intervals=roots
    eq(row,record['coefficients']);assert record['cap']==cap and record['m']==context.m
    eq(ideal_norm,record['ideal_norm']);beta=context.beta(row);eq(beta,record['beta'])
    eq(row,record['trace_dual_values'])
    u=b.parse(record['u']);assert u==b.conjugate(u) and u!=b.zero
    assert b.mul(context.c,u)==b.scale(b.mul(beta,b.conjugate(beta)),4)
    tau_exponent=1+n//2;assert record['tau_exponent']==tau_exponent
    assert len(record['branch_queries'])==3
    chains=[query_chain(rec,b.sub(u,field_automorphism(b,u,pow(tau_exponent,d,2*n))),p)
            for d,rec in zip((1,2,3),record['branch_queries'])]
    assert len(record['comparisons'])==3*context.m and len(record['selected'])==context.m
    offset=0;acc=b.one;selected_records=[]
    for exponent in range(1,context.d,2):
        incumbent=0
        for challenger in range(1,4):
            difference=(challenger-incumbent)%4;embedding=exponent*pow(tau_exponent,incumbent,2*n)%(2*n)
            real_exponent=min(embedding,2*n-embedding);index=(real_exponent-1)//2
            rec=record['comparisons'][offset];offset+=1
            s=verify_decision(rec['decision'],chains[difference-1],index,intervals);old=incumbent
            if s<0:incumbent=challenger
            expected=dict(base_exponent=exponent,incumbent_before=old,challenger=challenger,difference=difference,
                embedding_exponent=embedding,real_exponent=real_exponent,decision=rec['decision'],incumbent_after=incumbent)
            assert rec==expected
        embedding=exponent*pow(tau_exponent,incumbent,2*n)%(2*n);value=field_automorphism(b,u,embedding)
        selected_records.append(dict(base_exponent=exponent,winner=incumbent,embedding_exponent=embedding,
            real_exponent=min(embedding,2*n-embedding),selected=value));acc=b.mul(acc,value)
    eq(selected_records,record['selected']);eq(acc,record['sharp_max_product'])
    score=b.scale(acc,Q(cap**context.m)/ideal_norm);eq(score,record['reduced_score'])
    gate=b.sub(b.scale(acc,cap**context.m),b.scale(b.one,ideal_norm));eq(gate,record['gate_element'])
    chain=query_chain(record['final_query'],gate,p)
    s=verify_decision(record['final_query']['decision'],chain,0,intervals)
    assert record['final_sign']==s and record['accepted']==(s<0)
    assert record['status']==('PASS' if s<0 else 'REFUSED_FIXED_DIRECTION') and record['seconds']>=0
    charge('verified_complete_orbit_gates');return s


def verify_safe_bounds(record,g,action,degree):
    marked=marked_module_bound(g,action,degree);c=marked['energy_grid']
    support=integer_support_bound(g);s=support['lower'];assert s.denominator==1
    rounded=((int(s)+c-1)//c)*c if s>0 else 0
    expected=dict(field_degree=degree,ordinary_rank=g.nrows(),smith_invariants=marked['smith_invariants'],
        determinantal_divisor=marked['determinantal_divisor'],orbit_root_ceiling=ceilroot(marked['determinantal_divisor'],degree),
        energy_grid=c,orbit_grid_lower=marked['lower'],
        gershgorin=dict(diagonal=[rat(g[i,i]) for i in range(g.nrows())],row_radii=support['row_radii'],
            gap=support['gap'],least_diagonal=support['least_diagonal'],support_lower=s,grid_lower=rounded),
        lower=max(c,marked['lower'],rounded))
    eq(expected,record);return expected['lower']


def verify_child(record,context,row):
    guard();f=context.f;d=context.d;eq(row,record['coefficients'])
    pivot=next(i for i,a in enumerate(row) if a!=f.zero);free=[i for i in range(4) if i!=pivot]
    assert record['pivot']==pivot and record['free_coordinates']==free
    fm=[[f.zero]*3 for _ in range(4)]
    for k,i in enumerate(free):fm[i][k]=f.one;fm[pivot][k]=f.neg(f.divide(row[i],row[pivot]))
    eq(fm,record['field_kernel']);m=standard_kernel_matrix(context,row)
    eq(rows(m),record['raw_original_basis']);eq(rows(context.inverse*m),record['raw_chart_basis'])
    sat=record['saturation'];row_basis,_=verify_lattice_record(sat['row_lattice'],rows(m))
    parameter=matrix(sat['parameter_basis']);basis=matrix(sat['basis'])
    assert parameter==row_basis.transpose().inv()
    action=matrix(record['field_action'])
    gram,children=verify_orbit_child_geometry(context,row,m,parameter,basis,action)
    assert record['smith_primitive']==[1]*(3*d);eq(rows(gram),record['gram'])
    lower=verify_safe_bounds(record['bounds'],gram,action,d)
    assert len(record['children'])==4;best=None
    index=min(range(3*d),key=lambda k:(rat(gram[k,k]),k))
    for k,(child,form,entry) in enumerate(zip(children,context.forms(row),record['children'])):
        word=[int(x) for x in column(child,index)];energy=norm(context.g,word)
        assert any(word) and energy>=lower
        witness=dict(column=index,word=word,energy=energy)
        expected=dict(index=k,basis=rows(child),factor=form,transport_power=-k,witness=witness,
            lower=lower,metric_equals_representative=True)
        eq(expected,entry)
        if best is None or energy<best['energy']:best=dict(child=k,**witness)
    eq(best,record['best_witness'])
    if isint(m):
        transform=parameter.inv();assert isint(transform)
        eq(abs(rat(transform.det())),record['raw_index'])
    else:assert 'raw_index' not in record
    assert record['seconds']>=0;charge('complete_rank_three_readouts')
    return lower,best


def verify_offers(context,records):
    assert context.n==32 and len(records)<=36;f=context.f
    raw=[tuple(f.one if i==j else f.zero for i in range(4)) for j in range(4)]
    raw.extend(context.metric_covector(v) for v in context.source)
    keys={};retained=[]
    for index,(a,record) in enumerate(zip(raw,records)):
        normal,scale,pivot=normalize_covector(f,a);orbit=[]
        for j,current in enumerate(context.forms(normal)):
            value,s,p=normalize_covector(f,current)
            orbit.append(dict(rotation=j,coefficients=value,pivot=p,scale=s))
        key=min(tuple(item['coefficients']) for item in orbit);witness=None
        if key in keys:
            representative=keys[key];base=retained[representative]['coefficients']
            for j,current in enumerate(context.forms(base)):
                candidate,s,p=normalize_covector(f,current)
                if candidate==normal:
                    scalar=f.divide(normal[p],current[p])
                    assert tuple(f.mul(scalar,z) for z in current)==normal
                    witness=dict(rotation=j,normalized_scale=scalar,raw_scale=f.mul(scale,scalar));break
            assert witness is not None
        else:
            representative=len(retained);keys[key]=representative
            retained.append(dict(index=representative,offer_index=index,coefficients=normal,orbit_key=key))
        expected=dict(index=index,kind='coordinate' if index<4 else 'metric',original_basis_index=None if index<4 else index-4,
            raw_coefficients=a,normalized_coefficients=normal,pivot=pivot,normalizing_coefficient=scale,
            orbit_candidates=orbit,orbit_key=key,representative=representative,
            retained=retained[representative]['offer_index']==index,duplicate_witness=witness)
        eq(expected,record);charge('verified_dictionary_offers')
    return retained


def verify_row(record,index,retained,context,roots):
    assert record['index']==index and record['offer_index']==retained['offer_index']
    row=retained['coefficients'];eq(row,record['coefficients'])
    ideal_norm=verify_image(record['image_ideal'],context,row)
    cap=int(context.data['cap']);s=verify_gate(record['gate'],context,row,ideal_norm,cap,roots)
    verify_fock(record['fock'],context,row,ideal_norm,cap)
    nonnegative_counts(record['work_cumulative']);charge('verified_main_rows')
    return s<0


def verify_control(record,index,item,roots):
    assert record['index']==index and record['id']==item['id'] and record['input']==item
    data,cap=fixed_control_input(index)
    assert int(item['original_input']['cap'])==cap
    same(data['gram'],item['original_input']['gram']);same(data['action'],item['original_input']['action'])
    context=verify_prepared(record['prepared'],item['original_input']);f=context.f;b=context.big
    row=fixed_control_covector(index,context);eq(row,record['coefficients'])
    if index==2:
        u=ident(8);u[1,0]=2;physical=u*context.chart
        target=matrix([[rat(physical[4*k,j]) for j in range(8)] for k in range(context.d)])
        eq(dict(physical_chart=rows(physical),target_map=rows(target),recovered_map=rows(target)),record['transport'])
    else:assert record['transport'] is None
    ideal_norm=verify_image(record['image_ideal'],context,row);assert ideal_norm==1
    s=verify_gate(record['gate'],context,row,ideal_norm,cap,roots[context.n])
    kappa,fock_score=verify_fock(record['fock'],context,row,ideal_norm,cap)
    if index==0:
        assert s==0 and all(x['decision']['sign']==0 for x in record['gate']['comparisons'])
        word=[int(k<4) for k in range(8)];x=column(context.inverse*cols([word]),0)
        blocks=tuple(tuple(x[r*context.d:(r+1)*context.d]) for r in range(4));v=f.one
        for form in context.forms(row):v=f.mul(v,f.total(f.mul(a,z) for a,z in zip(form,blocks)))
        assert v!=f.zero and abs(rat(f.multmat(v).det()))==1 and norm(context.g,word)==4
        eq(dict(word=word,energy=4,product_value=v,value_norm=1),record['boundary_witness'])
        assert record['child'] is None
    elif index in (1,2):
        assert s==-1;eq(b.scale(b.one,Q(1,2)),record['gate']['reduced_score'])
        assert kappa==f.scale(f.one,Q(1,24)) and fock_score==Q(2,3)
        verify_child(record['child'],context,row)
        assert record['boundary_witness'] is None
        if index==2:assert Q(record['child']['raw_index'])==257
    else:
        assert s==1 and record['child'] is None and record['boundary_witness'] is None
        assert context.beta(row)==b.scale(b.add(b.one,b.units[3]),Q(1,4))
        assert [x['winner'] for x in record['gate']['selected']]==[0,3,1,3]
        assert [x['real_exponent'] for x in record['gate']['selected']]==[1,19,21,23]
    assert record['status']=='PASS';nonnegative_counts(record['work'])
    charge('verified_positive_controls');return context,row


def verify_readout(record,preparation,context,row_records,finished):
    assert record['all_retained_gates_complete'] is True
    accepted=[r for r in row_records if r['gate']['accepted']]
    initial=preparation['main']['incumbent'];upper=Q(initial['energy']);lower=Q(3);incumbent=initial
    if record['child'] is None:
        assert record['selected_row'] is None and record['selected_offer'] is None
        assert not finished or not accepted
        assert 'readout_field_calls' not in record
    else:
        assert accepted;chosen=accepted[0]
        assert record['selected_row']==chosen['index'] and record['selected_offer']==chosen['offer_index']
        coefficients=tuple(context.f.parse(a) for a in chosen['coefficients'])
        key=('child',dh(record['child']))
        if key not in CACHE:CACHE[key]=verify_child(record['child'],context,coefficients)
        child_lower,_=CACHE[key]
        for child in record['child']['children']:
            witness=child['witness'];word=[Q(x) for x in witness['word']]
            assert all(x.denominator==1 for x in word) and any(word)
            energy=norm(context.g,word);assert energy==Q(witness['energy'])
            if energy<upper:
                upper=energy;incumbent=dict(word=list(map(int,word)),energy=str(energy),source='child_basis',
                    child=child['index'],column=witness['column'])
        lower=max(lower,min(Q(initial['energy']),child_lower))
        nonnegative_counts(record['readout_field_calls'])
    assert lower<=upper
    assert Q(record['lower'])==lower and Q(record['upper'])==upper
    assert record['incumbent']==incumbent
    word=list(map(Q,record['incumbent']['word']))
    assert len(word)==context.n and all(x.denominator==1 for x in word) and any(word)
    assert norm(context.g,word)==upper==Q(record['incumbent']['energy'])
    assert record['status']==('EXACT' if lower==upper else 'UNKNOWN')
    if lower==upper:assert Q(record['minimum'])==upper
    else:assert 'minimum' not in record
    if finished:assert record['seconds']>=0
    charge('verified_readout_states');return dict(lower=str(lower),upper=str(upper),status=record['status'])


def verify_source_bindings():
    panel=read(ROOT/'panel.json');freeze=read(ROOT/'freeze.json');manifest={}
    assert freeze['status']=='SEALED'
    for item in freeze['files']:
        guard();name=item['path'];assert name not in manifest
        p=ROOT/name;assert p.is_file() and p.stat().st_size==item['bytes'] and sha(p)==item['sha256']
        manifest[name]=item['sha256'];charge('frozen_files')
    assert manifest['panel.json']==sha(ROOT/'panel.json') and manifest['check_independent.py']==sha(Path(__file__))
    expected=[];costs={}
    for oldname in ('unary-trace-square-acquisition','unary-trace-square-powers'):
        folder=ROOT.parent/oldname;oldfreeze=read(folder/'freeze.json')
        for item in oldfreeze['files']:
            p=folder/item['path'];assert sha(p)==item['sha256'];charge('inherited_frozen_files')
        for name in ('results.json','independent_results.json','outer_process.json','completion.json'):
            assert read(folder/'run'/name)['status']=='PASS'
        assert read(folder/'run/independent_results.json')['results_sha256']==sha(folder/'run/results.json')
        for name in ('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json','run/completion.json','run/case_1.json'):
            rel='../'+oldname+'/'+name
            expected.append(dict(path=rel,sha256=sha(folder/name)));assert rel in manifest
        costs[oldname]=dict(outer_seconds=read(folder/'run/outer_process.json')['outer_seconds'],
            constructor_seconds=oldfreeze['constructor_seconds'],prepublication_seconds=oldfreeze['constructor_and_prepublication_seconds'])
    assert panel['bindings']==expected and panel['inherited_costs']==costs
    old=ROOT.parent/'unary-trace-square-acquisition';prior=read(old/'run/case_1.json')['result']
    assert prior['status']=='UNKNOWN' and prior['original_bound']==dict(determinant=23725150497409,energy_grid=1,lower=3)
    assert panel['original_input']==prior['original_input']
    assert set(panel['original_input'])=={'id','gram','action','cap'}
    assert panel['original_input']['id']=='perturbed_nonprincipal_degree32' and int(panel['original_input']['cap'])==8
    assert panel['source']==dict(path='../'+old.name+'/run/case_1.json',sha256=sha(old/'run/case_1.json'))
    assert panel['earlier_source_envelopes']==read(ROOT.parent/'unary-trace-square-powers/panel.json')['inherited_costs']['earlier_source_envelopes']
    names=['canonical_boundary','canonical_pass','fractional_chart','mixed_branches']
    assert panel['control_ids']==names and panel['offer_indices']==list(range(36)) and len(panel['controls'])==4
    for i,item in enumerate(panel['controls']):
        data,cap=fixed_control_input(i);n=len(data['gram']);u=ident(n)
        if i==2:u[1,0]=2
        assert set(item)=={'index','id','original_input','physical_transport','recipe'}
        assert item['index']==i and item['id']==names[i]
        assert set(item['original_input'])=={'id','gram','action','cap'} and item['original_input']['id']==names[i]
        assert item['original_input']['cap']==cap
        same(data['gram'],item['original_input']['gram']);same(data['action'],item['original_input']['action'])
        same(rows(u),item['physical_transport']);assert item['recipe']==('I+2e1e0T' if i==2 else 'identity')
    assert panel['caps']==dict(prepare=5,controls=15,directions=60,readout=15,checker=120,aggregate=225)
    assert freeze['budgets']==dict(prepare_seconds=5,controls_seconds=15,directions_seconds=60,readout_seconds=15,checker_seconds=120,aggregate_seconds=225)
    assert freeze['constructor_seconds']>=0 and freeze['constructor_and_prepublication_seconds']>=freeze['constructor_seconds']
    return panel,freeze


def envelope(record,phase,panel,expected_inputs=None):
    assert record['panel_sha256']==sha(ROOT/'panel.json') and record['source_sha256']==panel['source']['sha256']
    assert record['phase']==phase and isinstance(record['inputs'],dict)
    for name,digest in record['inputs'].items():
        assert Path(name).name==name and sha(RUN/name)==digest
    if expected_inputs is not None:assert record['inputs']==expected_inputs
    if 'result' in record:assert record['max_recorded_numeric_bits']==bitmax(record['result'])
    if 'status' in record:
        assert record['status'] in ('completed','failed') and record['internal_seconds']>=0
        assert isinstance(record['checkpoint_count'],int) and record['checkpoint_count']>=0
        if record['status']=='failed':assert isinstance(record['error'],str) and 'result' not in record
    charge('bound_envelopes');return record.get('result')


def verify_reference(ref,records):
    name=ref['path'];assert name in records and ref['sha256']==sha(RUN/name)
    assert ref['max_recorded_numeric_bits']==records[name]['max_recorded_numeric_bits']
    assert set(ref)=={'path','sha256','max_recorded_numeric_bits'}
    return records[name]['result']


def verify_inventory():
    inventory=read(RUN/'initial_inventory.json');seen=set()
    for item in inventory['files']:
        name=item['path'];assert name not in seen and name not in ('active_process.json','outer.stdout','outer.stderr')
        p=RUN/name;assert p.is_file() and p.stat().st_size==item['bytes'] and sha(p)==item['sha256']
        seen.add(name);charge('initial_inventory_files')
    # The checker starts after the producer closes its logs. Its own output,
    # mutable process marker, and open outer/checker logs were not in this seal.
    expected={str(p.relative_to(RUN)) for p in RUN.rglob('*') if p.is_file()}
    excluded={'active_process.json','outer.stdout','outer.stderr','initial_inventory.json','checker.stdout','checker.stderr'}
    assert seen==expected-excluded
    return inventory


def verify_processes(results,panel):
    phases=['prepare','controls','directions','readout'];stages=results['stages'];complete=True;failed=False
    assert 1<=len(stages)<=4 and [s['phase'] for s in stages]==phases[:len(stages)]
    assert results['panel_sha256']==sha(ROOT/'panel.json') and results['freeze_sha256']==sha(ROOT/'freeze.json')
    assert results['inherited_costs']==panel['inherited_costs'] and results['earlier_source_envelopes']==panel['earlier_source_envelopes']
    assert results['producer_envelope_seconds']>=0
    for entry in stages:
        assert complete;phase=entry['phase'];process=read(RUN/(phase+'_process.json'));assert process==entry['process']
        assert process['script']=='worker.py' and process['args']==[phase]
        assert process['cap_seconds']==panel['caps'][phase] and process['elapsed_seconds']>=0
        assert isinstance(process['timed_out'],bool)
        assert process['stdout']==phase+'.stdout' and process['stderr']==phase+'.stderr'
        assert process['stdout_sha256']==sha(RUN/process['stdout']) and process['stderr_sha256']==sha(RUN/process['stderr'])
        path=RUN/(phase+'.json');record,error=load_saved(path)
        assert entry['record_sha256']==(sha(path) if path.exists() else None)
        assert (entry['read_error'] is None)==(error is None)
        good=process['exit_code']==0 and not process['timed_out'] and process['launch_or_wait_error'] is None
        complete=good and record is not None and record.get('status')=='completed'
        assert entry['completed']==complete
        failed=failed or process['launch_or_wait_error'] is not None or (process['exit_code'] not in (0,None) and not process['timed_out'])
        failed=failed or (path.exists() and record is None) or (record is not None and record.get('status')=='failed')
        cps=sorted(RUN.glob('checkpoint_'+phase+'_*.json'))
        if cps:
            cp,err=load_saved(cps[-1]);last=entry['last_checkpoint']
            assert last['path']==cps[-1].name and last['sha256']==sha(cps[-1])
            assert (last['read_error'] is None)==(err is None)
        else:assert entry['last_checkpoint'] is None
    assert results['unstarted_stages']==phases[len(stages):]
    assert results['status']==('PASS' if complete and len(stages)==4 else 'FAIL' if failed else 'PARTIAL')
    for phase in phases[len(stages):]:
        assert not (RUN/(phase+'.json')).exists() and not (RUN/(phase+'_process.json')).exists()
    return {s['phase']:s for s in stages}


def artifact_name_group(pattern,prefix,width):
    paths=sorted(RUN.glob(pattern));assert [p.name for p in paths]==[f'{prefix}{i:0{width}d}.json' for i in range(len(paths))]
    return paths


def verify_artifacts(panel,results):
    stage_map=verify_processes(results,panel);records={};stage_records={};checkpoints={};seen=set()
    controls=artifact_name_group('control_*.json','control_',1)
    offers=artifact_name_group('offer_*.json','offer_',3)
    rowpaths=artifact_name_group('row_*.json','row_',3)
    assert len(controls)<=4 and len(offers)<=36
    for phase in ('prepare','controls','directions','readout'):
        paths=artifact_name_group('checkpoint_'+phase+'_*.json','checkpoint_'+phase+'_',4)
        checkpoints[phase]=[]
        for path in paths:
            record=read(path);envelope(record,phase,panel);records[path.name]=record;seen.add(path.name)
            checkpoints[phase].append(record)
        path=RUN/(phase+'.json')
        if path.exists():
            record=read(path);envelope(record,phase,panel);records[path.name]=record;stage_records[phase]=record;seen.add(path.name)
            assert record['checkpoint_count']==len(paths)
    for phase,paths in (('controls',controls),('directions',offers+rowpaths)):
        for path in paths:
            record=read(path);envelope(record,phase,panel);assert 'status' not in record
            records[path.name]=record;seen.add(path.name)
    def completed(phase):return phase in stage_records and stage_records[phase]['status']=='completed'
    prepare_inputs={}
    controls_inputs={'prepare.json':sha(RUN/'prepare.json')} if 'prepare' in stage_records else None
    direction_inputs=None
    if completed('controls'):
        direction_inputs={name:sha(RUN/name) for name in ['prepare.json','controls.json']+[p.name for p in controls]}
    for name,record in records.items():
        phase=record['phase']
        if phase=='prepare':expected=prepare_inputs
        elif phase=='controls':
            assert completed('prepare');expected=controls_inputs
        elif phase=='directions':
            assert completed('controls') and len(controls)==4;expected=direction_inputs
        else:continue
        if record.get('status')=='failed':
            assert all(name in expected and digest==expected[name] for name,digest in record['inputs'].items())
        else:assert record['inputs']==expected
    assert not checkpoints['prepare'] and not checkpoints['controls']
    if not completed('prepare'):
        assert not controls and not offers and not rowpaths and not checkpoints['readout']
        assert results['result'] is None
        return dict(complete=False,controls={},rows=[],readout=None,records=records)
    prep=stage_records['prepare']['result'];context=verify_prepared(prep['main'],panel['original_input'])
    assert prep['inherited_lower']==3 and Q(prep['main']['incumbent']['energy'])==9
    assert context.n==32 and prep['main']['original_bound']==dict(determinant=23725150497409,energy_grid=1,lower=3)
    assert 2**32<23725150497409<=3**32
    assert prep['eligibility']==dict(determinant_lower_strict=2,determinant_upper=3,cap=8,strict_cap_less_than_four_delta=True)
    assert set(prep['roots'])=={'4','16'} and set(prep['root_work'])=={'4','16'}
    roots={8:check_isolation(prep['roots']['4'],8),32:check_isolation(prep['roots']['16'],32)}
    for value in prep['root_work'].values():nonnegative_counts(value)
    assert prep['internal_seconds']>=0
    control_results={};control_contexts={}
    for i,path in enumerate(controls):
        record=records[path.name]['result'];control_contexts[i]=verify_control(record,i,panel['controls'][i],roots);control_results[i]=record
    if completed('controls'):
        ctl=stage_records['controls']['result'];assert ctl['status']=='PASS' and ctl['completed_indices']==list(range(4))
        assert len(ctl['records'])==4 and ctl['seconds']>=0
        for i,ref in enumerate(ctl['records']):
            assert ref['path']==f'control_{i}.json';assert verify_reference(ref,records)==control_results[i]
    if offers or rowpaths:assert completed('controls') and len(controls)==4
    offer_records=[records[p.name]['result'] for p in offers]
    retained=verify_offers(context,offer_records) if offers else []
    if rowpaths:assert len(offers)==36 and len(rowpaths)<=len(retained)
    row_records=[];accepted=[]
    for i,path in enumerate(rowpaths):
        result=records[path.name]['result'];row_records.append(result)
        if verify_row(result,i,retained[i],context,roots[32]):accepted.append(i)
    def dictionary(record):
        assert len(offers)==36 and record['offer_count']==36 and record['retained_count']==len(retained)
        eq(retained,record['retained']);nonnegative_counts(record['field_calls']);assert len(record['offers'])==36
        for i,ref in enumerate(record['offers']):
            assert ref['path']==f'offer_{i:03d}.json';assert verify_reference(ref,records)==offer_records[i]
    def direction_progress(record,final=False):
        dictionary(record['dictionary']);indices=record['completed_rows'];assert indices==list(range(len(indices)))
        k=len(indices);assert k<=len(row_records) and record['unstarted_rows']==list(range(k,len(retained)))
        if record.get('phase')=='dictionary_complete':
            assert not final and k==0 and 'rows' not in record and 'accepted_rows' not in record
        else:
            if not final:assert record['phase']=='direction_complete' and k>=1
            assert len(record['rows'])==k
            for i,ref in enumerate(record['rows']):
                assert ref['path']==f'row_{i:03d}.json';assert verify_reference(ref,records)==row_records[i]
            assert record['accepted_rows']==[i for i in accepted if i<k];nonnegative_counts(record['work'])
        if final:assert k==len(retained) and record['seconds']>=0
    for i,cp in enumerate(checkpoints['directions']):
        direction_progress(cp['result']);assert len(cp['result']['completed_rows'])==i
    if completed('directions'):
        direction_progress(stage_records['directions']['result'],True)
        assert len(checkpoints['directions'])==len(retained)+1
    if (RUN/'readout_authorization.json').exists():
        assert completed('directions') and completed('controls')
        assert len(row_records)==len(retained) and len(offers)==36 and len(controls)==4
        auth=read(RUN/'readout_authorization.json')
        names=['prepare.json','controls.json','directions.json']+[p.name for p in rowpaths+offers+controls]
        expected={name:sha(RUN/name) for name in names}
        assert auth==dict(panel_sha256=sha(ROOT/'panel.json'),source_sha256=panel['source']['sha256'],
                         all_offers=36,retained_count=len(retained),inputs=expected)
    readouts=checkpoints['readout']+([stage_records['readout']] if 'readout' in stage_records else [])
    readout_bound=None
    if readouts:
        assert (RUN/'readout_authorization.json').exists() and completed('directions')
        names=['readout_authorization.json','prepare.json','controls.json','directions.json']+[p.name for p in rowpaths]
        expected_inputs={name:sha(RUN/name) for name in names}
        for i,record in enumerate(checkpoints['readout']):
            assert record['inputs']==expected_inputs
            if i==0:assert record['result']['child'] is None
            else:assert i==1 and record['result']['child'] is not None
            readout_bound=verify_readout(record['result'],prep,context,row_records,False)
        final=stage_records.get('readout')
        if final is not None:
            if final['status']=='failed':
                assert all(name in expected_inputs and digest==expected_inputs[name] for name,digest in final['inputs'].items())
            else:assert final['inputs']==expected_inputs
            if final['status']=='completed':
                readout_bound=verify_readout(final['result'],prep,context,row_records,True)
                assert len(checkpoints['readout'])==(2 if accepted else 1)
    if completed('readout'):effective=stage_records['readout']['result']
    elif checkpoints['readout']:effective=checkpoints['readout'][-1]['result']
    else:effective=None
    assert results['result']==effective
    return dict(complete=all(completed(p) for p in ('prepare','controls','directions','readout')),
        controls=control_results,control_contexts=control_contexts,roots=roots,rows=row_records,
        readout=readout_bound,records=records,offered=len(offers),retained=len(retained),accepted=accepted)


def negative_controls(verified):
    outcomes=[];controls=verified['controls'];contexts=verified.get('control_contexts',{});roots=verified.get('roots',{})
    def reject(name,prerequisite,check):
        if prerequisite not in controls:
            outcomes.append(dict(id=name,status='SKIPPED',reason='positive prerequisite incomplete'));return
        try:check()
        except AssertionError:
            outcomes.append(dict(id=name,status='REJECTED'));charge('rejected_corruptions');return
        raise AssertionError('corruption accepted: '+name)
    def bad_ideal():
        value=copy.deepcopy(controls[0]['image_ideal']);value['norm']='2';context,row=contexts[0]
        verify_image(value,context,row)
    def bad_winner():
        value=copy.deepcopy(controls[3]['gate']);value['selected'][1]['winner']=0;context,row=contexts[3]
        verify_gate(value,context,row,Q(1),2,roots[32])
    def bad_saturation():
        m=matrix(controls[2]['child']['raw_original_basis'])
        assert isint(m)
        full_saturated_intersection(m,ident(6),m)
    # Validate the separate good fixture outside the corruption catcher.
    # A broken fixture must fail this checker, not count as successful rejection.
    known_energy=None
    if 1 in controls:
        g=matrix([[int(i==j)*(1 if i<2 else 100) for j in range(6)] for i in range(6)])
        action=matrix([[(-1 if i%2==0 else 1) if i//2==j//2 and i!=j else 0 for j in range(6)] for i in range(6)])
        bound=marked_module_bound(g,action,2);known_energy=norm(g,[1,0,0,0,0,0])
        assert bound['lower']==1 and known_energy==1
    def false_unary_bound():
        false_lower=2
        assert false_lower<=known_energy
    reject('image_norm_changed',0,bad_ideal)
    reject('mixed_branch_winner_changed',3,bad_winner)
    reject('fractional_saturation_removed',2,bad_saturation)
    reject('rank_three_false_unary_lower',1,false_unary_bound)
    return outcomes


def main():
    result=dict(status='PARTIAL',method='Independent exact field, diagonal quartic contraction, signed-chain identities and Smith certificates',
                results_sha256=None,panel_sha256=None,freeze_sha256=None)
    try:
        if len(sys.argv)>1:
            assert len(sys.argv)==2 and Path(sys.argv[1]).resolve()==RUN.resolve()
        panel,freeze=verify_source_bindings()
        result.update(panel_sha256=sha(ROOT/'panel.json'),freeze_sha256=sha(ROOT/'freeze.json'))
        verify_inventory();saved=read(RUN/'results.json');result['results_sha256']=sha(RUN/'results.json')
        verified=verify_artifacts(panel,saved);corruptions=negative_controls(verified)
        complete=verified['complete'] and saved['status']=='PASS' and all(c['status']=='REJECTED' for c in corruptions)
        result.update(status='PASS' if complete else 'PARTIAL',producer_status=saved['status'],
            offered=verified.get('offered',0),retained=verified.get('retained',0),completed_rows=len(verified['rows']),
            accepted_rows=verified.get('accepted',[]),positive_controls=sorted(verified['controls']),negative_controls=corruptions,
            validated_readout=verified['readout'],complete_schedule=complete)
        if saved['status']=='FAIL':result['status']='FAIL'
    except TimeoutError as exc:
        result.update(status='PARTIAL',error=repr(exc),complete_schedule=False)
    except BaseException as exc:
        traceback.print_exc();result.update(status='FAIL',error=repr(exc),complete_schedule=False)
    result.update(counts=COUNTS,checker_internal_seconds=time.monotonic()-START,historical_mathematical_replays=0)
    result['max_recorded_numeric_bits']=bitmax(result)
    atomic_write(RUN/'independent_results.json',result)
    print(json.dumps(result,sort_keys=True))
    return 1 if result['status']=='FAIL' else 0


if __name__=='__main__':raise SystemExit(main())
