"""Independent single-power verifier; no producer/historical imports.

Copied exact utilities are used only on new artifacts. The final power
uses direct O(S) monomial contraction, not the invariant recurrence.
"""
from fractions import Fraction as Q
from math import gcd,lcm,isqrt,comb
from itertools import product
from pathlib import Path
import copy,hashlib,json,os,sys,tempfile,time,traceback
from flint import fmpq,fmpq_mat,fmpz_mat
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent
START=time.monotonic();COUNTS={};CACHE={}
def charge(k,n=1): COUNTS[k]=COUNTS.get(k,0)+n


def guard():
    if time.monotonic()-START>57: raise TimeoutError('independent soft deadline')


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

S=256
OBSERVED_BITS=0

def observe(*values):
    global OBSERVED_BITS
    OBSERVED_BITS=max([OBSERVED_BITS]+[bitmax(x) for x in values])

def xy_contraction(f,h,b,s=S):
    """Expand b^s v^s(u-t*v)^s and contract its s+1 monomials."""
    alpha=h[0][0];t=f.divide(h[1][0],alpha)
    beta=f.sub(h[1][1],f.mul(h[0][1],t))
    ratio=f.divide(f.mul(f.mul(t,f.conjugate(t)),alpha),beta)
    base=f.divide(f.mul(b,f.conjugate(b)),f.mul(alpha,beta))
    factor=field_power(f,base,s)
    numerator=1;denominator=comb(2*s,s);ratio_power=f.one;total=f.zero
    observe(alpha,t,beta,ratio,base,factor,denominator)
    for k in range(s+1):
        if k%8==0:guard()
        coefficient=Q(numerator*numerator,denominator)
        term=f.scale(ratio_power,coefficient)
        total=f.add(total,term)
        observe(coefficient,ratio_power,term,total)
        charge('xy_monomial_terms')
        if k<s:
            assert numerator*(s-k)%(k+1)==0
            assert denominator*(s-k)%(s+k+1)==0
            numerator=numerator*(s-k)//(k+1)
            denominator=denominator*(s-k)//(s+k+1)
            ratio_power=f.mul(ratio_power,ratio)
            charge('binomial_updates',2);charge('ratio_power_updates')
            observe(numerator,denominator,ratio_power)
    assert numerator==denominator==1
    answer=f.mul(factor,total);observe(answer)
    assert answer==f.conjugate(answer)
    return answer

def gershgorin_integer_support(g):
    n=g.nrows();assert g==g.transpose()
    gaps=[rat(g[i,i])-sum(abs(rat(g[i,j])) for j in range(n) if i!=j) for i in range(n)]
    diagonal=min(rat(g[i,i]) for i in range(n));gap=min(gaps)
    bound=min(diagonal,2*gap) if gap>0 else Q(0)
    radii=[rat(g[i,i])-gaps[i] for i in range(n)]
    return dict(row_radii=radii,gap=gap,least_diagonal=diagonal,lower=bound)

def hash_string(s):
    assert isinstance(s,str) and len(s)==64 and set(s)<=set('0123456789abcdef')

def check_kernel(r,d,h,abc,jn,cap,kind):
    f=Cyclo(d);assert r['field_degree']==d and r['power']==S and r['kind']==kind
    eq(h,r['hermitian']);eq(abc,r['coefficients']);eq(Q(jn),r['ideal_norm']);assert r['cap']==cap
    alpha=h[0][0];t=f.divide(h[1][0],alpha)
    beta=f.sub(h[1][1],f.mul(h[0][1],t));det=f.mul(alpha,beta)
    aa,bb,cc=abc
    detq=f.sub(f.mul(aa,cc),f.scale(f.mul(bb,bb),Q(1,4)))
    eq(det,r['metric_determinant']);eq(detq,r['quadratic_determinant'])
    delta=f.divide(f.mul(detq,f.conjugate(detq)),f.mul(det,det))
    if kind=='xy':
        assert aa==cc==f.zero and bb!=f.zero
        ratio=f.divide(f.mul(f.mul(t,f.conjugate(t)),alpha),beta)
        base=f.divide(f.mul(bb,f.conjugate(bb)),det)
        kappa=f.mul(base,f.add(f.scale(f.one,Q(1,2)),ratio))
        value=xy_contraction(f,h,bb)
    else:
        assert kind=='pure' and d==2 and h==[[f.one,f.zero],[f.zero,f.one]]
        assert abc==(f.scale(f.one,2),f.zero,f.zero)
        kappa=f.scale(f.one,4);value=f.scale(f.one,4**S)
        charge('pure_monomial_terms')
    eq(kappa,r['kappa']);eq(delta,r['delta']);eq(value,r['T_final'])
    nt=f.real_norm(value);ip=Q(jn)**S;cp=cap**(d*S);score=nt*cp/ip
    eq(nt,r['norm_T']);eq(ip,r['ideal_power']);eq(Q(cp),r['cap_power'])
    assert r['cap_exponent']==d*S;eq(score,r['score']);assert r['accepted']==(score<1)
    hash_string(r['transcript_sha256'])
    counters=r['arithmetic']['explicit_calls']
    assert counters['recurrence_update']==S-1 and counters['real_field_norm']==1 and counters['rational_power']==2
    assert all(isinstance(v,int) and v>=0 for v in counters.values())
    # Transcript/counters are producer instrumentation. The final field
    # value is proved independently above, without replaying that transcript.
    payload={k:v for k,v in r.items() if k not in ('arithmetic','transcript_sha256','seconds')}
    assert r['arithmetic']['max_observed_rational_bits']>=bitmax(payload) and r['seconds']>=0
    observe(value,nt,ip,cp,score);charge('kernel_certificates')
    return score

def check_axes(r,f):
    assert r==dict(kind='linear_with_infinity',slopes=[None,enc(f.zero)],square_trace=[])
    return [None,f.zero]

def check_controls(r):
    assert r['status']=='PASS';f=Cyclo(2);o=f.one;z=f.zero;h=[[o,z],[z,o]]
    pure=check_kernel(r['pure'],2,h,(f.scale(o,2),z,z),4,1,'pure')
    xy=check_kernel(r['xy'],2,h,(z,f.scale(o,2),z),4,1,'xy')
    assert pure==1 and xy==Q(1,comb(2*S,S))
    m=matrix(rows(2*ident(4))+[[0]*4 for _ in range(4)])
    same(r['fractional']['line'],rows(m));b,p=check_saturation(r['fractional']['saturation'],m)
    assert p==ident(4)/fmpq(2) and b==matrix(rows(ident(4))+[[0]*4 for _ in range(4)])
    check_axes(r['symbolic_axes'],f);assert r['seconds']>=0
    return dict(controls=3,power=S,strict_boundary_rejected=True,complete_symbolic_axes=True)

def check_result(r,data,prior,kernel_ref,kernel,complete=True):
    guard();assert r['original_input']==data and r['row_index']==2
    assert r['source_row_sha256']==dh(prior['candidates'][2])
    g=matrix(data['gram']);j=matrix(data['action']);t=matrix(prior['chart']['matrix']);f=Cyclo(4)
    assert g.nrows()==8 and int(data['cap'])==6
    lower=prior['lower'];best,word=checked_word(data,prior['incumbent'])
    def accept(v):
        nonlocal best,word
        assert len(v)==8 and any(v) and all(Q(x).denominator==1 for x in v)
        q=norm(g,v);assert q>0
        if q<best:best=q;word=list(map(int,v))
    def partial():
        q,w=checked_word(data,r['incumbent'])
        return dict(complete=False,validated_lower_bound=prior['lower'],validated_upper_bound=str(q))
    if 'kernel' not in r:assert not complete;return partial()
    assert r['kernel']==kernel_ref and r['kernel_max_recorded_bits']==bitmax(kernel)
    score=Q(kernel['score']);assert r['score_below_theorem_bound']==(score<Q(85,99))
    if 'acquisition_status' not in r:assert not complete;return partial()
    if not kernel['accepted']:
        assert r['acquisition_status']=='power_declined' and not r['children']
    else:
        assert score<1 and r['acquisition_status']=='certified_axis_cover'
        slopes=check_axes(r['readout'],f);checked=[]
        for ch,beta in zip(r['children'],slopes):
            b,gg,bound=check_child(ch,beta,t,g,j,f);support=gershgorin_integer_support(gg)
            eq(support,ch['support_bound']);lo=max(Q(bound['lower']),support['lower']);assert Q(ch['lower'])==lo
            checked.append((b,gg,lo));accept(ch['word'])
        if len(checked)<2:assert not complete;return partial()
        assert len(r['children'])==2
        if 'paired_map' not in r:assert not complete;return partial()
        b0,g0,lo0=checked[0];b1,g1,lo1=checked[1];iso=matrix(r['paired_map'])
        assert isint(iso) and abs(rat(iso.det()))==1 and b1*iso==j*b0 and iso.transpose()*g1*iso==g0
        content=prior['original_bound']['energy_grid'];limit=(6//content+1)*content
        lower=max(lower,min(limit,lo0,lo1));needed=lower<best
        if 'child_search' in r:
            assert needed;sr=r['child_search']
            assert sr['cap']==6 and sr['seconds_limit']==5 and sr['node_limit']==100000 and not sr['identity_basis']
            assert sr['lll']['soft_seconds']==2
            sl,sb,sw=check_search(sr,g0);accept([int(x) for x in column(b0*matrix([[x] for x in sw]),0)])
            lower=max(lower,min(limit,sl))
            if sr['improvements']:
                last=sr['improvements'][-1];v=[int(x) for x in column(b0*matrix([[x] for x in last['word']]),0)]
                assert r['active_child_improvement']==dict(search=last,original_word=v)
        elif needed and not complete:return partial()
        else:assert not needed
    assert Q(r['lower'])==lower and lower<=best;eq(dict(word=word,energy=best),r['incumbent'])
    if complete:
        assert r['phase']=='complete' and r['status']==('EXACT' if lower==best else 'UNKNOWN')
        if lower==best:eq(best,r['minimum'])
        else:assert 'minimum' not in r
    assert r['max_recorded_numeric_bits']==bitmax(r)
    return dict(complete=complete,status=r['status'],lower=str(lower),upper=str(best),children=len(r['children']))

RUN=ROOT/'run'
OLD=ROOT.parent/'unary-trace-square-acquisition'
POW=ROOT.parent/'unary-trace-square-powers'

def verify_bindings():
    panel=read(ROOT/'panel.json');seal=read(ROOT/'freeze.json');aggregate=read(RUN/'results.json')
    frozen=file_refs(ROOT,seal['files']);inventory=file_refs(RUN,read(RUN/'initial_inventory.json')['files'])
    assert panel['row_index']==2 and panel['power']==S and panel['controls']==3
    expected_bindings=[];costs={}
    for p in (OLD,POW):
        for name in ('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json','run/completion.json'):
            expected_bindings.append(dict(path='../'+p.name+'/'+name,sha256=sha(p/name)))
        ind=read(p/'run/independent_results.json');agg=read(p/'run/results.json');outer=read(p/'run/outer_process.json')
        assert all(x['status']=='PASS' for x in (ind,agg,outer,read(p/'run/completion.json')))
        assert ind['results_sha256']==sha(p/'run/results.json')
        assert ind['freeze_sha256']==agg['freeze_sha256']==sha(p/'freeze.json')
        assert ind['panel_sha256']==agg['panel_sha256']==sha(p/'panel.json')
        assert read(p/'run/completion.json')['outer_process_sha256']==sha(p/'run/outer_process.json')
        se=read(p/'freeze.json')
        costs[p.name]=dict(outer_seconds=outer['outer_seconds'],constructor_seconds=se['constructor_seconds'],
                           prepublication_seconds=se['constructor_and_prepublication_seconds'])
    assert panel['bindings']==expected_bindings and panel['inherited_costs']==costs
    assert panel['earlier_source_envelopes']==read(POW/'panel.json')['inherited_costs']['earlier_source_envelopes']
    sources=dict(acquisition_case=dict(path='../unary-trace-square-acquisition/run/case_0.json',sha256=sha(OLD/'run/case_0.json')),
                 power_row=dict(path='../unary-trace-square-powers/run/power_row_0_002.json',sha256=sha(POW/'run/power_row_0_002.json')))
    assert panel['sources']==sources
    assert read(OLD/'run/results.json')['cases'][0]['sha256']==sources['acquisition_case']['sha256']
    assert read(POW/'run/results.json')['cases'][0]['sha256']==sha(POW/'run/case_0.json')
    assert read(POW/'run/case_0.json')['power']['sha256']==sha(POW/'run/power_case_0.json')
    assert read(POW/'run/power_case_0.json')['result']['power_rows'][2]['sha256']==sources['power_row']['sha256']
    prior=read(OLD/'run/case_0.json')['result'];saved=read(POW/'run/power_row_0_002.json')['result']
    data=panel['original_input'];assert data==prior['original_input']==read(OLD/'panel.json')['cases'][0]
    assert prior['status']=='UNKNOWN' and prior['lower']==6 and Q(prior['incumbent']['energy'])==7
    assert saved['source_row_index']==2 and saved['source_row_sha256']==dh(prior['candidates'][2])
    checked_word(data,prior['incumbent'])
    f=Cyclo(4);a,b=[f.parse(x) for x in prior['candidates'][2]['coefficients']]
    assert a==f.zero and b!=f.zero
    g=matrix(data['gram']);j=matrix(data['action']);t=matrix(prior['chart']['matrix'])
    assert g.nrows()==8 and isint(g) and isint(j) and g==g.transpose();ldlt(g)
    assert power(j,8)==-ident(8) and j.transpose()*g*j==g and t.det()!=0
    h=[[f.parse(x) for x in rr] for rr in prior['hermitian']]
    assert f.gram(h)==t.transpose()*g*t and int(data['cap'])==6
    assert aggregate['panel_sha256']==sha(ROOT/'panel.json') and aggregate['freeze_sha256']==sha(ROOT/'freeze.json')
    assert aggregate['inherited_costs']==costs
    proc=aggregate['producer_process'];assert proc==read(RUN/'producer_process.json')
    assert proc['script']=='worker.py' and proc['cap_seconds']==30 and proc['elapsed_seconds']>=0
    for k in ('stdout','stderr'):assert proc[k]==f'producer.{k}' and sha(RUN/proc[k])==proc[k+'_sha256']
    return panel,prior,saved,aggregate,dict(frozen_files_checked=frozen,inventory_files_checked=inventory)

def envelope_binding(rec,panel,source=True):
    assert rec['panel_sha256']==sha(ROOT/'panel.json')
    if source:assert rec['source_sha256']=={k:v['sha256'] for k,v in panel['sources'].items()}

def verify_outputs(panel,prior,saved,aggregate):
    errors=[];controls=None;kernel=None;kernel_ref=None
    control_envelope,error=load_saved(RUN/'controls.json')
    if control_envelope is not None:
        envelope_binding(control_envelope,panel,False);controls=check_controls(control_envelope['result'])
    else:errors.append(dict(path='controls.json',error=error))
    kernel_envelope,error=load_saved(RUN/'kernel.json')
    if kernel_envelope is not None:
        envelope_binding(kernel_envelope,panel);kernel=kernel_envelope['result']
        f=Cyclo(4);h=[[f.parse(x) for x in rr] for rr in prior['hermitian']]
        a,b=[f.parse(x) for x in prior['candidates'][2]['coefficients']]
        score=check_kernel(kernel,4,h,(a,b,f.zero),Q(prior['candidates'][2]['value_ideal']['norm']),6,'xy')
        assert kernel['kappa']==saved['kappa']==prior['candidates'][2]['kappa'] and kernel['delta']==saved['delta']
        kernel_ref=dict(path='kernel.json',sha256=sha(RUN/'kernel.json'))
        assert score<Q(85,99)
    else:errors.append(dict(path='kernel.json',error=error))
    producer,error=load_saved(RUN/'producer.json')
    if (RUN/'producer.json').exists():assert aggregate['producer_sha256']==sha(RUN/'producer.json')
    else:assert aggregate['producer_sha256'] is None
    cps=[];last_progress=0;progress_digest=None
    for index,path in enumerate(sorted(RUN.glob('checkpoint_*.json'))):
        assert path.name==f'checkpoint_{index:04d}.json';cp=read(path);envelope_binding(cp,panel)
        r=cp['result'];assert r['original_input']==panel['original_input'] and r['row_index']==2
        assert r['source_row_sha256']==dh(prior['candidates'][2]);checked_word(panel['original_input'],r['incumbent'])
        if 'kernel_progress' in r:
            kp=r['kernel_progress'];power_done=kp['completed_power']
            assert power_done in range(32,S+1,32) and power_done>=last_progress
            hash_string(kp['transcript_sha256'])
            assert kp['arithmetic']['explicit_calls']['recurrence_update']==power_done-1
            if r['phase']=='power_progress':assert power_done==last_progress+32
            last_progress=power_done;progress_digest=kp['transcript_sha256']
        if 'kernel' in r:assert r['kernel']==kernel_ref
        cps.append(cp)
    if kernel is not None and last_progress==S:assert progress_digest==kernel['transcript_sha256']
    if producer is not None:
        envelope_binding(producer,panel)
        if producer['status']=='completed':assert producer['checkpoint_count']==len(cps)
        else:assert producer['checkpoint_count']>=len(cps)
        if producer.get('kernel') is not None:assert producer['kernel']==kernel_ref
        if producer.get('controls') is not None:
            assert producer['controls']==dict(path='controls.json',sha256=sha(RUN/'controls.json'))
    complete=producer is not None and producer.get('status')=='completed' and process_good(aggregate['producer_process'])
    if producer is not None and producer.get('status')=='completed':
        assert aggregate['result']==producer['result'] and aggregate['last_checkpoint'] is None
        report=check_result(producer['result'],panel['original_input'],prior,kernel_ref,kernel,True)
        if not complete:report['complete']=False
    elif cps:
        selected=cps[-1]['result'];path=RUN/f'checkpoint_{len(cps)-1:04d}.json'
        assert aggregate['result']==selected and aggregate['last_checkpoint']==dict(path=path.name,sha256=sha(path))
        report=check_result(selected,panel['original_input'],prior,kernel_ref,kernel,False)
    else:
        assert aggregate['result'] is None and aggregate['last_checkpoint'] is None
        report=dict(complete=False,validated_lower_bound=prior['lower'],validated_upper_bound=prior['incumbent']['energy'])
    if aggregate['status']=='PASS':assert complete
    report['checkpoints']=len(cps)
    return report,controls,control_envelope,kernel_envelope,errors

def corruptions(control_envelope,aggregate):
    if control_envelope is None:return []
    r=control_envelope['result'];f=Cyclo(2);o=f.one;z=f.zero;h=[[o,z],[z,o]];rejected=[]
    def expect(name,fn):
        try:fn()
        except AssertionError:rejected.append(name)
        else:raise AssertionError('corruption accepted: '+name)
    bad=copy.deepcopy(r['xy']);bad['T_final'][0]=str(Q(bad['T_final'][0])+1)
    expect('altered_final_power',lambda:check_kernel(bad,2,h,(z,f.scale(o,2),z),4,1,'xy'))
    bad=copy.deepcopy(r['pure']);bad['ideal_power']='4'
    expect('wrong_nonunit_ideal_power',lambda:check_kernel(bad,2,h,(f.scale(o,2),z,z),4,1,'pure'))
    main=aggregate.get('result')
    if main is not None and 'readout' in main:
        bad=copy.deepcopy(main['readout']);f=Cyclo(4)
    else:bad=copy.deepcopy(r['symbolic_axes'])
    assert len(bad['slopes'])==2;bad['slopes'].pop()
    expect('omitted_axis',lambda:check_axes(bad,f))
    return rejected

def main():
    report=dict(status='PARTIAL');code=0
    try:
        panel,prior,saved,aggregate,bindings=verify_bindings()
        report.update(bindings,panel_sha256=sha(ROOT/'panel.json'),freeze_sha256=sha(ROOT/'freeze.json'),results_sha256=sha(RUN/'results.json'))
        result,controls,ce,ke,errors=verify_outputs(panel,prior,saved,aggregate)
        report.update(result=result,controls=controls,artifact_errors=errors,inherited_costs=panel['inherited_costs'])
        baseline=dict(COUNTS);baseline_bits=OBSERVED_BITS
        report['corruptions']=corruptions(ce,aggregate)
        report['counts_before_corruptions']=baseline;report['counts_including_corruptions']=dict(COUNTS)
        report['observed_contraction_bits_before_corruptions']=baseline_bits
        report['observed_contraction_bits_including_corruptions']=OBSERVED_BITS
        passed=aggregate['status']=='PASS' and result['complete'] and controls is not None and ke is not None and not errors
        if passed:
            assert len(report['corruptions'])==3
            assert baseline['xy_monomial_terms']==2*(S+1) and baseline['pure_monomial_terms']==1
            assert baseline['kernel_certificates']==3
        report['status']='PASS' if passed else 'PARTIAL'
        report['producer_transcript_scope']='Hashes/counter shapes and progress bindings checked; no recurrence replay. Exact final values use independent contraction.'
        report['height_scope']='Independent observed contraction operand/result positions only; native matrix/normal-form intermediates are not bounded here.'
    except TimeoutError as exc:report.update(status='PARTIAL',reason=repr(exc),counts=dict(COUNTS))
    except BaseException as exc:
        report.update(status='FAIL',error=repr(exc),traceback=traceback.format_exc(),counts=dict(COUNTS));code=1
    if report['status']=='PARTIAL':
        try:
            panel=read(ROOT/'panel.json');data=panel['original_input'];prior=read(ROOT/panel['sources']['acquisition_case']['path'])['result']
            best,_=checked_word(data,prior['incumbent'])
            for path in sorted(RUN.glob('checkpoint_*.json')):
                cp=read(path);envelope_binding(cp,panel);r=cp['result'];assert r['original_input']==data
                q,_=checked_word(data,r['incumbent']);best=min(best,q)
            report['partial_original_word_bound']=dict(validated_upper_bound=str(best),inherited_lower_bound=prior['lower'])
        except BaseException as exc:report['partial_word_binding_error']=repr(exc)
    report['seconds']=time.monotonic()-START
    atomic_write(RUN/'independent_results.json',report)
    return code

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


if __name__=='__main__':raise SystemExit(main())
