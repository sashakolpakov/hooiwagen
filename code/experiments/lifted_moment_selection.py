"""Exact input-only integer carry moment search and independent enumerative audit.

Dependencies: Python 3 and python-flint. Candidate choices use only the digit
transfer, the carry/score bounds, rank cap, rational frame and physical checks.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb, isqrt
from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat


def centered(a, p):
    return (a + p//2) % p - p//2


def carry_range(coeff, weights, energy, score, p):
    ww = sum(w*w for w in weights)
    hh = sum(h*h for h in coeff)
    wh = sum(h*w for h,w in zip(coeff,weights))
    square = (energy*ww-score**2)*(hh*ww-wh**2)
    if square < 0: return range(0)
    radius = isqrt(square)
    denom = p*ww
    absolute = energy*max(map(abs,coeff))//p
    lo = max(-absolute, -((radius-wh*score)//denom))
    hi = min(absolute, (radius+wh*score)//denom)
    return range(lo,hi+1)


class LiftMoments:
    def __init__(self, n, p, omega, bound, cap, weights):
        self.n, self.p, self.omega, self.cap, self.weights = n,p,omega,cap,tuple(weights)
        self.coeff = tuple(centered(pow(omega,i,p),p) for i in range(n))
        self.radius = isqrt(bound)
        self.bits = (2*self.radius).bit_length()
        self.width = 1+n*self.bits
        self.order = order = 2*(cap+2)
        self.suffix = [sum(w*w for w in weights[i:]) for i in range(n+1)]
        self.transitions = 0
        @lru_cache(None)
        def shift(v):
            return fmpz_mat([[comb(i,j)*v**(i-j) if j<=i else 0 for j in range(order+1)] for i in range(order+1)])
        self.shift=shift
        zero=fmpz_mat(order+1,1)
        one=fmpz_mat(order+1,1); one[0,0]=1
        @lru_cache(None)
        def recur(i,e,t,feature):
            if t*t>e*self.suffix[i]: return zero
            if i==n: return one if e==0 and t==0 else zero
            site,bit=divmod(feature-1,self.bits)
            output=zero
            for value in range(-isqrt(e),isqrt(e)+1):
                cost=e-value*value
                score=t-weights[i]*value
                if score*score>cost*self.suffix[i+1]: continue
                if feature and site==i and not ((value+self.radius)>>bit)&1: continue
                suffix=recur(i+1,cost,score,feature if site>i else 0)
                output=output+shift(self.coeff[i]*value)*suffix
                self.transitions+=1
            return output
        self.recur=recur

    def raw(self,e,t):
        return fmpz_mat([[self.recur(0,e,t,f)[j,0] for f in range(self.width)] for j in range(self.order+1)])

    def carry_moments(self, raw, j):
        translated=self.shift(-self.p*j)*raw
        return [[int(translated[k,f]) for f in range(self.width)] for k in range(0,self.order+1,2)]

    def features(self,w):
        return [1]+[((a+self.radius)>>b)&1 for a in w for b in range(self.bits)]

    def verify(self, bits, e,t,j):
        if bits[0]!=1 or any(b not in (0,1) for b in bits): return None
        w=tuple(sum(int(bits[1+self.bits*i+k])<<k for k in range(self.bits))-self.radius for i in range(self.n))
        if any(abs(x)>self.radius for x in w): return None
        if sum(x*x for x in w)!=e or sum(x*y for x,y in zip(w,self.weights))!=t: return None
        if sum(x*h for x,h in zip(w,self.coeff))!=j*self.p: return None
        assert sum(x*pow(self.omega,i,self.p) for i,x in enumerate(w))%self.p==0
        return w


def projective_zero(positive,cap):
    """Use the unique projective frame compatible with the first q+2 points.

    Returns the fitted rank, an optional rational normalized direction and
    optional positive tap ratios. Zeros, arbitrary finite fits and failures are
    permissible. Correctness as a selector is established by physical replay.
    """
    dim=len(positive[0])
    maxq=min(cap,dim,len(positive)-2)
    filterprime=65537
    screen=nmod_mat(maxq+1,dim,[x%filterprime for v in positive[:maxq+1] for x in v],filterprime)
    if screen.rank()==maxq+1: return None,None,()
    echelon,r=fmpq_mat(positive[:maxq+1]).transpose().rref()
    basic=[next(j for j in range(maxq+1) if echelon[i,j]) for i in range(r)]
    q=next((j for j in range(maxq+1) if j not in basic),None)
    if q is None or q==0: return None,None,()
    B=fmpq_mat(positive[:q]).transpose()
    echelon,r=B.transpose().rref()
    rows=[next(j for j in range(dim) if echelon[i,j]) for i in range(r)]
    sample=fmpq_mat(positive[:q+2]).transpose()
    coords=fmpq_mat([[sample[i,j] for j in range(q)] for i in rows]).solve(
        fmpq_mat([[sample[i,j] for j in range(q+2)] for i in rows]))
    if B*coords!=sample: return q,None,()
    prop=fmpq_mat([[coords[i,j+1] for j in range(q)] for i in range(q)])
    if not prop.det(): return q,None,()
    alpha=[coords[i,q] for i in range(q)]
    beta=prop.solve(fmpq_mat([[coords[i,q+1]] for i in range(q)]))
    if not all(alpha) or not all(beta[i,0] for i in range(q)): return q,None,()
    multipliers=[beta[i,0]/alpha[i] for i in range(q)]
    op=fmpq_mat([[prop[i,j]*multipliers[j] for j in range(q)] for i in range(q)])
    origin=B*op.solve(fmpq_mat([[int(i==0)] for i in range(q)]))
    if origin[0,0]==0: return q,None,()
    ray=tuple(origin[i,0]/origin[0,0] for i in range(dim))
    # Under the shared positive rational dilate model, every eigenvalue ratio is
    # positive rational. The common eigenvalue scale can be signed.
    roots=op.charpoly().roots()
    taps=()
    if len(roots)==q and all(mult==1 for _,mult in roots):
        ref=roots[0][0]
        if ref and all(x/ref>0 for x,_ in roots):
            taps=tuple(sorted(x/ref for x,_ in roots))
    return q,ray,taps


def candidate(transfer,m,e,t,j,qcap):
    total=m[0]
    if total[0]==1:
        return transfer.verify(total,e,t,j),None,None,()
    q,ray,taps=projective_zero(m[1:],qcap)
    if ray is None: return None,q,None,()
    bits=[x-(total[0]-1)*v for x,v in zip(total,ray)]
    return transfer.verify(bits,e,t,j),q,ray,taps


def reference(n,e):
    if not n:
        if not e: yield ()
        return
    for k in range(-isqrt(e),isqrt(e)+1):
        for rest in reference(n-1,e-k*k): yield (k,)+rest


def replay(n,p,omega,bound,cap):
    assert pow(omega,n,p)==p-1 and n&(n-1)==0
    if bound is None:
        side=1
        while (side+1)**n<=p: side+=1
        bound=n*side*side
    weights=tuple(range(1,n+1))
    tr=LiftMoments(n,p,omega,bound,cap,weights)
    proposals={}; hit={}; score_count=0; carries=0
    for e in range(1,bound+1):
        lim=isqrt(e*tr.suffix[0])
        for t in range(-lim,lim+1):
            raw=tr.raw(e,t)
            if not raw[0,0]: continue
            score_count+=1
            for j in carry_range(tr.coeff,weights,e,t,p):
                m=tr.carry_moments(raw,j)
                w,q,r,taps=candidate(tr,m,e,t,j,cap); carries+=1
                proposals[e,t,j]=(q,r,taps)
                if w is not None: hit[e,t,j]=w
        if any(a==e for a,b,c in hit): break
    last=e
    # Only now enumerate words and measure the acquired first-shell ranks.
    first=None; singleton=0; exact_dps=0; shape=Counter(); matches=Counter()
    factors=Counter(); recovered=Counter(); true_scores=set(); examples=[]
    for e in range(1,last+1):
        by_score=defaultdict(list); native=defaultdict(set)
        for w in reference(n,e):
            t=sum(a*b for a,b in zip(w,weights))
            v=sum(a*b for a,b in zip(w,tr.coeff))
            by_score[t].append((v,w))
            if v%p==0: native[t,v//p].add(w)
        assert all(w in native[t,j] for (ee,t,j),w in hit.items() if ee==e)
        if not native or first is not None: continue
        first=e
        for (t,j),ws in sorted(native.items()):
            if len(ws)!=1: continue
            singleton+=1; true_scores.add(t); w=next(iter(ws))
            pop=by_score[t]; m=tr.carry_moments(tr.raw(e,t),j)
            direct=[[0]*tr.width for _ in m]
            for raw,word in pop:
                key=(raw-p*j)**2
                bits=tr.features(word)
                for k in range(len(m)):
                    val=key**k
                    for i,feature in enumerate(bits):
                        if feature: direct[k][i]+=val
            assert m==direct; exact_dps+=1
            q,ray,taps=proposals[e,t,j]
            if ray is not None: shape[q]+=1
            if taps: factors[q]+=1
            truth=tuple(fmpq(a-b,len(pop)-1) for a,b in zip(m[0],tr.features(w))) if len(pop)>1 else None
            if ray is not None and ray==truth: matches[q]+=1
            if hit.get((e,t,j))==w: recovered[q]+=1
            if len(examples)<2 or (ray is not None and len(examples)<4):
                examples.append((t,j,len(pop),q,ray==truth,bool(taps),bool(hit.get((e,t,j)))))
    print(dict(n=n,p=p,omega=omega,input_bound=bound,rank_cap=cap,mu_reference=first,score_queries=score_count,
               carry_queries=carries,transitions=tr.transitions,singleton_carry_slices=singleton,singleton_score_ids=len(true_scores),
               exact_digit_tables=exact_dps,frame_ranks=dict(shape),positive_rational_spectrum=dict(factors),
               correct_origin_ranks=dict(matches),recovered=dict(recovered),examples=examples),flush=True)
    return first, singleton, sum(recovered.values())


if __name__=='__main__':
    small = replay(4,73,10,None,8)
    larger = replay(16,97,28,3,5)
    assert small == (9,8,8) and larger == (3,42,0)
