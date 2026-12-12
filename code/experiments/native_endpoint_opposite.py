"""One physical endpoint per conductor edge, exact sorted-word representatives.

Each remaining affine target is completed by the next field split. There is no
target-label table or opposite-child oracle in the selector. The separate audit
enumerates complete signed/orthant half-shells only on the small fixtures.
"""
from functools import lru_cache
from itertools import product
from math import isqrt
from native_loewner_targets import Span


def centered(a, p):
    return (a + p//2) % p - p//2


class Solver:
    def __init__(self, n, p, omega, signs, degree=1):
        self.n, self.p, self.omega, self.signs, self.degree = n,p,omega,tuple(signs),degree
        self.raw = [centered(pow(omega,i,p),p) for i in range(n)]
        assert pow(omega,n,p)==p-1
        self.calls = 0

    def digits(self, i, e):
        a = self.signs[i]
        return (range(-isqrt(e),isqrt(e)+1) if a==0
                else [a*v for v in range(isqrt(e)+1)])

    def key(self, ids, word):
        return sum(self.raw[i]*v for i,v in zip(ids,word))

    def feature(self, ids, word):
        # The native coordinate-zero probe vanishes throughout the odd child.
        u = word[ids.index(0)] if 0 in ids else 0
        z = self.key(ids,word)%self.p
        return [factor*pow(z,j,self.p)%self.p
                for factor in (1,u) for j in range(self.degree+1)]

    @lru_cache(None)
    def ordered(self, ids, e, direction):
        if not ids:
            return ((),) if e==0 else ()
        i=ids[-1]
        candidates = [prefix+(v,) for v in self.digits(i,e)
                      for prefix in self.ordered(ids[:-1],e-v*v,direction)]
        candidates.sort(key=lambda w:(direction*self.key(ids,w),w))
        basis=Span(self.p,2*(self.degree+1))
        return tuple(w for w in candidates if basis.add(self.feature(ids,w)))

    def pool(self, ids, e):
        return tuple(dict.fromkeys(self.ordered(ids,e,1)+self.ordered(ids,e,-1)))

    def split(self, ids): return ids[::2],ids[1::2]

    def merge(self,a,b):
        return tuple(v for pair in zip(a,b) for v in pair)

    def direct(self, ids, u, v, z=0):
        A,B=self.split(ids)
        right={self.key(B,b)%self.p:b for b in self.pool(B,v)}
        return [self.merge(a,right[y]) for a in self.pool(A,u)
                if (y:=(z-self.key(A,a))%self.p) in right]

    @lru_cache(None)
    def solve(self,ids,e,z):
        self.calls+=1
        if len(ids)==1:
            i=ids[0]
            return next(((a,) for a in self.digits(i,e)
                         if a*a==e and (self.raw[i]*a-z)%self.p==0),None)
        for u in range(e+1):
            ans=self.one_split(ids,u,e-u,z)
            if ans is not None:return ans
        return None

    def one_split(self,ids,u,v,z,anchor=None):
        A,B=self.split(ids)
        for side in (0,1):
            I,J,ei,ej=(A,B,u,v) if side==0 else (B,A,v,u)
            for a in self.pool(I,ei):
                if anchor is not None and (side,a)!=anchor:continue
                b=self.solve(J,ej,(z-self.key(I,a))%self.p)
                if b is not None:return self.merge(a,b) if side==0 else self.merge(b,a)
        return None

    @lru_cache(None)
    def exhaustive(self,ids,e):
        if not ids: return ((),) if e==0 else ()
        return tuple(pref+(v,) for v in self.digits(ids[-1],e)
                     for pref in self.exhaustive(ids[:-1],e-v*v))

    def audit_pool(self,ids,e):
        for direction in (1,-1):
            ws=sorted(self.exhaustive(ids,e),key=lambda w:(direction*self.key(ids,w),w))
            basis=Span(self.p,2*(self.degree+1))
            full=tuple(w for w in ws if basis.add(self.feature(ids,w)))
            assert full==self.ordered(ids,e,direction)

    def all_target(self,ids,u,v,z):
        A,B=self.split(ids)
        right={}
        for b in self.exhaustive(B,v):right.setdefault(self.key(B,b)%self.p,[]).append(b)
        return [self.merge(a,b) for a in self.exhaustive(A,u)
                for b in right.get((z-self.key(A,a))%self.p,())]


def demo(n,p,omega,signs,B, split=None,verbose=False):
    s=Solver(n,p,omega,signs)
    ids=tuple(range(n)); A,R=s.split(ids)
    for u in ([split] if split is not None else range(1,B)):
        v=B-u
        if not u or not v:continue
        if s.direct(ids,u,v):continue
        all_w=s.all_target(ids,u,v,0)
        if not all_w:continue
        # Locate an explicitly informative left endpoint. For left energy one,
        # U=a0 and x=+/-1 whenever U!=0, whereas on the right V=0. Hence
        # (z^2-1)*U vanishes on ALL left and right data, independently of cut.
        # In a fixed orthant only the one sign survives, giving degree one.
        if u!=1:continue
        for a in s.pool(A,u):
            if a[0]==0:continue
            w=s.one_split(ids,u,v,0,anchor=(0,a))
            if w is None:continue
            b=w[1::2]; z=s.key(A,a)%p
            assert all((s.key(R,bb)+z)%p for bb in s.pool(R,v))
            assert w in all_w
            if verbose:
                s.audit_pool(A,u);s.audit_pool(R,v)
                print('input',n,p,omega,'orthant',signs,'split',u,v,'residue',z,
                      'global_pools',len(s.pool(A,u)),len(s.pool(R,v)),
                      'direct_meets',0,'all_matching_words',len(all_w),'recovered',w,
                      'affine_solves',s.calls)
            return (u,v,w)
    return None


def find():
    fixtures=[(8,97,8,4),(8,113,35,5),(8,337,191,6),(8,17,3,3),(16,97,19,3)]
    for n,p,w,B in fixtures:
        signslist=[(1,)*n]+[tuple(1 if centered(pow(w,i*k,p),p)>0 else -1
                                    for i in range(n)) for k in range(1,2*n,2)]
        signslist += list(product((1,-1),repeat=n)) if n<=8 else []
        for signs in signslist:
            hit=demo(n,p,w,signs,B)
            if hit:
                demo(n,p,w,signs,B,verbose=True)
                exact=Solver(n,p,w,(0,)*n)
                ids=tuple(range(n))
                for e in range(1,B):
                    assert not any(exact.all_target(ids,u,e-u,0) for u in range(e+1))
                print('unrestricted lower shells independently empty through',B-1)
                if p in (337,97,113):
                    blind=Solver(n,p,w,signs)
                    joins=[len(blind.direct(ids,u,B-u)) for u in range(B+1)]
                    assert not any(joins)
                    cap=n*next(k*k for k in range(1,p+1) if (k+1)**n>p)
                    for energy in range(1,cap+1):
                        witness=blind.solve(ids,energy,0)
                        if witness is not None:
                            assert energy==B and sum(x*x for x in witness)==B
                            assert blind.key(ids,witness)%p==0
                            print('blind first hit',energy,witness,'calls',blind.calls,
                                  'direct meets at all winning splits',joins)
                            break
                    else:
                        raise AssertionError('fixture has no blind hit')
                break

if __name__=='__main__':
    find()
