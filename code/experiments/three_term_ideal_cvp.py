"""Exact CVP and SVP checks for (9+X+X^L) in Z[X]/(X^(L²)+1).

Standard Python. The graph oracle enumerates independent subsets of a planar
triangular grid. An independent translated rational LDL search visits the
full integer lattice in the original coefficient metric.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, prod

M = 9
D = M*M+2
NEIGHBORS = {(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)}


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(a,x):
    return [dot(row,x) for row in a]


def norm(x):
    return dot(x,x)


def multiply(L,z,h=None):
    n = L*L
    if h is None:
        h=L
    y = [M*t for t in z]
    for i,t in enumerate(z):
        for j in (i+1,i+h):
            y[j%n] += t if j<n else -t
    return tuple(y)


def ldl(H):
    """H=U^t diag(d) U for a unit upper triangular U."""
    n = len(H)
    U = [[F(i==j) for j in range(n)] for i in range(n)]
    d = []
    for i in range(n):
        v = F(H[i][i])-sum(d[k]*U[k][i]**2 for k in range(i))
        assert v>0
        d.append(v)
        for j in range(i+1,n):
            U[i][j] = (H[i][j]-sum(d[k]*U[k][i]*U[k][j] for k in range(i)))/v
    return U,d


def solve(U,d,rhs):
    n=len(d)
    z = list(rhs)
    for i in range(n):
        z[i] -= sum(U[j][i]*z[j] for j in range(i))
    z = [v/a for v,a in zip(z,d)]
    for i in reversed(range(n)):
        z[i] -= sum(U[i][j]*z[j] for j in range(i+1,n))
    return z


class Ideal:
    def __init__(self,L,h=None):
        self.L,self.n = L,L*L
        self.h=L if h is None else h
        n=self.n
        self.columns=[multiply(L,tuple(int(i==j) for i in range(n)),self.h) for j in range(n)]
        self.H=[[dot(v,w) for w in self.columns] for v in self.columns]
        assert all(self.H[i][i]==D for i in range(n))
        off=max(sum(abs(h) for j,h in enumerate(row) if i!=j)
                for i,row in enumerate(self.H))
        assert off<=4*M+2 and (n<16 or off==4*M+2)
        self.U,self.d=ldl(self.H)

    def target(self,S):
        rhs=[F(D+1,2) if i in S else F(0) for i in range(self.n)]
        c=solve(self.U,self.d,rhs)
        T=multiply(self.L,c,self.h)
        assert mv(self.columns,T)==rhs
        return T

    def sphere(self,T,svp=False):
        """Enumerate the original translated ellipsoid through the incumbent."""
        n,U,d=self.n,self.U,self.d
        center=solve(U,d,mv(self.columns,T))
        best=F(D) if svp else norm(T)
        assert multiply(self.L,center,self.h)==tuple(T)
        w=[0]*n
        winners=set()
        nodes=0
        def visit(i,spent):
            nonlocal best,nodes,winners
            nodes+=1
            if i<0:
                if svp and not any(w):
                    return
                value=norm([a-b for a,b in zip(multiply(self.L,w,self.h),T)])
                assert value==spent and value<=best
                if value<best:
                    best,winners=value,set()
                winners.add(tuple(w))
                return
            mid=center[i]-sum(U[i][j]*(w[j]-center[j]) for j in range(i+1,n))
            a,b=mid.as_integer_ratio()
            bound=(best-spent)*b*b/d[i]
            root=isqrt(bound.numerator//bound.denominator)
            lo,hi=-((root-a)//b),(a+root)//b
            for k in sorted(range(lo,hi+1),key=lambda k:abs(k*b-a)):
                extra=d[i]*(k-mid)**2
                if spent+extra<=best:
                    w[i]=k
                    visit(i-1,spent+extra)
            w[i]=0
        visit(n-1,F(0))
        assert winners
        return best,winners,nodes


def bits(code,n):
    return tuple((code>>j)&1 for j in range(n))


def maxima(L,S,flip=False):
    """Independent brute-force graph search from coordinate differences."""
    edges=[]
    for i,j in combinations(S,2):
        step=(j%L-i%L,j//L-i//L)
        if flip:
            step=(-step[0],step[1])
        if step in NEIGHBORS:
            edges.append((1<<i)|(1<<j))
    words=[0]
    for i in S:
        words += [w|(1<<i) for w in words]
    valid=[w for w in words if all((w&e)!=e for e in edges)]
    best=max(w.bit_count() for w in valid)
    return best,{bits(w,L*L) for w in valid if w.bit_count()==best}


def check_case(I,S,rounded=False):
    alpha,expected=maxima(I.L,S,flip=I.h==I.L+1)
    T=I.target(S)
    if rounded:
        Q=4*I.n*(M+2)+1
        T=tuple(F(round(Q*t),Q) for t in T)
        error=[2*y-(D+1)*int(i in S) for i,y in enumerate(mv(I.columns,T))]
        assert max(map(abs,error))<=F(M+2,Q) and I.n*max(map(abs,error))<F(1,4)
        perturb=max(dot(w,error) for w in expected)
        expected={w for w in expected if dot(w,error)==perturb}
    else:
        perturb=F(0)
    dist,words,nodes=I.sphere(T)
    assert dist==norm(T)-alpha-perturb and words==expected
    assert round(norm(T)-dist)==alpha
    return alpha,len(words),nodes


def all_masks(I):
    """Every mask in a 3x3 grid, with exact original costs of all its subsets."""
    L=I.L
    cells=[x+L*y for y in range(3) for x in range(3)]
    pins=[tuple(cells[j] for j in range(9) if mask&(1<<j)) for mask in range(512)]
    for i,j in combinations(cells,2):
        dx,dy=j%L-i%L,j//L-i//L
        h=I.H[i][j]
        assert h==((1 if dx*dy else M) if (dx,dy) in NEIGHBORS else 0)
    costs={}
    for subset in pins:
        z=tuple(int(i in subset) for i in range(I.n))
        costs[z]=norm(multiply(L,z))-(D+1)*len(subset)
    ties=0
    for S in pins:
        alpha,good=maxima(L,S)
        cand={w:c for w,c in costs.items() if all(not x or i in S for i,x in enumerate(w))}
        m=min(cand.values())
        assert m==-alpha and {w for w,c in cand.items() if c==m}==good
        ties+=len(good)
    return ties


def shifted_control():
    I=Ideal(4,h=5)
    cells=(0,1,4,5)
    assert [I.H[i][j] for i,j in combinations(cells,2)]==[M,1,M,0,1,M]
    ties=nodes=0
    for mask in range(1,16):
        S=tuple(i for j,i in enumerate(cells) if mask&(1<<j))
        _,w,m=check_case(I,S)
        ties+=w
        nodes+=m
    # det(H)=det(B)^2; the determinant of multiplication by g is its field norm.
    gram_det=prod(I.d)
    ideal_norm=isqrt(gram_det.numerator)
    assert gram_det==ideal_norm**2
    factors=(193,276449,34815041)
    assert prod(factors)==ideal_norm
    for p,omega in zip(factors,(170,34792,24235359)):
        assert all(p%d for d in range(2,isqrt(p)+1)) and (p-1)%32==0
        assert pow(omega,16,p)==p-1 and (M+omega+pow(omega,5,p))%p==0
    print(f'degree 16, h=5: 15 exact CVPs, {ties} optima, {nodes} nodes; '
          f'ideal norm {ideal_norm} = '+ ' * '.join(map(str,factors)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all-spheres',action='store_true',
                        help='solve all 512 exact and 512 rounded degree-16 CVPs')
    args=parser.parse_args()
    I=Ideal(4)
    ties=all_masks(I)
    print(f'degree 16, all 512 triangular masks: 19683 Boolean subset incidences, {ties} optima')
    examples=((),(0,),(0,1),(0,1,4),(0,1,2,4,5,6,8,9,10),
              (0,1,2,5,8,9,10),(0,2,5,8,10))
    total_nodes=0
    split=0
    for S in examples:
        alpha,ways,n=check_case(I,S)
        a,r,m=check_case(I,S,rounded=True)
        total_nodes+=n+m
        split+=r<ways
        print(f'S={S}: alpha={alpha}, exact ties={ways}, rounded ties={r}')
    assert split>0
    mu,words,n=I.sphere([F(0)]*I.n,svp=True)
    assert mu==D and len(words)==2*I.n and all(norm(z)==1 for z in words)
    print(f'degree 16: 14 full CVP balls, {total_nodes} nodes; SVP {mu}, {len(words)} ties, {n} nodes')
    # Outside the separated grid, the signed wrap produces an attractive edge.
    bad=(0,I.n-1)
    T=I.target(bad)
    dist,words,_=I.sphere(T)
    assert I.H[0][-1]==-M and norm(T)-dist>len(bad)
    print(f'wrap control S={bad}: gain {norm(T)-dist}, {len(words)} optimum')
    small=Ideal(2)
    for S in ((),(0,)):
        check_case(small,S)
    mu,words,_=small.sphere([F(0)]*4,svp=True)
    assert mu==D and len(words)==8
    shifted_control()
    if args.all_spheres:
        cells=[x+4*y for y in range(3) for x in range(3)]
        counts=[0,0]
        visits=[0,0]
        broken=0
        for mask in range(512):
            S=tuple(cells[j] for j in range(9) if mask&(1<<j))
            results=[check_case(I,S,rounded=r) for r in (False,True)]
            for i,(_,w,m) in enumerate(results):
                counts[i]+=w
                visits[i]+=m
            broken+=results[1][1]<results[0][1]
        assert counts[0]==ties
        print(f'all 1024 original-lattice CVPs: exact/rounded ties={counts}, '
              f'nodes={visits}; rounding broke ties in {broken} masks')


if __name__=='__main__':
    main()
