"""Rotation certificates for one native lattice and a constructed rank-two metric.

Run python3 experiments/rotation_trace_energy.py (requires python-flint).
The degree-eight prime was selected during an exploratory prime scan.
"""
from collections import Counter
from itertools import product
from math import isqrt
from flint import fmpq_mat, fmpz_mat, fmpz_mod_poly_ctx, fq_default_poly_ctx


class Local:
    def __init__(self,f):
        self.f=f
        mod={2:[1,0,1],4:[1,1,1,1,1]}[f]
        self.k=fq_default_poly_ctx(modulus=fmpz_mod_poly_ctx(3)(mod)).base_field()
        self.elements=[self.k(list(c)) for c in product(range(3),repeat=f)]
        self.eta=next(z for z in self.elements if z**(2*f)==self.k(-1))
        self.units=[self.eta**(j*(f//2)) for j in range(8)]
        self.f9=[self.k(0)]+self.units

    def trace(self,x):
        return int(sum((x**(3**i) for i in range(self.f)),self.k(0)).to_list()[0])

    def covector(self,row):
        parts=[]
        for side in (0,1):
            key=[x%3 for x in row[side::2]]
            matches=[a for a in self.elements if
                     [self.trace(a*self.eta**i) for i in range(2*self.f)]==key]
            assert len(matches)==1
            parts.extend(matches)
        return tuple(parts)


def ident(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def hnf(rows):
    return [[int(c) for c in r] for r in fmpz_mat(rows).hnf().tolist() if any(r)]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def shift(x,k):
    n=len(x)
    return [x[(j-k)%n]*(-1 if ((j-k)//n)%2 else 1) for j in range(n)]


def image(lattice,probes,p):
    rows=[[dot(x,h) for h in probes] for x in lattice]
    assert all(v%p==0 for r in rows for v in r)
    return hnf([[v//p for v in r] for r in rows])


def cvp(basis):
    # The actual image HNF is full in these examples. Masks are exactly Hx
    # mod 3, so the fiber image is residue+3 Z^s at every bin.
    s=len(basis)
    assert s in (1,2) and basis==ident(s)
    table={}
    tests=0
    for residue in product(range(3),repeat=s):
        # In rank two use (a,b)=(x+2y,y) with the hexagonal form a²+ab+b².
        tr=((residue[0]+2*residue[1])%3,residue[1]) if s==2 else residue
        def cost(z):
            return dot(z,z)+(z[0]*z[1] if s==2 else 0)
        best=cost(tr)
        radius=isqrt((4*best)//3) if s==2 else isqrt(best)
        for z in product(range(-radius,radius+1),repeat=s):
            tests+=1
            if tuple(a%3 for a in z)==tr:
                best=min(best,cost(z))
        table[residue]=best
    return table,tests


def code_basis(local,table):
    b=len(next(iter(table)))
    weighted=[]
    for z in product(local.f9,repeat=b):
        if all(c.is_zero() for c in z):
            continue
        w=sum(table[tuple(int((t*c+(t*c)**3).to_list()[0]) for c in z)] for t in local.units)
        weighted.append((w,z))
    echelon={}
    weights=[]
    for w,z in sorted(weighted,key=lambda record:record[0]):
        row=list(z)
        for j,pivot in sorted(echelon.items()):
            row=[x-row[j]*y for x,y in zip(row,pivot,strict=True)]
        j=next((j for j,x in enumerate(row) if not x.is_zero()),None)
        if j is not None:
            echelon[j]=[x/row[j] for x in row]
            weights.append(w)
            if len(weights)==b:
                break
    return weights,len(weighted)


def pd(matrix):
    return all(fmpz_mat([row[:j] for row in matrix[:j]]).det()>0
               for j in range(1,len(matrix)+1))


def orbit_sum(probes):
    n=len(probes[0])
    rows=[shift(h,2*j) for h in probes for j in range(n)]
    return [[sum(r[i]*r[k] for r in rows) for k in range(n)] for i in range(n)]


def below(orb,cap,ceil,p):
    return pd([[int(i==j)*ceil*p*p-cap*x for j,x in enumerate(r)] for i,r in enumerate(orb)])


def ball(n,b,prefix=()):
    if not n:
        yield prefix
        return
    for x in range(-isqrt(b),isqrt(b)+1):
        yield from ball(n-1,b-x*x,prefix+(x,))


def native():
    n,p,omega=8,13681,5099
    local=Local(2)
    assert pow(omega,n,p)==p-1
    h=[pow(omega,i,p) for i in range(n)]
    lattice=[[p]+[0]*(n-1)]+[[-h[i]]+[int(i==j) for j in range(1,n)] for i in range(1,n)]
    cap=min(dot(r,r) for r in fmpz_mat(lattice).lll().tolist())
    # Numerators of integral probes on P. CRT combines the slope check mod p,
    # trace code mod 3, and 3p Z^n. No minimizing word is used.
    code=[]
    for part,j in product((0,1),range(local.f)):
        code.append([p*local.trace(local.eta**(j+i//2)) if i%2==part else 0 for i in range(n)])
    rows=[[3*p*a for a in r] for r in ident(n)]+[[3*v for v in h]]+code
    basis=[[int(v) for v in row] for row in fmpz_mat(hnf(rows)).lll().tolist()]
    pool=basis+[[x+sg*y for x,y in zip(basis[j],basis[i],strict=True)]
                for i in range(1,n) for sg in (-1,1) for j in range(i)]
    for index,c in enumerate(pool,1):
        if all(v%3==0 for v in c):
            continue
        probes=[c,shift(c,1)]
        if any(image(lattice,[g],p)!=[[1]] for g in probes):
            continue
        table,tests=cvp([[1]])
        single_weight,_=code_basis(local,table)
        cutoff=2*sum(single_weight)
        orb=orbit_sum(probes)
        if below(orb,cap,cutoff,p):
            labels=[local.covector([x*pow(p,-1,3) for x in g]) for g in probes]
            break
    else:
        raise AssertionError("no passing carrier")
    def incident(a,pt):
        return (a[0]*pt[0]+a[1]*pt[1]).is_zero()
    points=[(v,local.k(1)) for v in local.elements]+[(local.k(1),local.k(0))]
    exceptions=[pt for pt in points if any(incident(a,pt) for a in labels)]
    assert cap==11 and single_weight==[6] and len(exceptions)==2
    assert not any(below(orbit_sum([g]),cap,6,p) for g in probes)
    certified=next(bound for bound in range(1,cutoff+1) if below(orb,cap,bound,p))
    shells=Counter()
    checked=0
    for x in ball(n,cap):
        checked+=1
        if not any(x) or dot(x,h)%p:
            continue
        shells[dot(x,x)]+=1
        pt=tuple(sum((local.k(x[j])*local.eta**(j//2)
                     for j in range(side,n,2)),local.k(0)) for side in (0,1))
        assert any(incident(a,pt) for a in labels)
        for label,g in zip(labels,probes,strict=True):
            assert local.trace(label[0]*pt[0]+label[1]*pt[1])==dot(g,x)//p%3
    # Arithmetic baseline: bar(c)/p = pi*y for one pi=1±(X²+X⁶).
    # Both probes together read twice the energy of bar(c)*x/p. Since
    # pi*bar(pi)=3, an integral y*x below energy two must be a root.
    bar=[c[0]]+[-v for v in reversed(c[1:])]
    multiply=fmpq_mat([shift(bar,j) for j in range(n)]).transpose()
    inverse_hits=[]
    for sign in (1,-1):
        pi=[1,0,sign,0,0,0,sign,0]
        rational=multiply.solve(fmpq_mat([[p*v] for v in pi])).entries()
        if all(v.denominator==1 for v in rational):
            x=tuple(map(int,rational))
            if dot(x,h)%p==0 and 0<dot(x,x)<=cap:
                inverse_hits.append(x)
    assert len(inverse_hits)==1 and dot(inverse_hits[0],inverse_hits[0])==min(shells)
    print(f"Native n={n}, p={p}, root {omega}, ordinary LLL cap {cap}: "
          f"pool {len(pool)}, first passing carrier {index}, numerator {c}, denominator {p}.")
    print(f"Two unary tables with {tests} CVP trials each: summed rotation cost "
          f"<{certified}, generic floor {cutoff}; both separate bounds fail. "
          f"{len(exceptions)}/{len(points)} directions retained. Audit {checked} points, "
          f"native shells {dict(sorted(shells.items()))}. Two inverse tests also recover {inverse_hits[0]}.")


def controlled():
    # Construct a scalar-invariant metric on Z[Y]/(Y^8+1)^2 by adjoining
    # all scalar translates of a hexagonal rank-two cost to the original norm.
    n=16
    k=Local(4)
    tau=[(k.trace(k.k(2)*k.eta**j)+1)%3-1 for j in range(n//2)]
    probes=[[tau[i//2] for i in range(n)],
            [tau[i//2]*(2 if i%2 else 1) for i in range(n)]]
    labels=[(k.k(2),k.k(2)),(k.k(2),k.k(1))]
    table,tests=cvp(image(ident(n),probes,1))
    assert table[(0,1)]==1 # centered representative costs 7 in the original form.
    # Nonzero trit bins have costs 1 (six) and 3 (two); they cannot be a
    # sum of two unary bin costs in any F3 basis (that would give mixed cost 2).
    assert sorted(table.values())==[0,1,1,1,1,1,1,3,3]
    weights,words=code_basis(k,table)
    assert weights==[6,6]
    a=[x+2*y for x,y in zip(*probes,strict=True)]
    b=probes[1]
    # 2*(a²+ab+b²) = a²+b²+(a+b)².
    twice=orbit_sum([a,b,[x+y for x,y in zip(a,b,strict=True)]])
    gram=[[v+2*int(i==j) for j,v in enumerate(row)] for i,row in enumerate(twice)]
    small=[(u,v)+(0,)*(n-2) for u,v in product(range(-2,3),repeat=2) if u or v]
    def cost(x):
        return sum(x[i]*dot(r,x) for i,r in enumerate(gram))//2
    cap=min(map(cost,small))
    assert cap<sum(weights)
    assert pd([[sum(weights)*g-cap*a for g,a in zip(gr,ar,strict=True)]
               for gr,ar in zip(gram,twice,strict=True)])
    # A sound nonnegative sum of unary trit mismatch costs has total weight
    # <=3/2. On each of the three cheap F3-directions its unexcited character
    # weight must be >=total-1, on three distinct lines. The resulting generic
    # scalar floors sum to at most 9. One real direction already costs more.
    assert cap*twice[0][0] > 9*gram[0][0]
    exceptional=[]
    for r,s in product(k.f9,repeat=2):
        if r.is_zero() and s.is_zero():
            continue
        a,b=[r*labels[0][i]+s*labels[1][i] for i in range(2)]
        assert not (a.is_zero() and b.is_zero())
        slope=None if a.is_zero() else -b/a
        if slope not in exceptional:
            exceptional.append(slope)
    assert len(exceptional)==10
    # Independently check both relative-trace columns at every projective
    # point. Multiplying the point by a field unit preserves its annihilator.
    for x,y in [(v,k.k(1)) for v in k.elements]+[(k.k(1),k.k(0))]:
        vals=[a*x+b*y for a,b in labels]
        cols=[[t+t**9 for t in (k.eta**j*z for z in vals)] for j in range(2)]
        det=cols[0][0]*cols[1][1]-cols[1][0]*cols[0][1]
        assert det.is_zero()==((None if y.is_zero() else x/y) in exceptional)
    print(f"Controlled rank-two metric, D={n}: {tests} projected hexagonal CVP trials "
          f"for nine bins, costs {table}; {words} nonzero F9² codes, generic basis "
          f"weights {weights}, witness cap {cap}, PSD passes. Unary lower envelopes give at "
          f"most 9 against a required bound of at least {cap*twice[0][0]}/{gram[0][0]}. "
          f"Ten exceptional directions of 82.")


if __name__=="__main__":
    native()
    controlled()
