"""Price distinct projective directions in physical word order.

Standard-library Python 3.10+. prime=None uses exact rational arithmetic;
a positive prime uses the corresponding finite field. The target direction
[0:1] detects s=0 when the second coordinate (the pilot) is nonzero.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, gcd, isqrt


def scalar(value, prime):
    return Fraction(value) if prime is None else value % prime


def inv(value, prime):
    return 1/Fraction(value) if prime is None else pow(value, -1, prime)


def dot(a,b,prime):
    return scalar(sum(x*y for x,y in zip(a,b)),prime)


class LinearBasis:
    def __init__(self,prime):
        self.prime = prime
        self.rows = {}

    def insert(self, vector):
        """Insert only if independent. Existing rows have unit leading entry."""
        p = self.prime
        row = list(vector)
        for i in range(len(row)):
            v = row[i]
            if not v:
                continue
            if i not in self.rows:
                factor = inv(v,p)
                self.rows[i] = [scalar(z*factor,p) for z in row]
                return True
            old = self.rows[i]
            for j in range(i,len(row)):
                row[j] = scalar(row[j]-v*old[j],p)
        return False


@dataclass(frozen=True)
class Reading:
    a: object
    b: object
    word: tuple


@dataclass
class LayerResult:
    records: list
    transitions: int
    peak_retained: int


def greedy_word_basis(site_emissions, offset, energy, degree, *, prime,
                      order=None, digit_orders=None, pins=None):
    """Priority representatives for arbitrary degree-degree homogeneous marks.

    Each site_emissions[j] sends an integer digit to its tuple of contributions.
    Contributions are additive across sites. Inputs in offset translate the sum.
    Return (list of (field reading, physical word), transitions, peak records).
    """
    n, dimension = len(site_emissions), len(offset)
    if energy < 1 or degree < 1 or dimension<1 or (prime is not None and prime < 2):
        raise ValueError("Expected positive energy, degree and reading dimension")
    order = tuple(range(n)) if order is None else tuple(order)
    if sorted(order) != list(range(n)):
        raise ValueError("Expected a permutation of coordinates")
    pins = dict(pins or {})
    digit_orders = dict(digit_orders or {})
    if any(j not in range(n) for j in (*pins,*digit_orders)):
        raise ValueError("Invalid coordinate")
    indices=[()] + [v for d in range(1,degree+1)
                    for v in combinations_with_replacement(range(dimension),d)]
    # Each prefix monomial is a shorter monomial times one variable.
    index_pos={v:j for j,v in enumerate(indices)}
    parents=[(index_pos[v[:-1]],v[-1]) for v in indices[1:]]
    final_start=next(i for i,v in enumerate(indices) if len(v)==degree)
    def monomials(point):
        values=[scalar(1,prime)]
        for parent,coord in parents:
            values.append(scalar(values[parent]*point[coord],prime))
        return values

    zero=tuple(scalar(0,prime) for _ in offset)
    layer = [(0,zero,())]
    peak,transitions = 1,0
    for j in order:
        bases,ordered = {},[]
        first = tuple(dict.fromkeys(digit_orders.get(j,())))
        bound=isqrt(energy)
        contributions={v:site_emissions[j](v) for v in range(-bound,bound+1)}
        if any(len(entry)!=dimension for entry in contributions.values()):
            raise ValueError("Site dimension does not match offset")
        for used,point,prefix in layer:
            limit = isqrt(energy-used)
            if j in pins:
                digits = (pins[j],) if abs(pins[j])<=limit else ()
            else:
                digits = [v for v in first if abs(v)<=limit]
                digits.extend(v for v in range(-limit,limit+1) if v not in first)
            for v in digits:
                transitions += 1
                e = used+v*v
                if e not in bases:
                    bases[e] = LinearBasis(prime)
                basis = bases[e]
                if len(basis.rows) == len(indices):
                    continue
                new=tuple(scalar(a+b,prime) for a,b in zip(point,contributions[v]))
                if basis.insert(monomials(new)):
                    ordered.append((e,new,prefix+(v,)))
        layer = ordered
        peak = max(peak,len(layer))
    final = LinearBasis(prime)
    result = []
    for used,point,prefix in layer:
        if used != energy:
            continue
        point=tuple(scalar(a+b,prime) for a,b in zip(point,offset))
        if final.insert(monomials(point)[final_start:]):
            word = [0]*n
            for j,v in zip(order,prefix):
                word[j] = v
            result.append((point,tuple(word)))
    return result,transitions,peak


def projective_records(columns, energy, degree, *, prime, order=None,
                       digit_orders=None, pins=None, offset=(0,0)):
    """Get the first degree+1 distinct nonzero projective readings.

    Input pairs may be affine, via the terminal offset. Only exact positive
    energy is priced. order is a permutation of physical positions. A listed
    digit priority is followed by the ordinary increasing order of other digits.
    """
    sites=[lambda v,c=c: (v*c[0],v*c[1]) for c in columns]
    rows,moves,peak=greedy_word_basis(sites,offset,energy,degree,prime=prime,
                                      order=order,digit_orders=digit_orders,pins=pins)
    return LayerResult([Reading(a,b,word) for (a,b),word in rows],moves,peak)


def native_at_pilot(columns,energy,*,prime,**settings):
    """Find the first native word visible to this pilot; origins are invisible."""
    cap = 2
    while True:
        table = projective_records(columns,energy,cap-1,prime=prime,**settings)
        word = next((r.word for r in table.records if not r.a),None)
        if word is not None:
            return word
        if len(table.records)<cap or (prime is not None and cap==prime+1):
            return None
        cap = 2*cap if prime is None else min(prime+1,2*cap)


def restricted_affine_space(base,dirs,normal,prime):
    """Exact intersection with normal.t=0, known proper on this space."""
    vals = [dot(normal,v,prime) for v in dirs]
    j = next((j for j,y in enumerate(vals) if y),None)
    if j is None:
        return None
    pivot = dirs[j]
    scale = inv(vals[j],prime)
    def shift(v,value):
        return tuple(scalar(x-value*scale*y,prime) for x,y in zip(v,pivot))
    return shift(base,dot(normal,base,prime)),tuple(shift(v,vals[i]) for i,v in enumerate(dirs) if i!=j)


def acquire_pilot(s_columns,features,energy,k,*,prime,pilot_offset=None,
                  s_offset=0,base=None,directions=None,**settings):
    """Search an entire affine family of pilots for a K-early visible native word.

    features[j][i] is the ith feature of physical site j; pilot_offset adds a
    constant feature vector. For a word x, g_t(x)=t.G(x). A miss means no
    promised early solution for this family. It does not certify native NO.
    """
    if not features or len(features)!=len(s_columns) or k<1:
        raise ValueError("Expected features for all sites and a positive budget")
    d = len(features[0])
    if any(len(f)!=d for f in features):
        raise ValueError("Invalid feature dimensions")
    off = tuple(pilot_offset) if pilot_offset is not None else (0,)*d
    base = tuple(base) if base is not None else (0,)*d
    directions = tuple(directions) if directions is not None else tuple(
        tuple(int(i==j) for i in range(d)) for j in range(d))
    work = {"nodes":0,"tables":0,"proper intersections":0,"transitions":0}
    def full_feature(word):
        return tuple(scalar(c+sum(x*row[i] for x,row in zip(word,features)),prime)
                     for i,c in enumerate(off))
    def visit(start,dirs):
        work["nodes"] += 1
        children = []
        sampled = [start]+[tuple(scalar(a+b,prime) for a,b in zip(start,v)) for v in dirs]
        for t in sampled:
            if not any(t):
                continue
            cols = [(s,dot(t,g,prime)) for s,g in zip(s_columns,features)]
            table = projective_records(cols,energy,k,prime=prime,
                                       offset=(s_offset,dot(t,off,prime)),**settings)
            work["tables"] += 1
            work["transitions"] += table.transitions
            for r in table.records:
                if not r.a:
                    assert r.b and dot(t,full_feature(r.word),prime)==r.b
                    return t,r.word
            if not dirs or len(table.records)<=k:
                continue
            data = [(r.a,full_feature(r.word)) for r in table.records]
            for i,(a,f) in enumerate(data):
                for b,g in data[:i]:
                    normal = tuple(scalar(b*u-a*v,prime) for u,v in zip(f,g))
                    assert dot(t,normal,prime)
                    child = restricted_affine_space(start,dirs,normal,prime)
                    if child is not None and child not in children:
                        children.append(child)
        for child in children:
            work["proper intersections"] += 1
            hit = visit(*child)
            if hit is not None:
                return hit
        return None
    return visit(base,directions),work


def fixed_example(n):
    root,energy = 3,10
    p = (3**n+1)//2
    s = [pow(root,i,p) for i in range(n)]
    # Read the odd physical lane first, with zero preferred. The first mixed
    # case then has digit +1 at site 1. The even lane uses ascending digits.
    order = tuple(range(n-1,0,-2))+tuple(range(0,n,2))
    odd_priority = {i:(0,1,-1,2,-2,3,-3) for i in range(1,n,2)}
    b = [pow(root,i-1,p) if i%2 else 0 for i in range(n)]
    cols = list(zip(s,b))
    tab = projective_records(cols,energy,1,prime=p,order=order,digit_orders=odd_priority)
    assert len(tab.records)==2 and tab.records[0].a and not tab.records[0].b
    f = (-3,1)+(0,)*(n-2)
    assert tab.records[1] == Reading(0,1,f)
    assert sum(a*a for a in f)==energy and dot(s,f,p)==0
    # No hidden native origin at this shell or below: each nonzero half of
    # energy <=10 gives a nonzero integer Y-polynomial at Y=9 by uniqueness
    # of centered digits, and the absolute value is <p by Cauchy-Schwarz.
    assert energy*sum(9**(2*j) for j in range(n//2))<p*p
    assert isqrt(energy)<9
    # Every pure-even weight-ten 0/1 word precedes every mixed word.
    # Its row value lies below p and base 9 gives distinct original residues.
    assert sum(9**j for j in range(n//2))<p
    print(f"n{n} first mixed target",f[:2],"after 1 projective slope vs at least",
          comb(n//2,10),"distinct prime labels; affine prefix peak",tab.peak_retained,
          "transitions",tab.transitions)

    # Two other, individually noncovering, genuine root evaluations at ±rho.
    # The affine-family search receives their columns, not a useful mixture.
    rho=pow(root,3,p)
    features=[(pow(rho,i,p),pow(-rho,i,p)) for i in range(n)]
    for j in (0,1):
        single=projective_records([(v,z[j]) for v,z in zip(s,features)],energy,1,
                                  prime=p,order=order,digit_orders=odd_priority)
        assert len(single.records)==2 and all(r.a for r in single.records)
    found,work=acquire_pilot(s,features,energy,1,prime=p,
                             order=order,digit_orders=odd_priority)
    assert found is not None and found[1]==f and sum(found[0])%p==0
    assert work['proper intersections']>=1
    print("unsupplied mixture of evaluations at ±27",found[0],"work",work)

    # All pilot parameters simultaneously, with no hyperplane search. If k
    # foreign slopes precede a visible native word, a product of k linear forms
    # separates it, hence it survives this degree-k greedy basis.
    sites=[lambda x,vals=(a,)+g: tuple(x*v for v in vals)
           for a,g in zip(s,features)]
    rows,moves,peak=greedy_word_basis(sites,(0,0,0),energy,1,prime=p,
                                      order=order,digit_orders=odd_priority)
    assert any(a[0]==0 and word==f for a,word in rows)
    print("joint unknown pilots",len(rows),"priority representatives;",moves,
          "transitions, peak",peak)

    # The pilot is an unknown nonnegative mixture of two component energies.
    # With the physical q-constraint, the mask weights (0,1) certify mixed
    # occupancy in the first nonzero odd branch and have no modular wrap.
    energy_sites=[lambda x,a=a,j=j: (a*x,x*x if j%2==0 else 0,
                                      x*x if j%2 else 0) for j,a in enumerate(s)]
    rows,moves,_=greedy_word_basis(energy_sites,(0,0,0),energy,1,prime=p,
                                   order=order,digit_orders=odd_priority)
    assert any(point==(0,9,1) and word==f for point,word in rows)
    print("joint nonnegative lane-energy pilots",len(rows),"representatives;",moves,
          "transitions")


def zero_example():
    # A nonzero native word is at the projective origin for the odd-lane pilot.
    n,p,root,energy=4,17,2,17
    s=[pow(root,i,p) for i in range(n)]
    pins={0:1,1:0,2:4,3:0}
    b=[pow(root,i-1,p) if i%2 else 0 for i in range(n)]
    assert native_at_pilot(list(zip(s,b)),energy,prime=p,pins=pins) is None
    coordinate=[int(i==0) for i in range(n)]
    f=native_at_pilot(list(zip(s,coordinate)),energy,prime=p,pins=pins)
    assert f==(1,0,4,0) and dot(s,f,p)==0
    # Integer representatives need a carry in [−B,B] when they test an exact
    # zero. In this slice the written original linear reading is exactly 17.
    integer=native_at_pilot(list(zip(s,coordinate)),energy,prime=None,pins=pins,
                            offset=(-17,0))
    assert integer==f
    print("n4 pure origin handled by coordinate pivot; rational carry gives",integer)



def check_fixture_primes():
    # Lucas primality certificates. Every divisor of p-1 listed below has been
    # proved prime earlier in the iteration (or by elementary trial division).
    factors = {16:{2:5,5:1,17:1,41:1,193:1},
               32:{2:6,5:1,17:1,41:1,193:1,21523361:1},
               64:{2:7,5:1,17:1,41:1,193:1,21523361:1,926510094425921:1}}
    proven = {2,5,17,41,193}
    assert all(not any(q%i==0 for i in range(2,isqrt(q)+1)) for q in proven)
    for n,fac in factors.items():
        p=(3**n+1)//2
        value = 1
        for q,k in fac.items():
            assert q in proven
            value *= q**k
            assert any(pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1
                       for a in range(2,1000))
        assert value==p-1 and pow(3,n,p)==p-1
        proven.add(p)


def exhaustive_controls():
    n,p=4,17
    s=[1,2,4,8]
    z=[3,7,-2,11]
    order=[2,1,3,0]
    controls=0
    for energy in range(1,8):
        bound=isqrt(energy)
        words=sorted((x for x in product(range(-bound,bound+1),repeat=n)
                      if sum(v*v for v in x)==energy),
                     key=lambda x:tuple(x[j] for j in order))
        for field in (p,None):
            for offset in ((0,0),(1,-2)):
                for degree in (1,2,3):
                    seen,expected=set(),[]
                    for x in words:
                        a=scalar(dot(s,x,field)+offset[0],field)
                        b=scalar(dot(z,x,field)+offset[1],field)
                        if not a and not b:
                            continue
                        direction=(0,1) if not a else (1,scalar(b*inv(a,field),field))
                        if direction not in seen:
                            expected.append(Reading(a,b,x))
                            seen.add(direction)
                        if len(seen)==degree+1:
                            break
                    table=projective_records(list(zip(s,z)),energy,degree,
                                             prime=field,order=order,offset=offset)
                    assert expected==table.records
                    controls+=1
        # Exhaust the entire 17-point affine line of potential pilots, with
        # nonzero affine base. Decode the promised early-target event directly.
        features=list(zip(z,s[::-1]))
        for k in (1,2,3):
            covered=False
            for v in range(p):
                seen=set()
                for x in words:
                    a=dot(s,x,p)
                    b=(dot(z,x,p)+v*dot(s[::-1],x,p))%p
                    if not a:
                        if b:
                            covered=True
                            break
                        continue
                    seen.add(b*inv(a,p)%p)
                    if len(seen)>k:
                        break
                if covered:
                    break
            hit,_=acquire_pilot(s,features,energy,k,prime=p,order=order,
                                base=(1,0),directions=((0,1),))
            assert (hit is not None)==covered
            controls+=1
    print("independent exhaustive shell/finite-field/rational controls",controls)


if __name__=="__main__":
    check_fixture_primes()
    fixed_example(32)
    fixed_example(64)
    zero_example()
    exhaustive_controls()
