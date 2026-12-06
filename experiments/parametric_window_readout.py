"""Read bits of a native mixed half-pair with an unknown shared residue.

Run with python3 experiments/parametric_window_readout.py (standard library).
The two independent exact-energy catalogs supply gated polynomial rows. The
solver takes a determinant over F_41[E,Z,T], lifts the bits of T coefficient
by coefficient over F_41(E), factors finite exceptions in E, and computes
fresh numeric pivots and lifts at those exceptions. A direct child join would
also be inexpensive on this small previously studied input.
"""
from collections import Counter
from itertools import permutations, product
from math import isqrt
import json
import random


P = 41
ZERO = {}
ONE = {(0,0,0):1}
E = {(1,0,0):1}
Z = {(0,1,0):1}
T = {(0,0,1):1}


def const(v):
    return {(0,0,0): v%P} if v%P else {}


def add(*elements):
    total = {}
    for elt in elements:
        for k,v in elt.items():
            total[k] = (total.get(k,0)+v)%P
    return {k:v for k,v in total.items() if v}


def mul(f,g):
    out = {}
    for (i,j,k),a in f.items():
        for (r,s,t),b in g.items():
            key = (i+r,j+s,k+t)
            out[key] = (out.get(key,0)+a*b)%P
    return {k:v for k,v in out.items() if v}


def neg(f):
    return {k:(-v)%P for k,v in f.items()}


def power(f,k):
    result = ONE
    for _ in range(k):
        result = mul(result,f)
    return result


def specialize(f,coordinate,value):
    out = {}
    for key,coef in f.items():
        exponents = list(key)
        exponent = exponents[coordinate]
        exponents[coordinate] = 0
        k = tuple(exponents)
        out[k] = (out.get(k,0)+coef*pow(value,exponent,P))%P
    return {k:v for k,v in out.items() if v}


def replace_t(f,value):
    result = ZERO
    for (i,j,k),v in f.items():
        result = add(result,mul({(i,j,0):v},power(value,k)))
    return result


def as_e(f):
    assert all(j==0 and k==0 for i,j,k in f)
    return tuple(f.get((i,0,0),0) for i in range(1+max((i for i,_,_ in f),default=-1)))


def interpolate(records):
    answer = ZERO
    for e,v in records:
        den = 1
        term = const(v)
        for z,_ in records:
            if z!=e:
                den = den*(e-z)%P
                term = mul(term,add(E,const(-z)))
        answer = add(answer,mul(const(pow(den,-1,P)),term))
    assert all(specialize(answer,0,e)==const(v) for e,v in records)
    return answer


def trim(f):
    g = list(f)
    while g and not g[-1]%P:
        g.pop()
    return tuple(t%P for t in g)


def divmod_poly(a,b):
    if not b:
        raise ZeroDivisionError
    r = list(a)
    q = [0]*max(0,len(a)-len(b)+1)
    top = pow(b[-1],-1,P)
    while len(r)>=len(b):
        off = len(r)-len(b)
        c = r[-1]*top%P
        q[off] = c
        for i,bi in enumerate(b):
            r[off+i]=(r[off+i]-bi*c)%P
        while r and r[-1]==0:
            r.pop()
    return trim(q),tuple(r)


def gcd_poly(a,b):
    while b:
        a,b=b,divmod_poly(a,b)[1]
    return tuple(z*pow(a[-1],-1,P)%P for z in a) if a else ()


def modmul(a,b,mod):
    c = [0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] = (c[i+j]+x*y)%P
    return divmod_poly(trim(c),mod)[1]


def modpow(a,e,mod):
    result = (1,)
    while e:
        if e%2:
            result = modmul(result,a,mod)
        a = modmul(a,a,mod)
        e //= 2
    return result


def diff_poly(a,b):
    return trim([(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0)
                 for i in range(max(len(a),len(b)))])


def field_roots(f, rng, totals):
    """Frobenius gcd, then reproducibly seeded Cantor-Zassenhaus splitting."""
    assert f
    degree = len(f)-1
    totals['maximum univariate degree'] = max(totals['maximum univariate degree'], degree)
    if degree == 0:
        return set()
    totals['Frobenius gcds'] += 1
    x = (0,1)
    linear_part = gcd_poly(f,diff_poly(modpow(x,P,f),x))
    pending = [linear_part] if len(linear_part)>1 else []
    roots = set()
    while pending:
        g = pending.pop()
        if len(g)==2:
            roots.add(-g[0]*pow(g[1],-1,P)%P)
            continue
        d = (1,)
        while len(d)==1 or len(d)==len(g):
            totals['random polynomial splits tried'] += 1
            h = tuple(rng.randrange(P) for _ in range(len(g)-1))
            d = gcd_poly(g,diff_poly(modpow(trim(h),(P-1)//2,g),(1,)))
        quotient,remainder = divmod_poly(g,d)
        assert not remainder
        pending.extend((d,quotient))
    assert all(sum(c*pow(r,i,P) for i,c in enumerate(f))%P==0 for r in roots)
    return roots


def determinant(rows):
    n = len(rows)
    det = ZERO
    for perm in permutations(range(n)):
        term = ONE
        for i,j in enumerate(perm):
            term = mul(term,rows[i][j])
            if not term:
                break
        if term:
            odd = sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])%2
            det = add(det,neg(term) if odd else term)
    return det


def chart_det(c, a, polys, residue=None):
    # Columns correspond to wL,wR,wA,w,1-w. The (1-w)*bit columns
    # are discarded by the raw pivot projection. Thus even on an empty
    # physical fiber the projection has an ungated, constant second root.
    scale = add(E,const(-a))
    def at(f):
        return f if residue is None else specialize(f,0,residue)
    rows, selected = [], []
    for i,poly in enumerate(polys):
        multipliers = [('scaled',scale),('plain',ONE)] if i==0 else [('plain',ONE)]
        for label,s in multipliers:
            pivot = at(s)
            if not pivot:
                continue
            row = [ZERO]*5
            row[i] = pivot
            row[3] = neg(mul(pivot,at(poly)))
            rows.append(row)
            selected.append(label)
            break
        else:
            raise ValueError('missing written constraint')
    z = [power(Z,k) for k in (1,2,3)]
    rows.extend([z+[add(const(c),neg(T)),ZERO],
                 [ZERO,ZERO,ZERO,ZERO,add(const(1-c),neg(T))]])
    raw = determinant(rows)
    h = add(const(c),*(mul(zi,at(poly)) for zi,poly in zip(z,polys)))
    formula = mul(rows[0][0],mul(add(h,neg(T)),add(const(1-c),neg(T))))
    assert raw==formula
    return raw,selected[0]


def lift(raw, covers, totals, phase):
    """Read low-to-high coefficients of a root T=b0+b1Z+b2Z²+b3Z³.

    At a node, substitute T=prefix+Z^j Y. The coefficient of its lowest
    nonzero Z power is a polynomial in (E,Y). At a dead generic child any
    real specialization extending its bits must annul this coefficient.
    """
    prefixes = [()]
    for i in range(4):
        following = []
        for prefix in prefixes:
            totals[phase+' nodes'] += 1
            part = {(0,j,0):v for j,v in enumerate(prefix) if v}
            shifted = replace_t(raw,add(part,{(0,i,1):1}))
            assert shifted
            low = min(j for _,j,_ in shifted)
            coefficient = {(a,0,b):v for (a,j,b),v in shifted.items() if j==low}
            for bit in (0,1):
                totals[phase+' bit tests'] += 1
                test = specialize(coefficient,2,bit)
                if not test:
                    following.append(prefix+(bit,))
                elif covers is not None:
                    covers(as_e(test))
        prefixes = following
    complete = []
    for prefix in prefixes:
        val = {(0,j,0):v for j,v in enumerate(prefix) if v}
        remainder = replace_t(raw,val)
        if not remainder:
            complete.append(prefix)
        elif covers is not None:
            # Every remaining coefficient must vanish. Their gcd is enough.
            common = ()
            for z in sorted({j for i,j,k in remainder}):
                coeff = {(i,0,0):v for (i,j,k),v in remainder.items() if j==z}
                common = gcd_poly(common,as_e(coeff))
            covers(common)
    return complete


def children(energy, scalar, totals):
    h = pow(3,2,P)
    rad = isqrt(energy)
    out = []
    for a,b in product(range(-rad,rad+1),repeat=2):
        totals['child coordinate pairs tested'] += 1
        if a*a+b*b==energy:
            out.append((scalar*(a+h*b)%P,a,b))
    assert len({r for r,_,_ in out})==len(out)
    return sorted(out)


def physical(bits):
    g,l,r,a = bits
    return ((-1)**l,(-1)**r*(1+a),(-1)**g,(-1)**int(a==g)*(2-a))


def verify(bits,e):
    x = physical(bits)
    left = (x[0]+9*x[2])%P
    right = (-3*(x[1]+9*x[3]))%P
    return e==left==right and bits[0]==e%2 and sum(a*a for a in x)==7


def replay():
    assert pow(3,4,P)==P-1
    totals = Counter()
    left = children(2,1,totals)
    right = children(5,-3,totals)
    assert all((b<0)==bool(e%2) for e,a,b in left)
    assert all((b<0)==(int(abs(a)==2)==e%2) for e,a,b in right)
    rng = random.Random(410307)
    details, exposed = [], set()
    for c in (0,1):
        ll = [(e,a,b) for e,a,b in left if e%2==c]
        rr = [(e,a,b) for e,a,b in right if e%2==c]
        polys = [interpolate([(e,int(a<0)) for e,a,b in ll]),
                 interpolate([(e,int(a<0)) for e,a,b in rr]),
                 interpolate([(e,int(abs(a)==2)) for e,a,b in rr])]
        # Scale is chosen before comparing left with right.
        a = min(e for e,_,_ in ll)
        exceptional = set()
        factored = {}
        def cover(f):
            if f not in factored:
                factored[f] = field_roots(f,rng,totals)
            exceptional.update(factored[f])
        cover(as_e(add(E,const(-a))))
        raw,first = chart_det(c,a,polys)
        assert first=='scaled'
        generic = lift(raw,cover,totals,'generic')
        # The spurious regular root has g!=c, so its witness w_c vanishes.
        assert generic==[(1-c,0,0,0)]
        rows = []
        for e in sorted(exceptional):
            numeric,pivot = chart_det(c,a,polys,e)
            totals['numeric determinants'] += 1
            assert pivot==('plain' if e==a else 'scaled')
            codes = lift(numeric,None,totals,'numeric')
            good = []
            for code in codes:
                if code[0]!=c:
                    continue
                totals['guarded physical checks'] += 1
                if verify(code,e):
                    good.append(physical(code))
                    exposed.add((e,physical(code)))
            rows.append({'E':e,'pivot':pivot,'keys':codes,'physical':good})
        assert any(row['E']==a and row['pivot']=='plain' and row['physical'] for row in rows)
        details.append({'gate':c,'scale root':a,'prefix polys':[as_e(f) for f in polys],
                        'regular codes':generic,'exceptional fibers':rows})
    # Independent small Cartesian control, after symbolic and numeric lifting.
    direct = set()
    for (e,a,b),(s,x,y) in product(left,right):
        totals['independent direct join comparisons'] += 1
        if e==s:
            direct.add((e,(a,x,b,y)))
    assert exposed==direct
    assert {r for r,_ in direct}=={8,10,31,33}
    return {'input':[4,P,3], 'grade pair':[2,5],'left count':len(left),'right count':len(right),
            'gates':details,'exposed':[list(x) for x in sorted(exposed)],'charges':dict(totals)}


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
