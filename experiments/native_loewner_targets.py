"""Acquire candidate shared native residues from unknown common rational pilot laws.

Run with python3 native_loewner_targets.py. All algorithms use the standard
library. The audit enumerates small word families separately from acquisition.
"""
from collections import defaultdict
from math import comb, isqrt
from random import Random


class Span:
    """Reduced row span over the prime field. Rows are stored by pivot."""
    def __init__(self, p, width):
        self.p, self.width, self.rows = p, width, {}

    def add(self, vector):
        row = [v % self.p for v in vector]
        for j, old in sorted(self.rows.items()):
            c = row[j]
            if c:
                row = [(a - c*b) % self.p for a, b in zip(row, old)]
        col = next((j for j, a in enumerate(row) if a), None)
        if col is None:
            return False
        inv = pow(row[col], -1, self.p)
        row = [a*inv % self.p for a in row]
        for j, old in self.rows.items():
            c = old[col]
            if c:
                self.rows[j] = [(a - c*b) % self.p for a, b in zip(old, row)]
        self.rows[col] = row
        return True

    def nullspace(self):
        for j in range(self.width):
            if j not in self.rows:
                row = [0]*self.width
                row[j] = 1
                for i, old in self.rows.items():
                    row[i] = -old[j] % self.p
                yield row


# Polynomials are ascending tuples, with () representing zero.
def trim(a):
    end = len(a)
    while end and not a[end-1]:
        end -= 1
    return tuple(a[:end])


def minus(a, b, p):
    return trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
                 for i in range(max(len(a), len(b)))])


def times(a, b, p):
    if not a or not b:
        return ()
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return trim([v % p for v in out])


def divmodp(a, b, p):
    if not b:
        raise ZeroDivisionError
    rem = list(a)
    quotient = [0]*max(0, len(a)-len(b)+1)
    leadinv = pow(b[-1], -1, p)
    while len(rem) >= len(b):
        shift = len(rem)-len(b)
        coeff = rem[-1]*leadinv % p
        quotient[shift] = coeff
        for j, c in enumerate(b):
            rem[shift+j] = (rem[shift+j]-coeff*c) % p
        while rem and rem[-1] == 0:
            rem.pop()
    return trim(quotient), tuple(rem)


def gcdp(a, b, p):
    while b:
        a, b = b, divmodp(a, b, p)[1]
    return times(a, (pow(a[-1], -1, p),), p) if a else ()


def powmodp(a, exponent, modulus, p):
    value = (1,)
    while exponent:
        if exponent & 1:
            value = divmodp(times(value, a, p), modulus, p)[1]
        a = divmodp(times(a, a, p), modulus, p)[1]
        exponent //= 2
    return value


def field_roots(poly, p, rng):
    """Distinct prime-field roots, randomized expected polynomial in degree/log p."""
    if not poly:
        raise ValueError("zero polynomial")
    if len(poly) == 1:
        return []
    if p == 2:
        return [x for x in range(2) if evaluate(poly, x, p) == 0]
    x = (0, 1)
    split = gcdp(poly, minus(powmodp(x, p, poly, p), x, p), p)
    def recurse(f):
        if len(f) == 1:
            return []
        if len(f) == 2:
            return [-f[0]*pow(f[1], -1, p) % p]
        while True:
            a = trim([rng.randrange(p) for _ in range(len(f)-1)])
            g = gcdp(f, minus(powmodp(a, (p-1)//2, f, p), (1,), p), p)
            if 1 < len(g) < len(f):
                return recurse(g) + recurse(divmodp(f, g, p)[0])
    return sorted(recurse(split))


def evaluate(poly, x, p):
    z = 0
    for c in reversed(poly):
        z = (z*x+c) % p
    return z


def pivot_minor(matrix, p):
    """Full-pivot Bareiss elimination. Last pivot equals the chosen ordered minor."""
    if not matrix:
        return [], [], (1,)
    a = [row[:] for row in matrix]
    n, m = len(a), len(a[0])
    row_ids, col_ids = list(range(n)), list(range(m))
    size, prev = 0, (1,)
    while size < min(n, m):
        s = size
        ij = next(((i, j) for i in range(s, n) for j in range(s, m)
                   if a[i][j]), None)
        if ij is None:
            break
        i, j = ij
        a[s], a[i] = a[i], a[s]
        row_ids[s], row_ids[i] = row_ids[i], row_ids[s]
        col_ids[s], col_ids[j] = col_ids[j], col_ids[s]
        for row in a:
            row[s], row[j] = row[j], row[s]
        pivot = a[s][s]
        for i in range(s+1, n):
            for j in range(s+1, m):
                num = minus(times(pivot, a[i][j], p), times(a[i][s], a[s][j], p), p)
                a[i][j], remainder = divmodp(num, prev, p)
                assert not remainder
        size += 1
        prev = pivot
    return row_ids[:size], col_ids[:size], prev


def moment(x, g, d, p):
    xp = [pow(x, j, p) for j in range(d+1)]
    return [c*v % p for c in [1]+list(g) for v in xp]


def push(row, dx, dg, d, p):
    h = d+1
    if d:
        translation = [[comb(j, u)*pow(dx, j-u, p) % p for u in range(j+1)]
                       for j in range(h)]
    else:
        translation = [[1]]
    blocks = [row[i:i+h] for i in range(0, len(row), h)]
    shifted = [[sum(a*b for a, b in zip(coeff, block)) % p for coeff in translation]
               for block in blocks]
    for i, value in enumerate(dg, 1):
        shifted[i] = [(a+value*b) % p for a, b in zip(shifted[i], shifted[0])]
    return [a for block in shifted for a in block]


def dag_span(layers, target_energy, d, p, m):
    width = (m+1)*(d+1)
    start = Span(p, width)
    start.add(moment(0, [0]*m, d, p))
    states = {0: start}
    for choices in layers:
        out = {}
        for energy, span in states.items():
            for digit, cost, dx, dg in choices:
                end = energy+cost
                if end > target_energy:
                    continue
                if end not in out:
                    out[end] = Span(p, width)
                for row in span.rows.values():
                    out[end].add(push(row, dx, dg, d, p))
        states = out
    return states.get(target_energy, Span(p, width))


def actual_words(layers, e, p, m):
    """Exhaustive audit only, no use in the acquisition."""
    words = []
    def walk(i, rem, x, g, digits):
        if i == len(layers):
            if rem == 0:
                words.append((x, tuple(g), tuple(digits)))
            return
        for digit, cost, dx, dg in layers[i]:
            if cost <= rem:
                walk(i+1, rem-cost, (x+dx) % p, [(a+b) % p for a,b in zip(g,dg)], digits+[digit])
    walk(0, e, 0, [0]*m, [])
    return words


def native(n, p, omega, e, side, exponents):
    assert pow(omega, n, p) == p-1
    sign = 1 if side == 0 else -1
    return [[(v, v*v, sign*v*pow(omega,j,p) % p,
              [sign*v*pow(omega,j*k,p) % p for k in exponents])
             for v in range(-isqrt(e), isqrt(e)+1)] for j in range(side,n,2)]


def acquire(left, right, e, f, p, m, d):
    data = dag_span(left, e, d, p, m)
    second = dag_span(right, f, d, p, m)
    for v in second.rows.values():
        data.add(v)
    identities = list(data.nullspace())
    qrows = [[trim(v[(i+1)*(d+1):(i+2)*(d+1)]) for i in range(m)]
             for v in identities]
    rows, cols, delta = pivot_minor(qrows, p)
    roots = field_roots(delta, p, Random(148763))
    assert len(delta)-1 <= len(cols)*d and len(roots) <= m*d
    return data, identities, qrows, rows, cols, delta, roots


def det(matrix, p):
    if not matrix:
        return (1,)
    rows, cols, value = pivot_minor(matrix, p)
    if len(cols) < len(matrix):
        return ()
    inversions = sum(a > b for seq in (rows, cols) for i,a in enumerate(seq) for b in seq[i+1:])
    return times(value, ((-1)**inversions % p,), p)


def pilot_space(qrows, rows, cols, m, p):
    """Compute the constant vectors in the rational row space by Cramer's rule."""
    base = [[qrows[i][j] for j in cols] for i in rows]
    delta = det(base, p)
    constraints = Span(p, m)
    for j in range(m):
        if j in cols:
            continue
        coeffs = [()]*m
        coeffs[j] = delta
        for k, c in enumerate(cols):
            replaced = [row[:] for row in base]
            for l, i in enumerate(rows):
                replaced[l][k] = qrows[i][j]
            coeffs[c] = minus((), det(replaced, p), p)
        for h in range(max(map(len, coeffs))):
            constraints.add([poly[h] if h < len(poly) else 0 for poly in coeffs])
    return list(constraints.nullspace())


def audit(left, right, e, f, p, m, d, show=True):
    data, ids, qrows, rows, cols, delta, roots = acquire(left,right,e,f,p,m,d)
    pilots = pilot_space(qrows, rows, cols, m, p)
    lo, hi = actual_words(left,e,p,m), actual_words(right,f,p,m)
    physical = Span(p, data.width)
    for x, g, w in lo+hi:
        physical.add(moment(x, g, d, p))
    assert physical.rows == data.rows
    rhs = defaultdict(list)
    for x, g, w in hi:
        rhs[x].append((g,w))
    assert [x for x in range(p) if not evaluate(delta, x, p)] == roots
    marked, actual = set(), set()
    for x, g, u in lo:
        for h, v in rhs[x]:
            actual.add(x)
            if any(sum(c*(a-b) for c,a,b in zip(theta,g,h)) % p for theta in pilots):
                marked.add(x)
    assert marked <= set(roots)
    if show:
        print(f"p={p} shell=({e},{f}) rows=({len(lo)},{len(hi)}) m={m} D={d} "
              f"rank_Q={len(cols)} constant_pilots={len(pilots)} degree={len(delta)-1} "
              f"roots={roots} shared={sorted(actual)} marked={sorted(marked)}")
    return roots, actual, marked, pilots


def trim_candidates(roots, pilots, qrows, p, m):
    kept = []
    for x in roots:
        value_rows = Span(p, m)
        for qrow in qrows:
            value_rows.add([evaluate(pol, x, p) for pol in qrow])
        if any(value_rows.add(theta) for theta in pilots):
            kept.append(x)
    return kept


def representative_words(layers, e, d, p, m):
    """Store only word witnesses of independent reachable moment vectors at each state."""
    width = (m+1)*(d+1)
    records = {0: [(0, (0,)*m, ())]}
    for layer in layers:
        kept, bases = {}, {}
        for a, words in records.items():
            for digit, cost, dx, dg in layer:
                end = a+cost
                if end > e:
                    continue
                if end not in bases:
                    bases[end] = Span(p,width)
                    kept[end] = []
                for x, g, w in words:
                    z = (x+dx) % p
                    h = tuple((v+b) % p for v,b in zip(g,dg))
                    if bases[end].add(moment(z,h,d,p)):
                        kept[end].append((z,h,w+(digit,)))
        records = kept
    return records.get(e, [])


def continued_laws(identities, qrows, rows, cols, d, p, pilots):
    base = [[qrows[i][j] for j in cols] for i in rows]
    delta = det(base,p)
    laws = []
    for theta in pilots:
        num = ()
        for l,i in enumerate(rows):
            replaced = base[:]
            replaced[l] = [trim([theta[j]]) for j in cols]
            coeff = det(replaced,p)
            num = minus(num,times(coeff,trim(identities[i][:d+1]),p),p)
        cancel = gcdp(num,delta,p)
        den = divmodp(delta,cancel,p)[0]
        num = divmodp(num,cancel,p)[0]
        laws.append((theta,num,den))
    return laws


def lift_exceptional_endpoints(left,right,e,f,p,m,d,data=None):
    if data is None:
        data = acquire(left,right,e,f,p,m,d)
    _, identities, qrows, rows, cols, delta, roots = data
    pilots = pilot_space(qrows,rows,cols,m,p)
    laws = continued_laws(identities,qrows,rows,cols,d,p,pilots)
    if not roots or not laws:
        return {}, {}
    # Multiplying each reduced-law residual by a locator on the other
    # roots isolates an endpoint at r. Only the common degree is needed:
    # evaluating the residual at an already verified r drops that factor.
    cap = len(roots)-2 + max(max(len(num),len(den)) for _,num,den in laws)
    found = []
    for dag,budget in ((left,e),(right,f)):
        out = {}
        for x,g,word in representative_words(dag,budget,cap,p,m):
            if x in roots and any(
                (evaluate(den,x,p)*sum(c*a for c,a in zip(theta,g))-evaluate(num,x,p)) % p
                for theta,num,den in laws
            ):
                out[x] = word
        found.append(out)
    return tuple(found)


def native_replay(n,p,omega,e,f,d,exponents, expected):
    left,right = [native(n,p,omega,v,i,exponents) for i,v in enumerate((e,f))]
    m = len(exponents)
    roots, actual, marked, pilots = audit(left,right,e,f,p,m,d)
    _, _, qrows, rows, cols, delta, roots_again = acquire(left,right,e,f,p,m,d)
    refined = trim_candidates(roots,pilots,qrows,p,m)
    assert marked <= set(refined) <= set(roots) and marked == actual == expected
    available = [representative_words(a,v,d,p,m) for a,v in zip((left,right),(e,f))]
    physical = {x for x,g,u in available[0]} & {x for x,h,v in available[1]} & set(refined)
    assert physical == actual
    for x in physical:
        u = next(w for z,g,w in available[0] if z==x)
        v = next(w for z,h,w in available[1] if z==x)
        w = tuple(j for pair in zip(u,v) for j in pair)
        assert sum(j*j for j in w)==e+f and sum(j*pow(omega,i,p) for i,j in enumerate(w))%p == 0
    # Independent unmarked joins verify all lower shells.
    for b in range(1,e+f):
        for lo in range(b+1):
            sides = [native(n,p,omega,c,i,()) for i,c in enumerate((lo,b-lo))]
            support = [{x for x,g,w in actual_words(a,c,p,0)} for a,c in zip(sides,(lo,b-lo))]
            assert support[0].isdisjoint(support[1])
    excL,excR = lift_exceptional_endpoints(left,right,e,f,p,m,d)
    assert actual <= set(excL) | set(excR)
    label_sizes = [len({x for x,g,w in actual_words(a,c,p,m)}) for a,c in zip((left,right),(e,f))]
    print(f"  distinct_labels={label_sizes} refined={refined}; verified witness labels={len(physical)}; minimum={e+f}; both_exceptions={len(actual & excL.keys() & excR.keys())}")


def synthetic_rail(length, side, p, exceptional):
    """Each lane consists of a disjoint affine interval plus one special path."""
    layers = []
    for i in range(length):
        dx, noise = 2**i, 3**i
        layers.append([(-1,0,0,(0,0)),(0,1,0,(0,0)),(1,1,dx,((dx+3*noise)%p,noise%p))])
    offset = side*2**length
    delta = side+1
    layers.append([(0,0,offset,(offset,0)),(1,length,exceptional,((exceptional+delta)%p,0))])
    return layers


def large_prime_control():
    p = 2**61-1
    length = 28
    r = 99887766554433
    left, right = [synthetic_rail(length,s,p,r) for s in range(2)]
    m,d = 2,2
    data, ids, qrows, rows, cols, delta, roots = acquire(left,right,length,length,p,m,d)
    pilots = pilot_space(qrows,rows,cols,m,p)
    assert len(pilots) == len(cols) == 1 and roots == [r]
    assert (3*pilots[0][0]+pilots[0][1]) % p == 0
    for dag in (left,right):
        reps = representative_words(dag,length,d,p,m)
        assert any(x == r and word == (-1,)*length+(1,) for x,g,word in reps)
    assert trim_candidates(roots,pilots,qrows,p,m) == [r]
    exc = lift_exceptional_endpoints(left,right,length,length,p,m,d)
    assert all(set(v)=={r} for v in exc)
    print(f"engineered p={p} distinct_keys_per_child={2**length+1} distinct_shared=1 "
          f"unsupplied_pilot={pilots[0]} target={roots} degree={len(delta)-1} true_lifts=2")


def randomized_checks():
    rng = Random(1406)
    for _ in range(50):
        p,m,d = 29,2,rng.randint(0,4)
        left,right = [],[]
        for dag in (left,right):
            for i in range(3):
                dag.append([(digit, digit*digit, rng.randrange(p),
                             tuple(rng.randrange(p) for j in range(m))) for digit in (-1,0,1)])
        audit(left,right,rng.randint(0,3),rng.randint(0,3),p,m,d,show=False)
    for p in (2, 3, 7, 17, 97):
        for _ in range(15):
            poly = trim([rng.randrange(p) for _ in range(9)])
            if poly:
                assert field_roots(poly,p,rng) == [x for x in range(p) if evaluate(poly,x,p) == 0]
    print("50 randomized DAGs and 75 polynomial root checks passed")


def main():
    native_replay(4,17,2,1,4,4,(3,),{1,4,13,16})
    native_replay(8,113,35,2,3,14,(3,5,7),{17,29,33,43,70,80,84,96})
    native_replay(8,97,8,1,3,10,(3,5,7),{1,22,33,47,50,64,75,96})
    native_replay(8,337,191,1,5,14,(3,5,7),{1,85,111,148,189,226,252,336})
    left,right = [native(8,97,8,v,i,(3,5,7)) for i,v in enumerate((1,3))]
    roots,actual,marked,pilots = audit(left,right,1,3,97,3,9)
    assert actual and not marked and not pilots
    large_prime_control()
    randomized_checks()


if __name__ == "__main__":
    main()
