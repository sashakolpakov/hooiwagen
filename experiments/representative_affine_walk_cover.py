"""Acquire affordable affine conductor lines from actual polynomial-evaluation representatives.

The signed graph and affine offset are controlled. Its physical lattice is the
original split prime ideal. The large graph is never expanded into its paths.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from flint import fmpq_mat
from sympy import Poly, QQ, symbols
from folded_anchor_windows import energy, evaluate
from hermitian_walk_lines import Basis
from native_failed_response import ball
from native_full_lane_join import kernel_incumbent


def features(point, field):
    a, b = point
    return field.one, a, b, a*a, a*b, b*b


class Reps:
    def __init__(self, field):
        self.field = field
        self.basis = Basis(field, 6)
        self.points = []
        self.count = 0

    def offer(self, point):
        if self.basis.add(features(point, self.field)):
            self.points.append(point)


def graph_representatives(n, field):
    y = field.unit
    # Native (2-X)(X²+X⁵), followed by contributions of
    # (2-X)(1-X²)h/2 with h_j=0 and h_j=+/-1 alternating cyclically.
    offset = (2*y-y**3, 2*y**2-y)
    layer = {(None, None): Reps(field)}
    layer[(None, None)].offer(offset)
    layer[(None, None)].count = 1
    stats = Counter()
    for j in range(n):
        delta = [field.zero, field.zero]
        for shift, coeff in enumerate((2, -1, -2, 1)):
            pos = j+shift
            delta[pos%2] += coeff*y**(pos//2)/2
        future = {}
        for (initial, previous), old in layer.items():
            for digit in (-1, 0, 1):
                if previous is not None and (previous == 0) == (digit == 0):
                    continue
                key = (digit if initial is None else initial, digit)
                if key not in future:
                    future[key] = Reps(field)
                state = future[key]
                state.count += old.count
                stats["edges"] += 1
                for a, b in old.points:
                    stats["transferred representatives"] += 1
                    state.offer((a+digit*delta[0], b+digit*delta[1]))
        layer = future
    result = Reps(field)
    for (first, last), state in layer.items():
        if (last == 0) != (-first == 0):
            result.count += state.count
            for point in state.points:
                stats["terminal offers"] += 1
                result.offer(point)
    assert result.count == 2**(1+n//2)
    return result, stats


def coeffs(value, m):
    data = tuple(Fraction(str(a)) for a in reversed(value.to_list()))
    return data+(Fraction(0),)*(m-len(data))


def physical(point, m):
    a, b = (coeffs(v,m) for v in point)
    return tuple(z for i in range(m) for z in (a[i], b[i]))


def affordable_line(p, q, m):
    # This particular hereditary decoder admits all points, and affine lines
    # with one coordinate equal to an integral shifted monomial times the
    # other plus integral offset. The cap on actual enumeration is tested below.
    for free in (0,1):
        fixed = 1-free
        if p[free] == q[free]:
            continue
        slope = (p[fixed]-q[fixed])/(p[free]-q[free])
        offset = p[fixed]-slope*p[free]
        mono = [(j,v) for j,v in enumerate(coeffs(slope,m)) if v]
        if len(mono) != 1 or mono[0][1].denominator != 1:
            continue
        values = coeffs(offset,m)
        if any(v.denominator != 1 for v in values):
            continue
        j,k = mono[0]
        return free,j,int(k),tuple(map(int,values))
    return None


def on_line(point, line):
    free,shift,k,c = line
    m = len(c)
    for i in range(m):
        dest = (i+shift)%m
        sign = 1 if i+shift < m else -1
        if point[2*dest+1-free] != c[dest]+k*sign*point[2*i+free]:
            return False
    return True


def price_line(line, n, prime, omega, cap, node_limit):
    free,shift,k,c = line
    m = n//2
    r = isqrt(cap)
    choices = []
    for i in range(m):
        dest = (i+shift)%m
        sign = 1 if i+shift < m else -1
        row = []
        for a in range(-r,r+1):
            b = c[dest]+sign*k*a
            if a*a+b*b <= cap:
                row.append((a,b,a*a+b*b))
        if not row:
            return set(), 0, 0
        choices.append(row)
    remaining = [0]*(m+1)
    for i in range(m-1,-1,-1):
        remaining[i] = remaining[i+1]+min(w for _,_,w in choices[i])
    if remaining[0] > cap:
        return set(), 0, 0
    # Integer energy alone gives the exact number of visits needed before
    # computing any full prime labels. A rejected high count leaves an unpriced flat.
    counts = {0:1}
    expected = 1
    work = 0
    for i, row in enumerate(choices):
        nxt = Counter()
        for e, mult in counts.items():
            for _,_,w in row:
                work += 1
                if e+w+remaining[i+1] <= cap:
                    nxt[e+w] += mult
        counts = nxt
        expected += sum(nxt.values())
    if expected > node_limit:
        return None, expected, work
    word = [0]*n
    hits = set()
    visits = 0

    def visit(i,spent):
        nonlocal visits
        visits += 1
        if i == m:
            if any(word) and evaluate(word,omega,prime)==0:
                hits.add(tuple(word))
            return
        dest = (i+shift)%m
        for a,b,w in choices[i]:
            if spent+w+remaining[i+1] <= cap:
                word[2*i+free],word[2*dest+1-free] = a,b
                visit(i+1,spent+w)

    visit(0,0)
    assert expected == visits
    return hits, visits, work


def simple_oracle(n):
    offset = [0]*n
    offset[2],offset[3],offset[5],offset[6] = 2,-1,2,-1
    for lane in (0,1):
        for signs in product((-1,1), repeat=n//2):
            h = [0]*n
            h[lane::2] = signs
            twice = [v-(h[i-2] if i>=2 else -h[i-2]) for i,v in enumerate(h)]
            assert all(v%2==0 for v in twice)
            t = [v//2 for v in twice]
            yield tuple(offset[i]+2*z-(t[i-1] if i else -t[-1]) for i,z in enumerate(t))


def genuine_path(word):
    """Invert the affine edge payload, then verify the signed cycle locally."""
    n = len(word)
    cols = (2,-1,-2,1)
    matrix = [[sum(c*(1 if j+a<n else -1) for a,c in enumerate(cols) if (j+a)%n==i)
               for i in range(n)] for j in range(n)]
    offset = [0]*n
    offset[2],offset[3],offset[5],offset[6] = 2,-1,2,-1
    values = (fmpq_mat([[2*(z-v) for z,v in zip(word,offset)]]) *
              fmpq_mat(matrix).inv()).entries()
    return (all(v in (-1,0,1) for v in values) and
            all((values[i]==0) != (values[(i+1)%n]==0) for i in range(n)))


def native_through_four(n,prime,omega):
    """Below five, a word is a lone doubled unit or at most four signed units."""
    weights = [pow(omega,i,prime) for i in range(n)]
    assert all((2*v)%prime for v in weights)
    half = defaultdict(list)
    half[0].append(())
    for k in (1,2):
        for sites in combinations(range(n),k):
            for signs in product((-1,1),repeat=k):
                label = sum(s*weights[i] for s,i in zip(signs,sites)) % prime
                half[label].append(tuple(zip(sites,signs)))
    hits = set()
    tests = 0
    for label, left in half.items():
        for a in left:
            sites = {i for i,_ in a}
            for b in half.get(-label%prime,()):
                tests += 1
                if (a or b) and not any(i in sites for i,_ in b):
                    hits.add(tuple(sorted(a+b)))
    return hits,sum(map(len,half.values())),tests


def run(n):
    prime = {16:65537,64:274177}[n]
    omega = 2
    assert pow(omega,n,prime)==prime-1
    cap = energy(kernel_incumbent(prime,[pow(omega,i,prime) for i in range(n)]))
    x = symbols('Y')
    m = n//2
    field = QQ.alg_field_from_poly(Poly(x**m+1,x),alias='Y')
    pool, stats = graph_representatives(n,field)
    representatives = tuple(physical(point,m) for point in pool.points)
    assert all(all(v.denominator==1 for v in p) for p in representatives)
    pair_flats = set()
    for p,q in combinations(pool.points,2):
        line = affordable_line(p,q,m)
        if line is not None:
            pair_flats.add(line)
    # All representative singletons pass the same test directly.
    hits = {tuple(map(int,word)) for word in representatives
            if 0<energy(word)<=cap and evaluate(word,omega,prime)==0}
    initial_hits = len(hits)
    cheap = []
    for line in sorted(pair_flats):
        result, visits, work = price_line(line,n,prime,omega,cap,10000)
        stats["count-DP proposals"] += work
        if result is not None:
            stats["affine enumeration visits"] += visits
            hits.update(result)
            cheap.append(line)
    # Each candidate is a single affine equation over F. Their product has
    # degree two. Vanishing on the retained evaluations certifies the whole DAG.
    pairs = list(combinations(cheap,2))
    covers = [pair for pair in pairs if all(any(on_line(p,line) for line in pair)
                                            for p in representatives)]
    assert covers
    assert all(evaluate(word,omega,prime)==0 and 0<energy(word)<=cap for word in hits)
    print('native',n,prime,omega,'cap',cap,'paths',pool.count,'representatives',len(representatives),
          'representative energies',[int(energy(p)) for p in representatives])
    print('singleton checks',len(representatives),'candidate pairs',len(list(combinations(pool.points,2))),
          'monomial direction lines',len(pair_flats),'affordable lines',len(cheap),
          'two-line tests',len(pairs),'successful covers',len(covers),'charged work',dict(stats))
    print('original hits in representatives',initial_hits,'in acquired flats',len(hits),
          'hit energies',dict(Counter(map(energy,hits))))
    source = tuple(sorted(w for w in hits if genuine_path(w)))
    inverse = {w:j for j,w in enumerate(source)}
    assert len(source)==2 and all(inverse[w]==j for j,w in enumerate(source))
    lower,records,tests = native_through_four(n,prime,omega)
    assert not lower and all(energy(w)==5 for w in source)
    print('verified graph words in the uniform rank/unrank source',len(source),
          'post-search native lower audit half records',records,'matches examined',tests)
    if n==16:
        physical_graph = set(simple_oracle(n))
        assert len(physical_graph)==pool.count
        assert all(evaluate(word,omega,prime)==0 and
                   any(on_line(word,line) for line in covers[0]) for word in physical_graph)
        attained = {w for w in physical_graph if 0<energy(w)<=cap}
        assert attained==hits and len(attained-set(representatives))>0
        identity=[[int(i==j) for j in range(n)] for i in range(n)]
        full,nodes=ball(identity,(0,)*n,Fraction(cap))
        native=[w for w in full if any(w) and evaluate(w,omega,prime)==0]
        assert min(map(energy,native))==min(map(energy,hits))
        print('post-search graph audit',len(physical_graph),'actual graph hits',len(attained),
              'absent from representatives',len(attained-set(representatives)),
              'original sphere nodes',nodes,'global first shell size',len(native))


if __name__ == '__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--degree',type=int,choices=(16,64),default=16)
    run(parser.parse_args().degree)
