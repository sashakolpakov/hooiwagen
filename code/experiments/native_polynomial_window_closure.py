"""Native grade search using separately priced rounded rows and Boolean elimination.

Usage: python3 experiments/native_polynomial_window_closure.py

The input determines all rounded rows and all maximum-digit arms before search.
The dynamic program retains a basis of attained quadratic feature vectors per
(energy, one rounded residue). Products and elimination take place over F_2,
with x_i^2=x_i. When the surviving monomials have their full multiplication border in the
written degree, joint binary eigenspaces list all possible assignments. The
affine flat is a measured fallback. The modulus 4n-1 was compared with other moduli on these fixtures while
designing the replay. A direct grade scan is competitive at these sizes. The separate
physical audit starts after the first certified grade has been found.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import isqrt
import json
from bisect import bisect_left


def positions(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


class Basis:
    def __init__(self):
        self.rows = {}

    def insert(self, v):
        while v:
            pivot = v.bit_length() - 1
            if pivot not in self.rows:
                self.rows[pivot] = v
                return True
            v ^= self.rows[pivot]
        return False

    def kernel(self, dimension):
        for free in range(dimension):
            if free in self.rows:
                continue
            v = 1 << free
            for pivot, r in sorted(self.rows.items()):
                if (v & r).bit_count() % 2:
                    v |= 1 << pivot
            yield v


def monomials(n, degree):
    return [sum(1 << i for i in subset)
            for k in range(degree + 1) for subset in combinations(range(n), k)]


class Features:
    def __init__(self, bits):
        self.bits = bits
        self.masks = monomials(bits, 3)
        self.index = {m: i for i, m in enumerate(self.masks)}
        self.n2 = 1 + bits + bits * (bits - 1) // 2
        self.linear_mask = (1 << (bits + 1)) - 1
        self.quadratic = lru_cache(maxsize=16384)(self.quadratic)

    def quadratic(self, code):
        select = list(positions(code))
        v = 1 | (code << 1)
        for i,j in combinations(select,2):
            v |= 1 << self.index[(1 << i) | (1 << j)]
        return v

    def variable_products(self, poly):
        terms = [self.masks[j] for j in positions(poly)]
        for i in range(self.bits):
            r = 0
            for m in terms:
                r ^= 1 << self.index[m | (1 << i)]
            yield r


def digit_code(x):
    return 2 * abs(x) - int(x > 0)


def decode(c, count, width):
    mask = (1 << width) - 1
    out = []
    for _ in range(count):
        v = c & mask
        out.append((v+1)//2 if v % 2 else -(v//2))
        c >>= width
    return tuple(out)


def rounded_window(n, p, omega, scale, modulus):
    # p odd, hence these exact nearest-integer lifts never hit a tie.
    return tuple((2 * modulus * ((scale * pow(omega, i, p)) % p) + p) // (2*p)
                 for i in range(n))


def passes(word, weights, modulus, grade):
    residue = sum(d * h for d, h in zip(word, weights)) % modulus
    return 2 * min(residue, modulus-residue) <= grade


def price(features, weights, modulus, grade, first, width, totals):
    # Each code in a state is an actual word prefix whose Veronese vector was
    # independent when inserted. Extending by one fixed digit acts linearly
    # on features, so these representatives span all extensions.
    layers = {(first*first, weights[0]*first % modulus): [0]}
    for i in range(1, len(weights)):
        target = {}
        for (used, residue), codes in layers.items():
            bound = min(first, isqrt(grade-used))
            for d in range(-bound, bound+1):
                use = used+d*d
                if use+(len(weights)-1-i)*first*first < grade:
                    continue
                r = (residue+weights[i]*d) % modulus
                key = use,r
                if key not in target:
                    target[key] = Basis(), []
                span, representatives = target[key]
                add = digit_code(d) << ((i-1)*width)
                for old in codes:
                    totals['DP feature insertions'] += 1
                    c = old | add
                    if span.insert(features.quadratic(c)):
                        representatives.append(c)
        totals['peak one-row states'] = max(totals['peak one-row states'], len(target))
        totals['peak representatives in one layer'] = max(
            totals['peak representatives in one layer'], sum(len(cs) for _,cs in target.values()))
        layers = {key: cs for key, (_,cs) in target.items()}
    lin, quad = Basis(), Basis()
    for (used,r), cs in layers.items():
        if used == grade and 2 * min(r,modulus-r) <= grade:
            for c in cs:
                totals['final representative reads'] += 1
                lin.insert(1 | (c<<1))
                quad.insert(features.quadratic(c))
    return lin, quad


def affine(equations, bits):
    """Return an origin and binary directions, or None on inconsistency."""
    lin = Basis()
    for p, r in equations.rows.items():
        if p <= bits:
            lin.insert(r)
    if 0 in lin.rows:
        return None
    def finish(v):
        for pivot, r in sorted(lin.rows.items()):
            if (v & r).bit_count() % 2:
                v ^= 1 << pivot
        return v >> 1
    return finish(1), [finish(1 << j) for j in range(1, bits+1) if j not in lin.rows]


def count_flat(f):
    return 0 if f is None else 1 << len(f[1])


def enumerate_flat(f):
    if f is None:
        return
    origin, directions = f
    point = origin
    yield point
    for i in range(1, 1 << len(directions)):
        point ^= directions[(i & -i).bit_length()-1]
        yield point


def border_candidates(features, closed, totals):
    """Return every possible Boolean point, or None if the cubic border fails.

    Evaluation at a true point restricts to a nonzero vector on the standard
    monomials (its constant is one). Each coordinate multiplication matrix
    acts on this evaluation vector by the associated bit. Kernels for zero
    and one intersect trivially, so at most dim(V) nonzero prefixes survive
    at any level, even without assuming the matrices commute.
    """
    standard = [j for j in range(len(features.masks)) if j not in closed.rows]
    if not standard:
        return [], 0
    if any(features.masks[j].bit_count()>2 for j in standard):
        return None, len(standard)
    compression = {j: 1 << t for t,j in enumerate(standard)}
    prefixes = [(0,Basis())]
    for i in range(features.bits):
        columns = []
        for j in standard:
            c = 1 << features.index[features.masks[j] | (1 << i)]
            # Reduce high pivots and compress unreduced columns.
            value = 0
            while c:
                pivot = c.bit_length()-1
                if pivot in closed.rows:
                    c ^= closed.rows[pivot]
                else:
                    c ^= 1 << pivot
                    value ^= compression[pivot]
            columns.append(value)
            totals['border normal forms'] += 1
        children = []
        for code, constraints in prefixes:
            for b in (0,1):
                totals['eigenspace branch tests'] += 1
                sub = Basis()
                sub.rows = constraints.rows.copy()
                for j,col in enumerate(columns):
                    sub.insert(col ^ (b << j))
                    if len(sub.rows)==len(standard):
                        break
                if len(sub.rows)<len(standard):
                    children.append((code | (b << i),sub))
        assert sum(len(standard)-len(c.rows) for _,c in children) <= len(standard)
        prefixes = children
    return [k for k,_ in prefixes],len(standard)


def run_arm(n, p, omega, grade, first, windows, totals):
    width = (2*first).bit_length()
    features = Features((n-1)*width)
    linear, quadratic = Basis(), Basis()
    for weights, modulus in windows:
        l, q = price(features, weights, modulus, grade, first, width, totals)
        totals['one-row DP calls'] += 1
        for eq in l.kernel(1+features.bits):
            linear.insert(eq)
        for eq in q.kernel(features.n2):
            quadratic.insert(eq)
    linear_flat = count_flat(affine(linear,features.bits))
    prior_flat = count_flat(affine(quadratic,features.bits))
    standard2 = [j for j in range(features.n2) if j not in quadratic.rows]
    preclosure_border = all(features.masks[j].bit_count()<=1 for j in standard2)
    pooled_rows = list(quadratic.rows.values())
    closed = Basis()
    for eq in pooled_rows:
        closed.insert(eq)
    # A cubic elimination can uncover new quadratics. Multiply each newly
    # independent low-degree consequence, then repeat until the degree-three
    # space stops growing. For this monomial order, the rows with low pivots
    # are a basis of all degree-at-most-two elements in the current space.
    multiplied = Basis()
    starts = 0
    while True:
        generators = [g for p,g in closed.rows.items()
                      if p < features.n2 and multiplied.insert(g)]
        if not generators:
            break
        for eq in generators:
            for mult in features.variable_products(eq):
                totals['Macaulay product rows'] += 1
                closed.insert(mult)
        starts += 1
    totals['maximum closure rounds'] = max(totals['maximum closure rounds'],starts)
    flat = affine(closed,features.bits)
    hits = []
    survivors = 0
    candidates,border_rank = border_candidates(features,closed,totals)
    has_border = candidates is not None
    if not has_border:
        candidates = enumerate_flat(flat)
        totals['arms using affine fallback'] += 1
    for code in candidates:
        totals['enumerated assignments'] += 1
        quad = features.quadratic(code)
        if any((eq & quad).bit_count() % 2 for eq in pooled_rows):
            continue
        x = (first,) + decode(code,n-1,width)
        if max(map(abs,x))>first or sum(v*v for v in x)!=grade:
            continue
        survivors += 1
        totals['original prime checks'] += 1
        if sum(v*pow(omega,i,p) for i,v in enumerate(x)) % p == 0:
            hits.append(x)
    return {'grade':grade,'first':first,'bits':features.bits,'linear assignments':linear_flat,
            'pooled assignments':prior_flat,'closed assignments':count_flat(flat),
            'preclosure complete quadratic border':preclosure_border,
            'closed system rank':len(closed.rows),'complete border':has_border,
            'border dimension':border_rank,'verified physically':survivors},hits


def oriented_shell(n, grade, first):
    def visit(word, remaining):
        if len(word) == n:
            if remaining == 0:
                yield word
            return
        rad = min(first, isqrt(remaining))
        for v in range(-rad,rad+1):
            if remaining-v*v <= (n-len(word)-1)*first*first:
                yield from visit(word+(v,),remaining-v*v)
    yield from visit((first,),grade-first*first)


def rotations(x):
    for _ in x:
        yield x
        yield tuple(-a for a in x)
        x = (-x[-1],)+x[:-1]


def replay(n,p,omega):
    assert pow(omega,n,p)==p-1
    cap = n+8
    modulus = 4*n-1
    windows = [(rounded_window(n,p,omega,s,modulus),modulus) for s in range(1,n+1)]
    totals = Counter()
    history, hits = [], []
    for grade in range(1,cap+1):
        for first in range(1,isqrt(grade)+1):
            if grade <= n*first*first:
                stats, words = run_arm(n,p,omega,grade,first,windows,totals)
                history.append(stats)
                hits.extend(words)
        if hits:
            break
    if not hits:
        raise RuntimeError("no certified occupied grade within the predeclared cap")
    # The physical preparation list is materialized and sorted immediately,
    # before auditing the shell. A uniform index prepares one physical word,
    # and binary search on the word recovers the input index for erasure.
    full = sorted({z for x in hits for z in rotations(x)})
    for j,word in enumerate(full):
        assert bisect_left(full,word)==j
        assert sum(v*v for v in word)==grade
        assert sum(v*pow(omega,i,p) for i,v in enumerate(word))%p==0
    # Independent original-word enumeration and direct joint-table control.
    audit = Counter()
    original = set()
    for stats in history:
        e,first = stats['grade'],stats['first']
        sizes = [0]*len(windows)
        common = 0
        for x in oriented_shell(n,e,first):
            audit['oriented physical grade words'] += 1
            flags = [passes(x,w,m,e) for w,m in windows]
            audit['direct individual window tests'] += len(flags)
            for i,ok in enumerate(flags):
                sizes[i] += ok
            common += all(flags)
            if sum(v*pow(omega,i,p) for i,v in enumerate(x)) % p == 0:
                assert all(flags)
                original.add(x)
        stats['min/max one-window population']=[min(sizes),max(sizes)]
        stats['direct joint population']=common
    assert original == set(hits)
    assert {word for x in original for word in rotations(x)}==set(full)
    assert all(stats['linear assignments']>=stats['pooled assignments']>=stats['closed assignments']
               for stats in history)
    return {'input':[n,p,omega],'cap':cap,'q':modulus,'scales':list(range(1,n+1)),
            'DP and solver':dict(totals),'per_arm':history,
            'total_affine_candidates':[sum(s[k] for s in history)
                                       for k in ('linear assignments','pooled assignments','closed assignments')],
            'answer':{'minimum':grade,'oriented_hits':len(hits),
                      'physical_minima':len(full),
                      'uniform physical mass per word':f'1/{len(full)}','one':hits[0]},'independent audit':dict(audit)}


if __name__ == '__main__':
    for case in [(4,41,3),(8,113,35),(8,337,191)]:
        print(json.dumps(replay(*case),sort_keys=True))
