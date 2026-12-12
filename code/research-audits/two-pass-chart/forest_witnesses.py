"""Private-schedule replay of sparse written/native witnesses, using exact integers.

Coordinates are in the systematic basis on the native side. This is the
existence/certificate stage: the schedules are deliberately available here.
Run with Python 3, without additional packages.
"""
from collections import Counter, defaultdict, deque
from math import gcd
from random import Random


def add(v, i, a):
    v[i] = v.get(i, 0) + a
    if not v[i]:
        del v[i]


def norm(v):
    return sum(abs(a) for a in v.values())


def apply_pass(v, schedule, inverse=False):
    v = dict(v)
    for i, j, sign in (schedule if inverse else reversed(schedule)):
        add(v, j, (-sign if inverse else sign) * v.get(i, 0))
    return v


def cut_forest(schedule, inverse, length):
    """Return first-cut (row,sign), before-cut prefixes, and the shared spill counts."""
    size = len(schedule)
    assert sorted(i for i, _, _ in schedule) == list(range(size))
    time = {i: t for t, (i, _, _) in enumerate(schedule)}
    path = [None] * size
    counts = Counter()
    # Dependencies in forward actions go to an earlier target, and vice versa.
    for i, j, sign in (reversed(schedule) if inverse else schedule):
        assert i != j and sign in (-1, 1)
        weight = -sign if inverse else sign
        later = time[j] > time[i]
        parent = j if inverse == later else None
        depth = 1 + path[parent][0] if parent is not None else 0
        path[i] = (depth, parent, j, weight)
        counts[depth % length] += 1
    residue = min(range(length), key=lambda a: (counts[a], a))
    cuts = {i for i in range(size) if path[i][0] % length == residue}
    assert len(cuts) <= size // length
    boundary, prefixes = [], []
    spills = Counter()
    for start in range(size):
        v = {}
        i, factor = start, 1
        while i not in cuts:
            _, parent, j, weight = path[i]
            add(v, i, factor)
            factor *= weight
            if parent is None:
                add(v, j, factor)  # can be shared, and can revisit an earlier vertex
                spills[j] += 1
                break
            i = parent
        else:
            boundary.append((i, factor))
        if len(boundary) == start:
            boundary.append(None)
        assert norm(v) <= length + 1
        prefixes.append(v)
    return boundary, prefixes, cuts, spills


def signed_circuit(active, edges, h, stop=3):
    """Find a kernel vector by peeling and combining two rooted signed walks."""
    adj = defaultdict(set)
    for e in active:
        for v, _ in edges[e]:
            adj[v].add(e)
    peel = deque(v for v in adj if len(adj[v]) <= stop)
    while peel:
        v = peel.popleft()
        while adj[v]:
            e = adj[v].pop()
            u = next(z for z, _ in edges[e] if z != v)
            adj[u].remove(e)
            if len(adj[u]) == stop:
                peel.append(u)
    live = [v for v, es in adj.items() if es]
    if not live:
        return None
    root = min(live)
    parent = {root: None}
    depth = {root: 0}
    seen = set()
    chords = []
    queue = deque([root])
    while queue and len(chords) < 2:
        v = queue.popleft()
        for e in sorted(adj[v]):
            if e in seen:
                continue
            seen.add(e)
            w = next(z for z, _ in edges[e] if z != v)
            if w in depth:
                chords.append(e)
                if len(chords) == 2:
                    break
            else:
                depth[w] = depth[v] + 1
                parent[w] = (v, e)
                queue.append(w)
    assert len(chords) == 2
    def walk(e):
        residual = {}
        coeffs = {e: 1}
        for v, sign in edges[e]:
            assert depth[v] <= h
            while v != root:
                u, tree = parent[v]
                signs = dict(edges[tree])
                z = -sign * signs[v]
                add(coeffs, tree, z)
                sign = z * signs[u]
                v = u
            add(residual, root, sign)
        return coeffs, residual.get(root, 0)
    first, a = walk(chords[0])
    if not a:
        return first
    second, b = walk(chords[1])
    if not b:
        return second
    assert abs(a) == abs(b) == 2
    for e, value in second.items():
        add(first, e, -(a // b) * value)
    assert norm(first) <= 4*h + 2 and max(map(abs,first.values())) <= 2
    return first


def combine(coeffs, columns):
    out = {}
    for e, a in coeffs.items():
        for i, b in columns[e].items():
            add(out, i, a*b)
    return out


def relation(coeffs, edges):
    out = {}
    for e, a in coeffs.items():
        for i, sign in edges[e]:
            add(out, i, a*sign)
    return out


def modrank(rows, p):
    pivots = {}
    for src in rows:
        v = dict(src)
        while v:
            i = min(v)
            if i not in pivots:
                unit = pow(v[i], -1, p)
                pivots[i] = {j: a*unit % p for j, a in v.items()}
                break
            mult = v[i]
            for j, a in pivots[i].items():
                c = (v.get(j, 0) - mult*a) % p
                if c:
                    v[j] = c
                elif j in v:
                    del v[j]
    return len(pivots)


def chart_witness(name, n, r, p1, p2):
    D = r*n
    length = 24*r
    b1, pre1, cuts1, spill1 = cut_forest(p1, False, length)
    b2, pre2, cuts2, spill2 = cut_forest(p2, True, length)
    edges = {}
    kernel = []
    active = set()
    for i, (v, w) in enumerate(zip(b1, b2)):
        rows = []
        if v is not None:
            rows.append(v)
        if w is not None:
            rows.append((w[0]+D, w[1]))
        if not rows:
            kernel.append(({i: 1}, i))
            continue
        if len(rows) == 1:
            rows.append((2*D, 1))
        edges[i] = rows
        active.add(i)
    # Integral ceil(log_3(2D+1)) via repeated tripling.
    horizon, power = 2, 1
    while power < 2*D+1:
        power *= 3
        horizon += 1
    while active:
        c = signed_circuit(active, edges, horizon)
        if c is None:
            break
        assert not relation(c, edges)
        pick = min(c, key=lambda i: (abs(c[i]), i))
        active.remove(pick)
        kernel.append((c, pick))
    rankbound = D-3*(len(cuts1)+len(cuts2)+1)
    assert len(kernel) >= rankbound
    assert rankbound > (r-1)*n
    us, ws = [], []
    used = set()
    for coeffs, pick in kernel:
        assert pick in coeffs and used.isdisjoint(coeffs)
        used.add(pick)
        u = combine(coeffs, pre1)
        w = combine(coeffs, pre2)
        assert u == apply_pass(coeffs, p1)
        assert w == apply_pass(coeffs, p2, inverse=True)
        assert u == apply_pass(apply_pass(w, p2), p1)
        assert max(norm(w), norm(u)) <= (length+1)*norm(coeffs)
        assert norm(coeffs) <= 4*horizon+2
        us.append(u)
        ws.append(w)
    # Additional independent modular rank certificates for both integer matrices.
    prime = 65537
    def redu(v):
        return {i:a % prime for i,a in v.items() if a % prime}
    assert modrank(map(redu, us), prime) == modrank(map(redu, ws), prime) == len(kernel)
    zeta = pow(3, (prime-1)//(2*n), prime)
    assert pow(zeta, n, prime) == prime-1
    def ev(v):
        out = {}
        for i, a in v.items():
            add(out, i//n, a*pow(zeta, i%n, prime))
        return redu(out)
    assert modrank(map(ev, us), prime) == r
    multispill = (max(spill1.values(), default=0), max(spill2.values(), default=0))
    print(f"{name:19} D={D:3} cuts={len(cuts1)},{len(cuts2)} rank={len(kernel)}/{D} "
          f"K-rank={r} max-middle/native/written={max(norm(c) for c,_ in kernel)}/"
          f"{max(map(norm, us))}/{max(map(norm, ws))} spill={multispill}")
    return multispill


def shuffled(D, rng):
    order = list(range(D))
    rng.shuffle(order)
    out = []
    for i in order:
        source = rng.randrange(D-1)
        out.append((i, source+(source>=i), rng.choice((-1,1))))
    return out


def dense_lane(n, rng):
    # This is the cycle/prefix family, with blue indices n,...,2n-1.
    first = [(n+i,i,1) for i in range(n)] + [
        (i,i-1 if i else 2*n-1,1) for i in range(n)]
    order = list(range(2*n))
    rng.shuffle(order)
    second = [(i, order[(k+1)%(2*n)], 1) for k,i in enumerate(order)]
    return first, second


def blue_distance(n, first, second):
    cols = []
    for i in range(n,2*n):
        v = apply_pass(apply_pass({i:1}, first, True), second, True)
        cols.append(sum(1 << j for j,a in v.items() if a%2))
    # Binary Gray traversal independently prices every nonzero blue message.
    word, best = 0, 2*n
    for k in range(1, 1<<n):
        word ^= cols[(k & -k).bit_length()-1]
        best = min(best, word.bit_count())
    return best


def main():
    # Two unbalanced digons (parallel pairs), connected by a bridge.
    example = {0:[(0,1),(1,1)], 1:[(0,1),(1,-1)],
               2:[(2,1),(3,1)], 3:[(2,1),(3,-1)], 4:[(0,1),(2,1)]}
    c = signed_circuit(set(example), example, 10, stop=1)
    assert c and not relation(c, example) and abs(c[4])==2
    print("signed handcuff: five edges, bridge multiplicity 2")
    rng = Random(6172026)
    for n,r in ((16,2),(32,3),(64,4)):
        chart_witness("arbitrary signed", n,r,shuffled(n*r,rng),shuffled(n*r,rng))
    p1,p2 = dense_lane(16,Random(38))
    print("cycle/prefix, n=16: minimum binary support over all 65535 blue words =",
          blue_distance(16,p1,p2))
    chart_witness("cycle/prefix small",16,2,p1,p2)
    p1,p2 = dense_lane(128,Random(38))
    chart_witness("cycle/prefix large",128,2,p1,p2)
    # Both involved transfer forests have a long chain and many terminal paths
    # ending at exactly the same spill coordinate. Inverse signs are mixed.
    D=256
    def chronic(i):
        return (i,i+1 if i<D//2 else 0, 1 if i%3 else -1)
    p2=[chronic(i) for i in range(D)]
    p1=list(reversed(p2))
    shared=chart_witness("shared spill",128,2,p1,p2)
    assert min(shared)>=100

if __name__ == '__main__':
    main()
