"""Exact synthetic graph-lattice replay of package discovery and native-vector pricing.

Only the eight-column instance is handled by the subset-DP discovery. No supplied
budget, pair partition, target vector, or optimizing tree is passed to it.
Each column has an independent residue at its odd prime and modulo two by CRT.
The small checks share one F2^3 space; their price is an actual intersection size.
"""
from collections import Counter
from itertools import product
from math import isqrt, prod


def mersenne_prime(exponent):
    p = 2**exponent - 1
    s = 4
    for _ in range(exponent - 2):
        s = (s*s - 2) % p
    assert s == 0  # Lucas--Lehmer for the four prime exponents below
    return p


N = 8
ALL = (1 << N) - 1
pairs = [(0, 6), (3, 5), (1, 7), (2, 4)]
large_edges = [(u, v, mersenne_prime(d)) for (u, v), d in zip(pairs, [61, 89, 107, 127])]
small_edges = [(6, 3), (5, 1), (7, 2)]
moduli = [p for _, _, p in large_edges]
columns = [sum((i in edge) << j for j, edge in enumerate(small_edges)) for i in range(N)]


def sites(mask):
    return [i for i in range(N) if mask >> i & 1]


def binary_span(mask):
    values = {0}
    for i in sites(mask):
        values |= {x ^ columns[i] for x in values}
    return values



spans = [binary_span(s) for s in range(ALL + 1)]
interfaces = [sorted(spans[s] & spans[s ^ ALL]) for s in range(ALL + 1)]


def link_order(s):
    binary = len(interfaces[s])
    r1, r2, total = (len(spans[t]).bit_length() - 1 for t in [s, s ^ ALL, ALL])
    assert binary == 1 << (r1 + r2 - total)
    split = [p for i, j, p in large_edges if (s >> i ^ s >> j) & 1]
    return binary * prod(split)


orders = [link_order(s) for s in range(ALL + 1)]


def tree_dp(cost, maps=None):
    # Compare cardinalities, equivalently their base-two logarithms. When widths
    # tie, prefer smaller realized bags. All bag sizes use only the maps T(S).
    heights, bags, splits = {}, {}, {}
    count = 0
    for s in range(1, ALL + 1):
        if s & (s - 1) == 0:
            heights[s] = cost[s]
            bags[s] = (maps[s] if maps is not None else s).bit_count()
            splits[s] = None
            continue
        best = None
        left = (s - 1) & s
        while left:
            right = s ^ left
            if left < right:
                count += 1
                here = 0
                if maps is not None:
                    a, b = maps[left], maps[right]
                    assert not (a & b) and (a | b) & maps[s] == a | b
                    here = (maps[s] ^ (a | b)).bit_count()
                score = (max(cost[s], heights[left], heights[right]),
                         max(bags[left], bags[right], here),
                         max(left.bit_count(), right.bit_count()), left, right)
                if best is None or score < best:
                    best = score
            left = (left - 1) & s
        heights[s], bags[s], _, left, right = best
        splits[s] = (left, right)
    return heights[ALL], splits, count


def discover():
    # capacity c=1 bit per moved site, g(S)=min_T log2(|interface(T)|)+|S triangle T|
    close_orders, maps = [], []
    for s in range(ALL + 1):
        scores = [value << ((s ^ t).bit_count()) for t, value in enumerate(orders)]
        best = min(scores)
        candidates = [t for t, value in enumerate(scores) if value == best]
        t = min(candidates, key=int.bit_count)
        assert all(t & u == t for u in candidates)  # unique inclusion-minimal minimizer
        maps.append(t)
        close_orders.append(best)
    optimum, splits, tested = tree_dp(close_orders, maps)
    raw, _, raw_tested = tree_dp(orders)
    assert optimum == 4 and maps[ALL] == ALL and raw_tested == tested
    nodes = []

    def visit(s):
        children = splits[s] or ()
        for sub in children:
            visit(sub)
        t = maps[s]
        parts = [maps[u] for u in children]
        assert all(v & t == v for v in parts)
        assert len(parts) < 2 or not (parts[0] & parts[1])
        package = t ^ sum(parts)
        assert orders[t] == len(interfaces[t]) <= optimum
        nodes.append((s, t, children, package))

    visit(ALL)
    assert sum(pkg for _, _, _, pkg in nodes) == ALL
    assert max(pkg.bit_count() for _, _, _, pkg in nodes) <= 2
    print('discovery', {'input subsets': len(orders), 'distance comparisons': len(orders)**2,
          'unordered splits per DP': tested, 'ordinary best order': raw,
          'repaired best order': optimum, 'node count': len(nodes),
          'nonempty packages': [sites(pkg) for _, _, _, pkg in nodes if pkg],
          'interface sizes': [len(interfaces[t]) for _, t, _, _ in nodes]})
    return nodes


def bounded_sites(coords, weights, cap):
    def walk(index, energy, word):
        if index == len(coords):
            yield energy, tuple(word)
            return
        i = coords[index]
        radius = isqrt((cap-energy)//weights[i])
        for x in range(-radius, radius+1):
            word[i] = x
            yield from walk(index+1, energy + weights[i]*x*x, word)
        word[i] = 0
    yield from walk(0, 0, [0]*N)


def small_syndrome(word):
    out = 0
    for i, x in enumerate(word):
        if x % 2:
            out ^= columns[i]
    return out


def large_checks(word):
    return all((word[u]-word[v]) % p == 0 for u, v, p in large_edges)


def retain(table, key, energy, records):
    if key not in table or energy < table[key][0]:
        table[key] = energy, list(records)
    elif energy == table[key][0]:
        table[key][1].extend(records)


def price(nodes, weights):
    # The feasible all-ones word bounds every original and node enumeration.
    cap = sum(weights)
    tables, counter = {}, Counter()
    for s, t, children, pkg in nodes:
        counter['tree nodes'] += 1
        local = {}
        for q, v in bounded_sites(sites(pkg), weights, cap):
            counter['package sphere points'] += 1
            if large_checks(v):
                retain(local, (small_syndrome(v), any(v)), q, [v])
        counter['retained local flag-keys'] += len(local)
        out = {}
        child_entries = [list(tables[u].items()) for u in children]
        for key in interfaces[t]:
            for child_tuple in product(*child_entries):
                residual = key
                used, pre_cost = False, 0
                witnesses = []
                for (child_key, nz), (value, points) in child_tuple:
                    residual ^= child_key
                    used |= nz
                    pre_cost += value
                    witnesses.append(points)
                for active in [False, True]:
                    counter['local cost lookups'] += 1
                    entry = local.get((residual, active))
                    if entry is None or pre_cost+entry[0] > cap:
                        continue
                    counter['affordable combinations'] += 1
                    merged = (tuple(map(sum, zip(*items)))
                              for items in product(*witnesses, entry[1]))
                    retain(out, (key, used or active), pre_cost+entry[0], merged)
        tables[s] = out
    minimum, records = tables[ALL][(0, True)]
    assert len(records) == len(set(records)) and all(large_checks(z) and not small_syndrome(z) for z in records)
    audit = Counter()
    expected = set()
    best = cap+1
    for energy, word in bounded_sites(list(range(N)), weights, cap):
        audit['original sphere points'] += 1
        if energy and all((word[u]-word[v]) % p == 0 for u,v,p in large_edges) and all(
                (word[u]-word[v]) % 2 == 0 for u,v in small_edges):
            audit['genuine nonzero points through incumbent'] += 1
            if energy < best:
                expected, best = set(), energy
            if energy == best:
                expected.add(word)
    assert best == minimum and expected == set(records)
    print('metric', weights, {'incumbent': cap, 'minimum': minimum, 'minimizers': len(records),
          'example': sorted(records)[0], **counter, **audit})


if __name__ == '__main__':
    chosen = discover()
    price(chosen, [1]*N)
    price(chosen, [1, 2, 2, 1, 3, 3, 2, 2])
