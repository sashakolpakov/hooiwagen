"""Exact paired-chart Schur moments on one word in a cyclic product graph."""

from collections import Counter
from math import comb, gcd, isqrt, lcm

from congruence_dither_anchors import SplitBall
from determinant_slack_profile import exact_sqrt
from flint import fmpq_mat
from overflow_difference_jets import ChildMoments
from overflow_schur_cuts import submatrix
from overflow_vector_source import trace
from spectral_chart_priority import InputCharts, real_gram

EXPONENTS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
LOOKUP = {e: i for i, e in enumerate(EXPONENTS)}


def rational_line_lift(gram, data):
    column = next(j for j in range(data.n) if gram[j, j])
    values = [gram[i, column] for i in range(data.n)]
    denominator = lcm(*(int(value.q) for value in values))
    row = [int(value.p * (denominator // int(value.q))) for value in values]
    divisor = gcd(*row)
    primitive = tuple(value // divisor for value in row)
    residue = sum(a * b for a, b in zip(primitive, data.weights, strict=True)) % data.p
    if residue:
        primitive = tuple(data.p * value for value in primitive)
    cost = sum(value * value for value in primitive)
    squared_scale, remainder = divmod(data.grade, cost)
    scale = isqrt(squared_scale)
    if remainder or scale * scale != squared_scale:
        return None
    return tuple(scale * value for value in primitive)


def transform(rows, add_a, add_b):
    ac = [1, add_a, add_a * add_a]
    bc = [1, add_b, add_b * add_b]
    out = []
    for a, b in EXPONENTS:
        moved = [0] * len(rows[0])
        for i in range(a + 1):
            for j in range(b + 1):
                mult = comb(a, i) * comb(b, j) * ac[a - i] * bc[b - j]
                if mult:
                    for z, value in enumerate(rows[LOOKUP[i, j]]):
                        moved[z] += mult * value
        out.append(moved)
    return out


def add_record(dest, source):
    for l, r in zip(dest, source):
        for i, value in enumerate(r):
            l[i] += value


def move(rows, site, digit, error_a, error_b, size):
    shifted = transform(rows, error_a, error_b)
    if digit:
        for row in shifted:
            for j in range(size):
                cross = digit * row[1 + j]
                row[1 + size + site * size + j] = cross
                row[1 + size + j * size + site] = cross
            row[1 + site] = digit * row[0]
            row[1 + size + site * size + site] = digit * digit * row[0]
    return shifted


def simultaneous(data, shift, mode="both"):
    n = data.n
    indexed = []
    for arcs in data.edges:
        day = {}
        for source, destination, digit, error in arcs:
            lookup = day.setdefault(source, {})
            assert digit not in lookup
            lookup[digit] = (destination, error)
        indexed.append(day)
    root = (0, 0)
    target = dict(data.terminals)
    assert len(target) == len(data.terminals)
    backend = ChildMoments(n + 1, 0)
    origin = backend.origin(1)[0]
    initial = [origin] + [[0] * len(origin) for _ in EXPONENTS[1:]]
    # current A, current B, B shift start, A bridge, B bridge, B terminal
    states = {(root, q, q, None, None, None): initial for q in indexed[shift]}
    work = Counter()
    for site in range(n):
        nxt = {}
        second = (site + shift) % n
        sign = 1 if site + shift < n else -1
        for key, rows in states.items():
            a, b, start, bridge_a, bridge_b, end_b = key
            if site == data.layer:
                assert bridge_a is None
                bridge_a = a
            if second == data.layer:
                assert bridge_b is None
                bridge_b = b
            options_a = indexed[site].get(a, {})
            options_b = indexed[second].get(b, {})
            for digit, (new_a, error_a) in options_a.items():
                if sign * digit not in options_b:
                    continue
                new_b, error_b = options_b[sign * digit]
                remembered = end_b
                if second == n - 1:
                    if new_b not in target:
                        continue
                    remembered, new_b = new_b, root
                if site == n - 1 and (new_b != start or new_a not in target):
                    continue
                new_key = (new_a, new_b, start, bridge_a, bridge_b, remembered)
                advanced = move(rows, site, digit, error_a, error_b, n + 1)
                work["product_arc_updates"] += 1
                if new_key not in nxt:
                    nxt[new_key] = advanced
                else:
                    add_record(nxt[new_key], advanced)
        states = nxt
        work["peak_product_states"] = max(work["peak_product_states"], len(states))
    result = {}
    for (a, b, start, bridge_a, bridge_b, end_b), rows in states.items():
        assert b == start and end_b is not None
        name = (a, bridge_a, end_b, bridge_b) if mode == "both" else (a, end_b)
        correction = transform(rows, -target[a], -target[end_b])
        if name in result:
            add_record(result[name], correction)
        else:
            result[name] = correction
    return result, work


def lower_fit(rows, n, views):
    parts = EXPONENTS[: views + 1]
    size = n + 1
    g = fmpq_mat(
        [
            [
                rows[LOOKUP[a + x, b + y]][1 + size + i * size + j]
                for x, y in parts
                for j in range(size)
            ]
            for a, b in parts
            for i in range(size)
        ]
    )
    physical = list(range(n))
    nuisance = list(range(size, g.nrows()))
    block = submatrix(g, nuisance, nuisance)
    echelon, rank = block.rref()
    pivots = [
        nuisance[next(j for j in range(len(nuisance)) if echelon[i, j])]
        for i in range(rank)
    ]
    constant = submatrix(g, physical, physical)
    if not pivots:
        return constant
    coupling = submatrix(g, physical, pivots)
    return (
        constant - coupling * submatrix(g, pivots, pivots).inv() * coupling.transpose()
    )


def run():
    data = InputCharts(8, 337, 191, 6, 45)
    n = data.n
    print(f"original degree-one trace={float(2 * n * data.current[0]):.6f}")
    results = []
    for shift, mode in (
        (1, "both"),
        (2, "both"),
        (3, "both"),
        (4, "both"),
        (1, "terminal"),
        (2, "terminal"),
        (3, "terminal"),
        (4, "terminal"),
    ):
        cells, work = simultaneous(data, shift, mode)
        partial = fmpq_mat(n, n)
        joined = fmpq_mat(n, n)
        candidates = set()
        for rows in cells.values():
            partial += lower_fit(rows, n, 1)
            refined = lower_fit(rows, n, 2)
            joined += refined
            _, rank = refined.rref()
            if rank == 1:
                word = rational_line_lift(refined, data)
                if word is not None:
                    candidates.add(word)
        before = real_gram(partial)
        after = real_gram(joined)
        assert trace(joined) <= trace(partial)
        results.append((shift, candidates))
        print(
            f"shift={shift}, mode={mode}, charts={len(cells)}, paired records={sum(r[0][0] for r in cells.values())}"
        )
        print(
            f"  one-view trace after joint partition={float(trace(partial)):.6f}, "
            f"coupled trace={float(trace(joined)):.6f}, rank-one lifts={len(candidates)}"
        )
        print(
            f"  det/p: {float(exact_sqrt(data.norm_sq(before)) / data.p):.9f} -> "
            f"{float(exact_sqrt(data.norm_sq(after)) / data.p):.9f}, work={dict(work)}"
        )
    truth = {
        w
        for w in SplitBall(data.p, data.weights, data.grade).fiber(0, data.grade)
        if any(w)
    }
    assert len(truth) == 16
    assert all(candidates <= truth for _, candidates in results)
    assert any(candidates for _, candidates in results)
    print(
        f"independent shell audit: {len(truth)} native minima, "
        f"jointly acquired coverage {[(k, len(c)) for k, c in results]}"
    )


if __name__ == "__main__":
    run()
