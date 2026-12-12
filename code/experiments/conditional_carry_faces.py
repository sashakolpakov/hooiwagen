"""Recover native affine completions by exact conditional path faces."""

from itertools import combinations
from math import gcd, isqrt, lcm

from flint import fmpz_mat
from relative_carry_affine import select_pair
from relative_carry_collisions import physical_shell, relative_rows


def layered(rows, target, indices, modulus, cap, orientation, base=None):
    n = len(rows[0])
    init = (0,) + (0,) * len(indices)
    edges = []
    frontier = {init}
    for j in range(n):
        layer = []
        nxt = set()
        for src in sorted(frontier):
            b, *residues = src
            radius = isqrt(cap - b)
            for a in range(1 if j == orientation else -radius, radius + 1):
                if base is not None and (b, a) not in base[j]:
                    continue
                dst = (
                    b + a * a,
                    *[
                        (v + a * rows[i][j]) % modulus
                        for i, v in zip(indices, residues)
                    ],
                )
                nxt.add(dst)
                layer.append((src, dst, a))
        frontier = nxt
        edges.append(layer)
    good = {
        z
        for z in frontier
        if z[0] > 0 and list(z[1:]) == [target[i] % modulus for i in indices]
    }
    for j in range(n - 1, -1, -1):
        edges[j] = [k for k in edges[j] if k[1] in good]
        good = {k[0] for k in edges[j]}
    return init, edges


def summaries(init, edges, rows):
    d = len(rows)
    dp = {init: (1, [0] * d)}
    for j, layer in enumerate(edges):
        nd = {}
        for u, v, a in layer:
            if u not in dp:
                continue
            count, sums = dp[u]
            old_count, row_sums = nd.setdefault(v, (0, [0] * d))
            for i, row in enumerate(rows):
                row_sums[i] += sums[i] + count * a * row[j]
            nd[v] = (old_count + count, row_sums)
        dp = nd
    return sum(c for c, _ in dp.values()), [
        sum(s[i] for _, s in dp.values()) for i in range(d)
    ]


def priced(init, edges, rows, normal, restrict=False):
    n = len(edges)
    coord = [sum(a * row[j] for a, row in zip(normal, rows)) for j in range(n)]
    dists = [{init: 0}]
    refs = {init: ()}
    for j, layer in enumerate(edges):
        new = {}
        back = {}
        for u, v, a in layer:
            if u not in dists[-1]:
                continue
            cost = dists[-1][u] + coord[j] * a
            if v not in new or cost < new[v]:
                new[v] = cost
                back[v] = (*refs[u], a)
        dists.append(new)
        refs = back
    value = min(dists[-1].values())
    terminals = {t for t, c in dists[-1].items() if c == value}
    word = refs[min(terminals)]
    if restrict:
        for j in range(n - 1, -1, -1):
            edges[j] = [
                (u, v, a)
                for u, v, a in edges[j]
                if u in dists[j]
                and v in terminals
                and dists[j][u] + a * coord[j] == dists[j + 1][v]
            ]
            terminals = {u for u, _, _ in edges[j]}
    return value, word


def exact_vertex_normal(bias, seen):
    d = len(bias)
    zero = (0,) * d
    rows = [([-int(i == j) for i in range(d)], 1) for j in range(d)]
    rows += [([int(i == j) for i in range(d)], 1) for j in range(d)]
    rows += [([-r for r in residual], 0) for residual in seen]
    best_num, best_den, best = 0, 1, zero
    # Search vertices of the cube clipped by the currently priced constraints.
    for ix in combinations(range(len(rows)), d):
        A = fmpz_mat([rows[i][0] for i in ix])
        det = int(A.det())
        if det == 0:
            continue
        z = A.solve(fmpz_mat([[rows[i][1]] for i in ix]))
        den = lcm(*(int(value.denominator) for value in z.entries()))
        y = tuple(int(value * den) for value in z.entries())
        num = sum(b * v for b, v in zip(bias, y))
        if num * best_den <= best_num * den:
            continue
        if max(abs(v) for v in y) > den or any(
            sum(b * v for b, v in zip(r, y)) < 0 for r in seen
        ):
            continue
        best_num, best_den, best = num, den, y
    g = gcd(*best)
    return tuple(i // g for i in best) if g else best


def learn_face(rows, target, indices, modulus, cap, orientation, base=None, full=False):
    init, edges = layered(rows, target, indices, modulus, cap, orientation, base)
    cuts = []
    queries = 0
    count, sums = summaries(init, edges, rows)
    initial = count
    if not count:
        return initial, count, queries, cuts, edges
    while True:
        bias = [a - count * t for a, t in zip(sums, target)]
        seen = []
        found = False
        # Six exact proposals per face for selection. The separate audit
        # completes the cutting-plane LP on these small instances.
        budget = 64 if full else 6
        for _ in range(budget):
            nrm = exact_vertex_normal(bias, seen)
            if sum(nv * b for nv, b in zip(nrm, bias)) <= 0:
                break
            _, word = priced(init, edges, rows, nrm)
            queries += 1
            residual = [
                sum(a * v for a, v in zip(row, word)) - t
                for row, t in zip(rows, target)
            ]
            score = sum(nv * v for nv, v in zip(nrm, residual))
            if score < 0:
                assert residual not in seen
                seen.append(residual)
                continue
            cuts.append((tuple(nrm), score))
            if score > 0:
                return initial, 0, queries, cuts, []
            priced(init, edges, rows, nrm, True)
            old = count
            count, sums = summaries(init, edges, rows)
            assert 0 < count < old
            found = True
            break
        else:
            assert not full, "exact comparison exceeded its replay budget"
        if not found:
            return initial, count, queries, cuts, edges


def list_paths(init, edges, cap):
    paths = {init: [()]}
    for layer in edges:
        nxt = {}
        for u, v, a in layer:
            for path in paths.get(u, ()):
                nxt.setdefault(v, []).append((*path, a))
        paths = nxt
        assert sum(len(value) for value in paths.values()) <= cap
    return [x for collection in paths.values() for x in collection]


def feedback(rows, target, cap, pivot, moduli):
    init, edges = layered(rows, target, (), 1, cap, pivot)
    base = [{(u[0], a) for u, v, a in layer} for layer in edges]
    probes = total_queries = trims = erased = 0
    while True:
        changed = False
        for modulus in moduli:
            for j in range(len(rows)):
                _, cnt, qn, cuts, sub = learn_face(
                    rows, target, (j,), modulus, cap, pivot, base
                )
                probes += 1
                total_queries += qn
                trims += sum(score == 0 for _, score in cuts)
                if cnt <= 2:
                    paths = list_paths((0, 0), sub, cnt) if cnt else []
                    return paths, (probes, total_queries, trims, erased)
                projection = [{(u[0], a) for u, v, a in layer} for layer in sub]
                new = [v & w for v, w in zip(base, projection)]
                loss = sum(len(v) - len(w) for v, w in zip(base, new))
                if loss:
                    changed = True
                    erased += loss
                    base = new
                    init, edges = layered(rows, target, (), 1, cap, pivot, base)
                    remaining, _ = summaries(init, edges, rows)
                    if remaining <= 2:
                        paths = list_paths(init, edges, remaining) if remaining else []
                        return paths, (probes, total_queries, trims, erased)
        if not changed:
            raise AssertionError("the base graph stopped shrinking above the cap")


def exhaust_pinned_edges(rows, target, cap, pivot):
    init, graph = layered(rows, target, (), 1, cap, pivot)
    base = [{(u[0], a) for u, _, a in layer} for layer in graph]
    initial, _ = summaries(init, graph, rows)
    layer_order = sorted(
        range(len(base)), key=lambda j: (abs(2 * j + 1 - len(base)), j)
    )
    words = set()
    probes = separations = trims = deletions = literal = 0
    while True:
        changed = False
        for j in layer_order:
            for edge in sorted(base[j]):
                pinned = list(base)
                pinned[j] = {edge}
                _, count, query_count, cuts, sub = learn_face(
                    rows, target, (), 1, cap, pivot, pinned
                )
                probes += 1
                separations += query_count
                trims += sum(score == 0 for _, score in cuts)
                if count > 2:
                    continue
                paths = list_paths(init, sub, count) if count else []
                literal += len(paths)
                assert len(paths) == count
                for x in paths:
                    if all(
                        sum(a * v for a, v in zip(row, x)) == t
                        for row, t in zip(rows, target)
                    ):
                        words.add(x)
                # Every real solution through this edge has been explicitly priced.
                base[j].remove(edge)
                deletions += 1
                changed = True
            init, graph = layered(rows, target, (), 1, cap, pivot, base)
            remaining, _ = summaries(init, graph, rows)
            if not remaining:
                return words, (initial, probes, separations, trims, deletions, literal)
            base = [{(u[0], a) for u, _, a in layer} for layer in graph]
        if not changed:
            raise AssertionError("unresolved physical pin in finite replay")


def main():
    p, n, omega, bound = 337, 8, 191, 6
    moduli = (5, 7, 11, 13, 17, 19)
    scales = select_pair(n, 4, p, omega, bound)
    verified = set()
    total_cost = [0, 0, 0, 0]
    for scale in scales:
        rows = relative_rows(scale, n, 4, p, omega)
        for pivot in (0, 1, None):
            target = [p if pivot is None else 0, 0, 0, 0]
            paths, cost = feedback(rows, target, bound, pivot, moduli)
            words = [
                x
                for x in paths
                if all(
                    sum(a * v for a, v in zip(row, x)) == t
                    for row, t in zip(rows, target)
                )
            ]
            for x in words:
                assert 0 < sum(a * a for a in x) <= bound
                assert sum(v * pow(omega, i, p) for i, v in enumerate(x)) % p == 0
            verified.update(words)
            total_cost = [a + b for a, b in zip(total_cost, cost)]
            print(
                "scale, positive-site guard, probes, separator prices, face trims, erased base edges, final paths, verified",
                scale,
                pivot,
                *cost,
                len(paths),
                len(words),
            )

    assert len(verified) == 4 and min(sum(a * a for a in x) for x in verified) == bound
    rotations = set()
    for x in verified:
        for _ in range(2 * n):
            rotations.add(x)
            x = (-x[-1], *x[:-1])
    physical = {
        x
        for e in range(1, bound + 1)
        for x in physical_shell(n, e)
        if sum(v * pow(omega, i, p) for i, v in enumerate(x)) % p == 0
    }
    assert rotations == physical and len(physical) == 16
    print(
        "total costs",
        total_cost,
        "minimum",
        bound,
        "rotated physical minima",
        len(rotations),
    )
    pinned_words = set()
    for scale in scales:
        rows = relative_rows(scale, n, 4, p, omega)
        for pivot in (0, 1, None):
            target = [p if pivot is None else 0, 0, 0, 0]
            words, costs = exhaust_pinned_edges(rows, target, bound, pivot)
            print(
                "counter-free edge exhaustion: scale, positive site, initial paths, probes, separations, trims, exhausted edges, literal paths, solutions",
                scale,
                pivot,
                *costs,
                len(words),
            )
            pinned_words.update(words)
    assert pinned_words == verified
    for scale, last_modulus in [(scales[0], 13), (scales[1], 7)]:
        rows = relative_rows(scale, n, 4, p, omega)
        standalone = []
        for modulus in moduli:
            if modulus > last_modulus:
                continue
            for j in range(len(rows)):
                _, count, queries, cuts, _ = learn_face(
                    rows, [p, 0, 0, 0], (j,), modulus, bound, None, full=True
                )
                standalone.append(
                    (count, queries, sum(score == 0 for _, score in cuts))
                )
        print(
            "standalone scale, tested charts, minimum complete-face count, total separator prices, trims",
            scale,
            len(standalone),
            min(t[0] for t in standalone),
            sum(t[1] for t in standalone),
            sum(t[2] for t in standalone),
        )


if __name__ == "__main__":
    main()
