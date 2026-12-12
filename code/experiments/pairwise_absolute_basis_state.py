"""Tree preparation from at most two coordinates per native rounded transfer.

Run python3 experiments/pairwise_absolute_basis_state.py. No source table
at the first edge stores all four local coordinates. Complete first keys
exist only in the tree sampler, physical decoder, and independent final audit.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import isqrt, prod

from absolute_affine_tower import (
    CHILD_WINDOW,
    OMEGA,
    ROOT_WINDOW,
    N,
    P,
    Transfers,
    certified_place,
    final_fiber,
    interleave,
    native_sum,
    norm,
    rounded,
    shell,
)


class PairTables:
    def __init__(self):
        self.cache = {}
        self.work = Counter()

    def table(self, e, offset, place, columns):
        # Physical powers have four fixed known coefficients. Project the
        # powers before the first DP state is constructed.
        assert len(columns) <= 2
        cache_key = (e, offset, place, columns)
        if cache_key in self.cache:
            return self.cache[cache_key]
        proj = (
            tuple(tuple(v[i] for i in columns) for v in place.basis)
            if columns
            else ((),) * 8
        )
        modulus = ROOT_WINDOW[0]
        states = {(0, 0, (0,) * len(columns))}
        for j, weights in enumerate(proj):
            coeff = rounded(pow(OMEGA, offset + 2 * j, P), ROOT_WINDOW)
            new = set()
            for old, r, reading in states:
                top = isqrt(e - old)
                for digit in range(-top, top + 1):
                    u = tuple(
                        (x + digit * y) % place.mod
                        for x, y in zip(reading, weights, strict=True)
                    )
                    new.add((old + digit * digit, (r + digit * coeff) % modulus, u))
                    self.work["projected DP transitions"] += 1
            states = new
            self.work["peak projected DP layer"] = max(
                self.work["peak projected DP layer"], len(states)
            )
        output = tuple((r, u) for grade, r, u in states if grade == e)
        self.cache[cache_key] = output
        self.work["projected DP tables"] += 1
        self.work["final projected records"] += len(output)
        return output

    def supports(self, e, el, place):
        er = e - el
        right = {r for r, _ in self.table(er, 1, place, ())}
        radius = e // 2
        sets = {}
        for size in (1, 2):
            for columns in combinations(range(4), size):
                occupied = set()
                for r, u in self.table(el, 0, place, columns):
                    for err in range(-radius, radius + 1):
                        self.work["separate projected counter probes"] += 1
                        if (err - r) % ROOT_WINDOW[0] in right:
                            occupied.add(u)
                            break
                sets[columns] = occupied
        return sets


def directed_trees():
    for root in range(4):
        for links in combinations(combinations(range(4), 2), 3):
            order = [root]
            arcs = []
            for i in order:
                for a, b in links:
                    if i == a or i == b:
                        j = b if i == a else a
                        if j not in order:
                            order.append(j)
                            arcs.append((i, j))
            if len(order) == 4:
                yield root, tuple(arcs)


TREES = tuple(directed_trees())
assert len(TREES) == 64


def design(sets, work):
    singleton = [[u for (u,) in sorted(sets[(i,)])] for i in range(4)]
    if any(not v for v in singleton):
        assert all(not s for s in sets.values())
        return None
    next_values = {}
    max_child = {}
    for i, j in combinations(range(4), 2):
        for u, v in ((i, j), (j, i)):
            table = defaultdict(list)
            for ai, aj in sorted(sets[(i, j)]):
                a, b = (ai, aj) if i == u else (aj, ai)
                table[a].append(b)
            assert set(table) == set(singleton[u])
            next_values[u, v] = table
            max_child[u, v] = max(map(len, table.values()))
    candidates = []
    for root, arcs in TREES:
        bound = len(singleton[root]) * prod(max_child[a] for a in arcs)
        candidates.append((bound, root, arcs))
    work["tree bounds compared"] += len(candidates)
    bound, root, arcs = min(candidates)
    independent = prod(map(len, singleton))
    return bound, root, arcs, singleton[root], next_values, independent


def full_keys(tree):
    bound, root, arcs, roots, choices, _ = tree
    reading = [0] * 4

    def visit(depth, denominator):
        if depth == len(arcs):
            assert denominator <= bound
            yield tuple(reading), denominator
            return
        u, v = arcs[depth]
        children = choices[u, v][reading[u]]
        for child in children:
            reading[v] = child
            yield from visit(depth + 1, denominator * len(children))

    for root_value in roots:
        reading[root] = root_value
        yield from visit(0, len(roots))


def complete_first(a, er, transfers):
    work = transfers.work
    rhs = (-native_sum(a, 0, 2)) % P
    target = rounded(rhs, CHILD_WINDOW) % CHILD_WINDOW[0]
    second = certified_place(4, max(er, 1))
    out = set()
    for ed in range(er + 1):
        ec = er - ed
        menu = transfers.source(
            transfers.table(4, ed, 3, 4, CHILD_WINDOW, second),
            transfers.table(4, ec, 1, 4, CHILD_WINDOW, None),
            CHILD_WINDOW,
            target,
            (er + 1) // 2,
        )
        for reading in menu:
            work["named second readings"] += 1
            d = second.decode(reading)
            if norm(d) == ed:
                work["exact final-fiber prices"] += 1
                out.update(final_fiber(a, d, ec, work))
    return out


def independent_audit(hist):
    examined = 0
    for e, el, place, sets, hits, key_probs, reported_mass in hist:
        reference = set()
        ref_keys = set()
        actual = {coords: set() for coords in sets}
        for a in shell(8, el):
            la = place.label(a)
            first_rounded = sum(
                x * rounded(pow(OMEGA, 2 * j, P), ROOT_WINDOW) for j, x in enumerate(a)
            )
            for b in shell(8, e - el):
                examined += 1
                right = sum(
                    x * rounded(pow(OMEGA, 2 * j + 1, P), ROOT_WINDOW)
                    for j, x in enumerate(b)
                )
                r = (first_rounded + right) % ROOT_WINDOW[0]
                hit = (native_sum(a, 0, 2) + native_sum(b, 1, 2)) % P == 0
                if 2 * min(r, ROOT_WINDOW[0] - r) <= e:
                    for coords, out in actual.items():
                        out.add(tuple(la[j] for j in coords))
                else:
                    assert not hit
                if hit:
                    ref_keys.add(la)
                    reference.add(interleave(a, b))
        assert actual == sets and reference == hits
        assert sum((key_probs[key] for key in ref_keys), Fraction(0)) == reported_mass
    return examined


def main():
    assert pow(OMEGA, N, P) == P - 1
    pair = PairTables()
    continuation = Transfers()
    work = Counter()
    history = []
    for e in range(1, N + 1):
        place = certified_place(8, e)
        arms = []
        # Choose all trees for this grade before any exact prime completion.
        for el in range(e + 1):
            sets = pair.supports(e, el, place)
            arms.append((el, sets, design(sets, work)))
        total = Fraction(0)
        occupied = 0
        for el, sets, tree in arms:
            hit_words = set()
            mass = Fraction(0)
            keys = {}
            verified = 0
            passing = 0
            worst = 0
            if tree:
                occupied += 1
                for reading, denom in full_keys(tree):
                    assert reading not in keys
                    keys[reading] = Fraction(1, denom)
                    worst = max(worst, denom)
                    work["actual first-key decodes"] += 1
                    a = place.decode(reading)
                    if norm(a) != el:
                        continue
                    passing += 1
                    work["first keys passed to affine continuation"] += 1
                    words = complete_first(a, e - el, continuation)
                    if words:
                        verified += 1
                        mass += keys[reading]
                        hit_words.update(words)
                assert sum(keys.values()) == 1
                print(
                    f"e={e} split=({el},{e - el}) root={tree[1]} edges={tree[2]} "
                    f"independent={tree[5]} bound={tree[0]} worst={worst} keys={len(keys)} "
                    f"physical firsts={passing} verified keys={verified} words={len(hit_words)} mass={mass}"
                )
            history.append((e, el, place, sets, hit_words, keys, mass))
            total += mass
        print(
            f"grade {e}: occupied first-key arms {occupied}/{e + 1}; "
            f"all-arm verified mass={total / (e + 1)}; "
            f"nonempty-arm verified mass={total / occupied if occupied else Fraction(0)}"
        )
        if total:
            break
    print("independent pair-table construction", dict(sorted(pair.work.items())))
    print("tree and first-read work", dict(sorted(work.items())))
    print("exact affine continuation", dict(sorted(continuation.work.items())))
    print("independent original physical pairs audited", independent_audit(history))


if __name__ == "__main__":
    main()
