"""Recover a binary physical word by pricing distinct exceptional intersections.

The replay uses one balanced tree in the given leaf order. Its cached
conditional counts are signed sums of binary affine-flat indicators. It pays
for the compressed tables, the actual frontier products, all intersections,
and their containment comparisons. No bound on these costs is assumed.
"""

from collections import Counter, defaultdict, deque
from itertools import combinations

from affine_exception_join import Factor, satisfies
from affine_separator_compression import canonical, reduce_row
from affine_separator_tree import Factor as WeightedFactor
from affine_separator_tree import Solver, pullback
from quadratic_carry_readout import affine_space


class IntersectionCap(Exception):
    pass


def includes(outer, inner):
    return all(reduce_row(a, b, inner) == (0, 0) for a, b in outer)


def weighted_leaf(factor, base):
    # B^(1-success) is positive, even when its flat expansion has signs.
    terms = [(base, ())]
    for key, success in enumerate(factor.truth):
        if success:
            terms.append((1 - base, factor.pins(key)))
    readings = set(factor.readings)
    for entry in (*factor.positive, *factor.negative):
        readings.update(row for row, _ in entry)
    return WeightedFactor(tuple(sorted(readings)), terms)


class Strata:
    def __init__(self, dimension, factors, intersection_cap, table_rank_cap):
        self.n = dimension
        self.factors = tuple(factors)
        self.base = (1 << dimension) + 1
        self.work = Counter()
        self.entries = []
        for i, factor in enumerate(factors):
            if len(factor.truth) != 1 << len(factor.readings) or not set(factor.truth) <= {0, 1}:
                raise ValueError("A background must be a Boolean table on its stated readings")
            local = []
            for positive, entries in ((True, factor.positive), (False, factor.negative)):
                for equations in entries:
                    flat = canonical(equations)
                    if flat is None:
                        continue
                    for key, success in enumerate(factor.truth):
                        if success == positive and canonical(flat + factor.pins(key)) is not None:
                            raise ValueError("An exception has inconsistent polarity")
                    self.entries.append((i, positive, flat))
                    local.append(flat)
            if any(canonical(a + b) is not None for a, b in combinations(local, 2)):
                raise ValueError("Exceptions at the same factor must be disjoint")

        if intersection_cap < 1:
            raise IntersectionCap("The ambient space already exceeds the cap")
        # BFS gives a shortest list of original entries defining each flat.
        self.generators = {(): ()}
        queue = deque([()])
        while queue:
            flat = queue.popleft()
            for j, (_, _, entry) in enumerate(self.entries):
                self.work["intersection tests"] += 1
                child = canonical(flat + entry)
                if child is None or child in self.generators:
                    continue
                if len(self.generators) == intersection_cap:
                    raise IntersectionCap("Another distinct nonempty intersection exists")
                self.generators[child] = self.generators[flat] + (j,)
                queue.append(child)
        self.flats = sorted(self.generators, key=len, reverse=True)
        assert all(1 << len(gens) <= len(self.flats) for gens in self.generators.values())
        self.below = {
            f: [h for h in self.flats if len(h) > len(f) and includes(f, h)] for f in self.flats
        }
        self.positive_sites = {}
        for flat in self.flats:
            present = [(i, pos) for i, pos, entry in self.entries if includes(entry, flat)]
            self.positive_sites[flat] = len(present) if all(pos for _, pos in present) else None

        self.weighted = [weighted_leaf(f, self.base) for f in self.factors]
        self.tree = Solver(dimension, self.weighted, table_rank_cap)
        self.total = self.count((), 0)

    def on_flat(self, flat, pins, done, partial):
        current = canonical(pins + flat)
        if current is None:
            return 0
        marked = {self.entries[j][0] for j in self.generators[flat]}
        if partial:
            marked.add(done)
        sample = affine_space(self.n, current)[0]
        scalar = 1
        for factor in self.weighted[:done]:
            scalar *= factor.value(sample)
        groups = []
        duplicates = 0

        def frontier(node):
            nonlocal duplicates
            lo, hi = node.indices[0], node.indices[-1] + 1
            if hi <= done:
                return
            if lo >= done and not any(lo <= i < hi for i in marked):
                duplicates += len(node.space) - len(node.edge)
                groups.append([(w, pullback(eq, node.edge)) for w, eq in node.terms])
            elif node.factor is not None:
                groups.append(node.factor.terms)
            else:
                frontier(node.left)
                frontier(node.right)

        frontier(self.tree.root)
        self.work["max frontier groups"] = max(self.work["max frontier groups"], len(groups))
        terms = {current: scalar}
        for group in groups:
            merged = defaultdict(int)
            self.work["frontier term pairs"] += len(terms) * len(group)
            for cell, weight in terms.items():
                for coefficient, equations in group:
                    hit = canonical(cell + equations)
                    if hit is not None:
                        merged[hit] += weight * coefficient
            terms = {cell: weight for cell, weight in merged.items() if weight}
        mass = sum(weight << (self.n - len(cell)) for cell, weight in terms.items())
        quotient, remainder = divmod(mass, 1 << duplicates)
        if remainder or quotient < 0:
            raise ArithmeticError("Invalid multiplicity after restoring the physical coordinates")
        return quotient

    def count(self, pins, done, partial=False):
        self.work["physical price calls"] += 1
        exact = {}
        accepted = 0
        for flat in self.flats:
            value = self.on_flat(flat, pins, done, partial) - sum(
                exact[h] for h in self.below[flat]
            )
            if value < 0:
                raise ArithmeticError("Negative weight on an exact intersection stratum")
            exact[flat] = value
            failures_needed = self.positive_sites[flat]
            if failures_needed is not None:
                accepted += (value // self.base**failures_needed) % self.base
        return accepted

    def witness(self):
        if not self.total:
            return None
        pins = ()
        for i, factor in enumerate(self.weighted):
            for row in factor.readings:
                if reduce_row(row, 0, pins)[0] == 0:
                    continue
                trial = canonical(pins + ((row, 0),))
                bit = 0 if self.count(trial, i, partial=True) else 1
                pins = canonical(pins + ((row, bit),))
        word = affine_space(self.n, pins)[0]
        if not all(f.accepts(word) for f in self.factors):
            raise ArithmeticError("Recovered preimage fails its original Boolean factors")
        return word


def mixed_replay():
    factors = [
        Factor(
            (1, 2),
            (0, 0, 0, 1),
            positive=(((1, 0), (2, 1), (16, 1)), ((1, 1), (2, 0), (16, 0))),
            negative=(((1, 1), (2, 1), (32, 1)),),
        ),
        Factor(
            (4, 8),
            (0, 1, 1, 1),
            positive=(((4, 0), (8, 0), (16, 1)),),
            negative=(((4, 1), (8, 1), (32, 1)),),
        ),
    ]
    solver = Strata(6, factors, 32, 6)
    direct = [x for x in range(64) if all(f.accepts(x) for f in factors)]
    assert solver.total == len(direct) == 19 and solver.witness() in direct

    def uncorrected_weight(word):
        failures = 0
        for f in factors:
            key = sum(((row & word).bit_count() % 2) << j for j, row in enumerate(f.readings))
            failures += 1 - f.truth[key]
        return solver.base**failures

    for flat in solver.flats:
        expected = sum(uncorrected_weight(x) for x in range(64) if satisfies(x, flat))
        assert solver.on_flat(flat, (), 0, False) == expected
    empty = Strata(6, [*factors, Factor((), (0,))], 32, 6)
    assert empty.total == 0 and empty.witness() is None
    print(
        "Six bits: accepted, distinct intersections, work",
        solver.total,
        len(solver.flats),
        dict(solver.work),
    )


def overlap_replay(pairs=18):
    n = 2 + 2 * pairs
    u, v = 1, 2
    factors = []
    for j in range(pairs):
        x, y = 1 << (2 + 2 * j), 1 << (3 + 2 * j)
        # On u=1 the first test flips to true. On v=1 the second flips to false.
        first = tuple(int(not (k & 1) and bool(k & 6)) for k in range(8))
        second = tuple(int(bool(k & 1) or (k >> 1).bit_count() == 1) for k in range(8))
        factors.extend(
            (
                Factor((u, x, y), first, positive=(((u, 1),),)),
                Factor((v, x, y), second, negative=(((v, 1),),)),
            )
        )
    factors.append(Factor((u,), (0, 1)))
    solver = Strata(n, factors, 4, 6)
    assert len(solver.flats) == 4 and max(map(len, solver.generators.values())) == 2
    assert all(satisfies(u | v, e) for _, _, e in solver.entries)
    # Every solution uses all positive flips, avoids every negative flip,
    # and selects one bit per private pair.
    assert solver.total == 1 << pairs
    word = solver.witness()
    assert word is not None and word & u and not word & v
    assert all(((word >> (2 + 2 * j)) & 3) in (1, 2) for j in range(pairs))
    assert solver.tree.work["compiled nodes"] == len(factors) * 2 - 1
    print(
        "Overlapping entries, physical dimension, intersections, accepted, word",
        len(solver.entries),
        n,
        len(solver.flats),
        solver.total,
        word,
    )
    print("One cached tree", dict(solver.tree.work), "stratum prices", dict(solver.work))
    try:
        Strata(n, factors, 3, 6)
    except IntersectionCap:
        pass
    else:
        raise AssertionError("The undersized intersection cap should fail")


if __name__ == "__main__":
    mixed_replay()
    overlap_replay()
