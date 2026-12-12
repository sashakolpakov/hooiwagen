"""Find every native word through seven using lower-grade Boolean half queries."""

from collections import Counter
from itertools import combinations, product
from math import comb, isqrt


def signed_subsets(degree, size, roots, prime, pinned=False):
    """Codes i and i+degree denote opposite unit digits at physical site i."""
    sites = range(1 if pinned else 0, degree)
    for chosen in combinations(sites, size - int(pinned)):
        for signs in product((0, degree), repeat=len(chosen)):
            word = tuple(j + s for j, s in zip(chosen, signs))
            if pinned:
                word = (0,) + word
            yield word, sum(roots[j] for j in word) % prime


def rotate_codes(word, step, period):
    return tuple(sorted((j + step) % period for j in word))


def sparse_canonical(word, period):
    if not word:
        return ()
    return min(rotate_codes(word, -j, period) for j in word)


def signed_rotations(word):
    for _ in word:
        yield word
        yield tuple(-v for v in word)
        word = (-word[-1],) + word[:-1]


def components(edges, edge_size):
    if edge_size == 1:
        return [set().union(*edges)]
    parts = []
    for edge in edges:
        component = set(edge)
        keep = []
        for old in parts:
            if component.isdisjoint(old):
                keep.append(old)
            else:
                component.update(old)
        parts = keep + [component]
    return parts


def surviving_supports(edges, size, edge_size, stats):
    if not edges:
        return
    stats["nonempty graphs"] += 1
    threshold = comb(size - 1, edge_size - 1)
    while edges:
        degrees = Counter(j for edge in edges for j in edge)
        weak = {j for j, count in degrees.items() if count < threshold}
        if not weak:
            break
        edges = {edge for edge in edges if weak.isdisjoint(edge)}
    if not edges:
        return
    for block in components(edges, edge_size):
        for support in combinations(sorted(block), size):
            stats["tuples in components"] += 1
            if all(edge in edges for edge in combinations(support, edge_size)):
                yield support


class Replay:
    def __init__(self, n, prime, omega):
        self.n, self.p, self.omega = n, prime, omega
        self.m = n // 2
        assert pow(omega, n, prime) == prime - 1 and n & (n - 1) == 0
        self.h = [pow(omega, 2 * j, prime) for j in range(2 * self.m)]
        self.physical_row = [pow(omega, j, prime) for j in range(n)]
        self.opposite = pow(-omega, -1, prime)
        self.stats = Counter()
        self.queries = Counter()
        self.answers = set()
        self.unit_splits = Counter()
        self.double_splits = Counter()
        self.classes = [[] for _ in range(4)]
        self.full = [set() for _ in range(4)]
        self.zero_slot = [set() for _ in range(4)]
        self.options = {}
        for size in range(4):
            words = list(signed_subsets(self.m, size, self.h, prime))
            self.options[size, False] = words
            for word, residue in words:
                self.full[size].add(residue)
                if all(j % self.m for j in word):
                    self.zero_slot[size].add(residue)
                if tuple(sorted(word)) == sparse_canonical(word, 2 * self.m):
                    self.classes[size].append((word, residue))
        for size in range(1, 5):
            self.options[size, True] = list(
                signed_subsets(self.m, size, self.h, prime, pinned=True)
            )

    def query(self, kind, residue, grade, pinned=False):
        table = self.zero_slot if pinned else self.full
        answer = residue in table[grade]
        self.queries[kind, answer] += 1
        return answer

    def unit_lifts(self, target, size):
        if size == 0:
            if target == 0:
                yield ()
            return
        k = max(1, size - 3)
        pinned = target == 0
        edges = set()
        for removed, residue in self.options[k, pinned]:
            complement = (target - residue) % self.p
            if not self.query(
                "punctured" if pinned else "unit", complement, size - k, pinned
            ):
                continue
            if pinned:
                edges.update(
                    rotate_codes(removed, j, 2 * self.m) for j in range(2 * self.m)
                )
            else:
                edges.add(tuple(sorted(removed)))
        for possible in surviving_supports(edges, size, k, self.stats):
            if len({v % self.m for v in possible}) != size:
                continue
            if sum(self.h[j] for j in possible) % self.p == target:
                yield possible

    def accept(self, left, right, energy, is_double):
        if energy == 0:
            return
        x = [0] * self.n
        for parity, slots in enumerate((left, right)):
            for j in slots:
                x[2 * (j % self.m) + parity] += 1 if j < self.m else -1
        word = tuple(x)
        assert sum(v * v for v in x) == energy
        assert sum(h * v for h, v in zip(self.physical_row, x)) % self.p == 0
        answer = min(signed_rotations(word))
        self.answers.add((energy, answer))
        splits = self.double_splits if is_double else self.unit_splits
        splits[len(left), energy - len(left)] += 1

    def run(self):
        for left_grade, words in enumerate(self.classes):
            for left, label in words:
                target = label * self.opposite % self.p
                for right_grade in range(left_grade, 8 - left_grade):
                    energy = left_grade + right_grade
                    for right in self.unit_lifts(target, right_grade):
                        self.accept(left, right, energy, False)
                    if right_grade < 4:
                        continue
                    remaining = right_grade - 4
                    for j, value in enumerate(self.h):
                        new_target = (target - 2 * value) % self.p
                        if not self.query("double", new_target, remaining):
                            continue
                        for rest in self.unit_lifts(new_target, remaining):
                            if any(v % self.m == j % self.m for v in rest):
                                continue
                            self.accept(left, (j, j) + rest, energy, True)
        return self.answers

    def summary(self):
        counts = Counter(e for e, word in self.answers)
        all_labels = set().union(*self.full)
        print(f"n={self.n}, p={self.p}, omega={self.omega}")
        print("  physical orbits by energy", sorted(counts.items()))
        print(
            "  lower unit records",
            sum(len(self.options[j, False]) for j in range(4)),
            "distinct labels",
            len(all_labels),
            "left orbits",
            list(map(len, self.classes)),
        )
        print(
            "  lower predicates (type, yes/no, queries)", sorted(self.queries.items())
        )
        print(
            "  total predicates", self.queries.total(), "graph work", dict(self.stats)
        )
        print(
            "  unit splits",
            sorted(self.unit_splits.items()),
            "double splits",
            sorted(self.double_splits.items()),
        )


def independent_small_ball(replay):
    words = set()

    def visit(prefix, budget, residue):
        if len(prefix) == replay.n:
            if residue == 0 and budget < 7:
                words.add(prefix)
            return
        bound = isqrt(budget)
        for v in range(-bound, bound + 1):
            visit(
                prefix + (v,),
                budget - v * v,
                (residue + v * replay.physical_row[len(prefix)]) % replay.p,
            )

    visit((), 7, 0)
    made = {w for _, word in replay.answers for w in signed_rotations(word)}
    assert made == words
    return len(words)


def main():
    small = Replay(8, 337, 191)
    small.run()
    assert small.double_splits and min(e for e, word in small.answers) == 6
    small.summary()
    print(
        "  independent eight-dimensional physical ball matched",
        independent_small_ball(small),
        "nonzero words",
    )
    collision = Replay(8, 17, 3)
    collision.run()
    assert (
        len(set().union(*collision.full)) == 17
        and independent_small_ball(collision) == 720
    )
    print("  collision control p=17 matched all 720 nonzero original words")
    native = Replay(128, 5233184513, 3567123032)
    native.run()
    native.summary()
    assert Counter(e for e, _ in native.answers) == {7: 10}
    assert (
        native.unit_splits == {(1, 6): 2, (2, 5): 2, (3, 4): 6}
        and not native.double_splits
    )
    assert native.stats == {"nonempty graphs": 9, "tuples in components": 10}
    assert native.queries.total() == 2216702
    distinct = {w for _, word in native.answers for w in signed_rotations(word)}
    assert len(distinct) == 2560
    print("  original physical minima", len(distinct))


if __name__ == "__main__":
    main()
