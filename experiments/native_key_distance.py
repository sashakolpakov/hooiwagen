"""Deterministic Hamming-distance descent on a native positive-digit chart.

For integer weights w, the balanced tree records the raw sum, digit weight,
and distance to a trial word. Each one-digit marginal reuses every subtree
off its root path. Updating the trial word refreshes only that path.
The replay explicitly pays for the raw integer sums present in its tables.
For n digits at weight at most B, each table has at most
(2 n max |w_i| + 1)(B+1)(n+1) entries. With centered prime residues this
bound depends on the value of p.
"""

from collections import Counter
from itertools import product


class Node:
    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi
        if hi - lo > 1:
            mid = (lo + hi) // 2
            self.left = Node(lo, mid)
            self.right = Node(mid, hi)


class GradedTree:
    def __init__(self, weights, grade, center):
        if not weights or len(center) != len(weights) or any(b not in (0, 1) for b in center):
            raise ValueError("Supply one binary center coordinate per weight")
        self.weights = tuple(weights)
        self.grade = grade
        self.center = list(center)
        self.root = Node(0, len(weights))
        self.work = Counter()
        self.refresh(self.root)

    def leaf(self, i, digits):
        return Counter(
            {
                (self.weights[i] * b, b, int(b != self.center[i])): 1
                for b in digits
                if b <= self.grade
            }
        )

    def combine(self, left, right):
        result = Counter()
        self.work["term pairs"] += len(left) * len(right)
        for (a, e, r), count_a in left.items():
            for (b, f, s), count_b in right.items():
                if e + f <= self.grade:
                    result[a + b, e + f, r + s] += count_a * count_b
        self.work["largest table"] = max(self.work["largest table"], len(result))
        return result

    def refresh(self, node, changed=None):
        if changed is not None and not node.lo <= changed < node.hi:
            return node.table
        self.work["cached node updates"] += 1
        if node.hi - node.lo == 1:
            node.table = self.leaf(node.lo, (0, 1))
        else:
            node.table = self.combine(
                self.refresh(node.left, changed), self.refresh(node.right, changed)
            )
        return node.table

    def pinned(self, node, site, bit):
        if not node.lo <= site < node.hi:
            return node.table
        if node.hi - node.lo == 1:
            return self.leaf(site, (bit,))
        return self.combine(self.pinned(node.left, site, bit), self.pinned(node.right, site, bit))

    def shell(self, target):
        return {
            distance: count
            for (raw, grade, distance), count in self.root.table.items()
            if raw == target and grade == self.grade
        }

    def mismatch_counts(self, target, distance):
        return [
            self.pinned(self.root, i, 1 - b)[target, self.grade, distance]
            for i, b in enumerate(self.center)
        ]

    def move(self, site):
        self.center[site] ^= 1
        self.refresh(self.root, site)


def descend(tree, target):
    trace = []
    while True:
        shell = tree.shell(target)
        if not shell:
            return None, trace
        distance = min(shell)
        if trace and distance != trace[-1][1] - 1:
            raise ArithmeticError("An attained mismatch must lower the least distance by one")
        mismatches = tree.mismatch_counts(target, distance) if distance else [0] * len(tree.center)
        if sum(mismatches) != distance * shell[distance]:
            raise ArithmeticError("Mismatch marginal sum disagrees with the exact shell mass")
        trace.append((tuple(tree.center), distance, shell[distance], mismatches))
        if distance == 0:
            return tuple(tree.center), trace
        tree.move(next(i for i, count in enumerate(mismatches) if count > 0))


def replay():
    n, p, omega, grade, target = 8, 17, 3, 3, 0
    weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
    tree = GradedTree(weights, grade, [0] * n)
    word, trace = descend(tree, target)
    assert word is not None and sum(word) == grade
    assert sum(x * h for x, h in zip(word, weights)) == target
    # A native word of squared norm one or two would need a zero column or a
    # collision among these nonzero signed columns at two different sites.
    signed_columns = {sign * h % p for h in weights for sign in (-1, 1)}
    assert len(signed_columns) == 2 * n and 0 not in signed_columns

    # Independent audit only. The selector above receives no list of words.
    words = [
        x
        for x in product((0, 1), repeat=n)
        if sum(x) == grade and sum(a * b for a, b in zip(weights, x)) == target
    ]
    for center, distance, mass, mismatches in trace:
        by_distance = Counter(sum(a != b for a, b in zip(x, center)) for x in words)
        assert min(by_distance) == distance and by_distance[distance] == mass
        nearest = [x for x in words if sum(a != b for a, b in zip(x, center)) == distance]
        assert [sum(x[i] != center[i] for x in nearest) for i in range(n)] == mismatches
    assert [step[1:3] for step in trace] == [(3, 3), (2, 2), (1, 1), (0, 1)]
    support = tuple(i for i, bit in enumerate(word) if bit)
    assert support == (0, 1, 4)
    assert tree.work["cached node updates"] == (2 * n - 1) + 4 * 3

    # The next positive prime multiple exceeds the largest grade-three sum.
    assert max(weights) + sorted(weights)[-2] + sorted(weights)[-3] < p
    assert descend(tree, p) == (None, [])
    print("Native (n, p, omega), grade, integer target:", (n, p, omega), grade, target)
    print("Least (distance, physical mass):", [step[1:3] for step in trace])
    print("Recovered support and original squared norm:", support, sum(x * x for x in word))
    print("Integer-score work:", dict(tree.work))
    print("Independent binary words audited:", 1 << n)


if __name__ == "__main__":
    replay()
