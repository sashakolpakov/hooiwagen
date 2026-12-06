"""Search affine address splits using the exact binary table compiler (K=0)."""

from collections import Counter
from itertools import product
from types import SimpleNamespace

from affine_separator_tree import (
    Factor,
    Node,
    RankCap,
    Solver,
    intersection,
    parity,
    span,
)


def address_splits(address_bits, coordinate_only):
    size = 1 << address_bits
    normals = [1 << i for i in range(address_bits)] if coordinate_only else range(1, size)
    root = tuple(range(size))
    splits = {}
    pending = [root]
    while pending:
        sites = pending.pop()
        if sites in splits:
            continue
        options = set()
        for row in normals:
            first = tuple(a for a in sites if parity(row & (a ^ sites[0])) == 0)
            if len(first) < len(sites):
                second = tuple(a for a in sites if parity(row & (a ^ sites[0])))
                options.add((first, second))
        splits[sites] = sorted(options)
        for first, second in options:
            pending.extend((first, second))
    return root, splits


class OrderSearch(Solver):
    def compile(self, node, external):
        if getattr(node, "cached", False):
            assert node.edge == intersection(node.space, external)
            return
        super().compile(node, external)
        node.cached = True

    def __init__(self, dimension, factors, cap, coordinate_only):
        size = len(factors)
        address_bits = (size - 1).bit_length()
        assert size == 1 << address_bits
        self.dimension, self.factors, self.cap = dimension, factors, cap
        self.error_cap = 0
        self.work = Counter()
        root, splits = address_splits(address_bits, coordinate_only)
        self.address_sets = len(splits)
        self.tables = {}
        leaves = [Node((i,), factors) for i in root]
        for sites in sorted(splits, key=lambda s: (len(s), s)):
            outside = span(w for i in root if i not in sites for w in leaves[i].space)
            if len(sites) == 1:
                candidate = leaves[sites[0]]
            else:
                available = next(
                    ((a, b) for a, b in splits[sites] if a in self.tables and b in self.tables),
                    None,
                )
                if available is None:
                    continue
                left, right = (self.tables[s] for s in available)
                candidate = SimpleNamespace(
                    indices=sites,
                    left=left,
                    right=right,
                    factor=None,
                    space=span(left.space + right.space),
                )
            try:
                self.compile(candidate, outside)
            except RankCap:
                # Exact quotient dimension depends only on this set of factors.
                continue
            self.tables[sites] = candidate
        self.root = self.tables.get(root)
        self.count = (
            None
            if self.root is None
            else (self.root.code.value(0) * (1 << (dimension - len(self.root.space))))
        )


def paired_gates(size):
    # Complementary addresses share y. Every gate has its own physical a,b.
    result = []
    for i in range(size):
        y = 1 << min(i, i ^ (size - 1))
        a = 1 << (size // 2 + 2 * i)
        b = a << 1
        result.append(Factor((), [(1, ((a, 0), (y, 0))), (1, ((a, 1), (b ^ y, 0)))]))
    return size // 2 + 2 * size, result


def replay():
    size = 16
    dimension, factors = paired_gates(size)
    # Independent exhaustive check on one component's five physical bits.
    ways = sum(y == a * b == c * d for y, a, b, c, d in product((0, 1), repeat=5))
    assert ways == 10
    expected = ways ** (size // 2)
    for coordinates in (True, False):
        search = OrderSearch(dimension, factors, cap=1, coordinate_only=coordinates)
        assert search.address_sets == (81 if coordinates else 307)
        for sites, node in search.tables.items():
            opened = [i for i in range(size // 2) if (i in sites) != (size - 1 - i in sites)]
            closed = (len(sites) - len(opened)) // 2
            assert node.edge == span(1 << i for i in opened)
            assert len(node.code.frequencies) == len(opened) <= 1
            for label in range(1 << len(opened)):
                assert node.code.value(label) == ways**closed * 3 ** (
                    len(opened) - label.bit_count()
                )
        print(
            "coordinate cuts" if coordinates else "all affine cuts",
            "address sets",
            search.address_sets,
            "retained",
            len(search.tables),
            "count",
            search.count,
        )
        if coordinates:
            assert search.count is None
            # Every coordinate root split opens all eight pairs. The half-table
            # has full support and a unique maximum, so even the robust proof's
            # optional direct support cap at K=0 and g=1 is too small.
            assert 2**8 > 4 * (8 + 1) * 2
        else:
            assert search.count == expected and search.work["largest quotient"] == 1
            word = search.witness()
            assert word is not None and all(f.value(word) == 1 for f in factors)
            print("first root half", search.root.left.indices, "physical bits", dimension)


if __name__ == "__main__":
    replay()
