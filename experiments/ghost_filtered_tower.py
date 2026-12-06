"""Filter and rank a padded additive tower using marked ghost antichains.

The preparation receives only the physical leaf catalogs, padded upper tables,
and the addition/split rule. No true subtree histogram is used to certify a
filter or rank a word. Complete physical enumeration and the independent
ghost-number polynomial at the end are audits.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt


def join(left, right, p):
    return left[0] + right[0], (left[1] + right[1]) % p


def padded_tables(leaves, p, cap, deficits):
    """Build a valid supplied envelope for a replay, charging its full cost."""
    n = len(leaves)
    h = {}
    pairs = 0
    for node in range(2 * n - 1, 0, -1):
        values = Counter()
        if node >= n:
            values.update(key for _, key in leaves[node - n])
        else:
            for left, size_left in h[2 * node].items():
                for right, size_right in h[2 * node + 1].items():
                    pairs += 1
                    key = join(left, right, p)
                    if key[0] <= cap:
                        values[key] += size_left * size_right
        values.update(deficits.get(node, {}))
        h[node] = dict(values)
    return h, pairs


class GhostTree:
    def __init__(self, leaves, p, cap, h):
        self.n = len(leaves)
        assert self.n & (self.n - 1) == 0
        self.p, self.h, self.leaves = p, h, leaves
        self.stats = Counter()
        self.leaf_values = {}
        self.splits = {}
        self.ends = {}
        self.ordinary = {}
        self.deficit = {}
        self.active = set()
        self.below = {}
        for node in range(2 * self.n - 1, 0, -1):
            ordinary = Counter()
            if node >= self.n:
                for digit, key in leaves[node - self.n]:
                    self.leaf_values.setdefault((node, key), []).append(digit)
                    ordinary[key] += 1
            else:
                left, right = 2 * node, 2 * node + 1
                for kl, hl in sorted(h[left].items()):
                    for kr, hr in sorted(h[right].items()):
                        self.stats["upper-table child pairs tested"] += 1
                        key = join(kl, kr, p)
                        if key[0] <= cap:
                            where = node, key
                            self.splits.setdefault(where, []).append((kl, kr))
                            ordinary[key] += hl * hr
                            self.ends.setdefault(where, []).append(ordinary[key])
            assert ordinary.keys() <= h[node].keys()
            for key, upper in h[node].items():
                assert 0 <= ordinary[key] <= upper
                self.ordinary[node, key] = ordinary[key]
                extra = upper - ordinary[key]
                if extra:
                    self.deficit[node, key] = extra
                    self.active.add(node)
            below = 1 << node if node in self.active else 0
            if node < self.n:
                below |= self.below[2 * node] | self.below[2 * node + 1]
            self.below[node] = below

    def antichains(self, node, order):
        choices = [0]
        if node < self.n:
            left_masks = self.antichains(2 * node, order)
            right_masks = self.antichains(2 * node + 1, order)
            choices = [left | right for left in left_masks for right in right_masks
                       if (left | right).bit_count() <= order]
        if node in self.active and order:
            choices.append(1 << node)
        return choices

    @lru_cache(maxsize=None)
    def full(self, node, key, marks):
        self.stats["distinct marked full contractions"] += 1
        if not marks:
            return self.h[node][key]
        if marks & (1 << node):
            assert marks == 1 << node
            return self.deficit.get((node, key), 0)
        return self.marked_ends(node, key, marks)[-1]

    @lru_cache(maxsize=None)
    def marked_ends(self, node, key, marks):
        left, right = 2 * node, 2 * node + 1
        lm, rm = marks & self.below[left], marks & self.below[right]
        ends = [0]
        for kl, kr in self.splits.get((node, key), ()):
            self.stats["marked full split products"] += 1
            ends.append(ends[-1] + self.full(left, kl, lm) * self.full(right, kr, rm))
        return ends

    @lru_cache(maxsize=None)
    def prefix(self, node, key, marks, stop):
        self.stats["distinct marked prefix contractions"] += 1
        assert 0 <= stop <= self.h[node][key]
        if not marks or not stop:
            return stop
        if stop == self.h[node][key]:
            return self.full(node, key, marks)
        if marks & (1 << node):
            assert marks == 1 << node
            return max(0, stop - self.ordinary[node, key])
        where = node, key
        ends = self.ends.get(where, [])
        i = bisect_right(ends, stop)
        price = self.marked_ends(node, key, marks)[i]
        if i == len(ends):
            return price
        remaining = stop - (ends[i - 1] if i else 0)
        kl, kr = self.splits[where][i]
        left, right = 2 * node, 2 * node + 1
        lm, rm = marks & self.below[left], marks & self.below[right]
        u, v = divmod(remaining, self.h[right][kr])
        partial_l = self.prefix(left, kl, lm, u)
        price += partial_l * self.full(right, kr, rm)
        if v:
            is_marked = self.prefix(left, kl, lm, u + 1) - partial_l
            price += is_marked * self.prefix(right, kr, rm, v)
        return price

    def decode(self, node, key, rank):
        if not 0 <= rank < self.ordinary[node, key]:
            raise ValueError("padded rank stops at a ghost")
        if node >= self.n:
            return (self.leaf_values[node, key][rank],)
        where = node, key
        i = bisect_right(self.ends[where], rank)
        kl, kr = self.splits[where][i]
        offset = rank - (self.ends[where][i - 1] if i else 0)
        u, v = divmod(offset, self.h[2 * node + 1][kr])
        return self.decode(2 * node, kl, u) + self.decode(2 * node + 1, kr, v)

    def encode(self, node, digits):
        if node >= self.n:
            key = next(key for digit, key in self.leaves[node - self.n] if digit == digits[0])
            return key, self.leaf_values[node, key].index(digits[0])
        middle = len(digits) // 2
        kl, u = self.encode(2 * node, digits[:middle])
        kr, v = self.encode(2 * node + 1, digits[middle:])
        key = join(kl, kr, self.p)
        i = self.splits[node, key].index((kl, kr))
        offset = self.ends[node, key][i - 1] if i else 0
        return key, offset + u * self.h[2 * node + 1][kr] + v


def unique_solution(matrix, rhs):
    n = len(rhs)
    rows = [[Fraction(x) for x in row] + [Fraction(y)] for row, y in zip(matrix, rhs)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        if pivot is None:
            return None
        rows[j], rows[pivot] = rows[pivot], rows[j]
        scale = rows[j][j]
        rows[j] = [x / scale for x in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                scale = rows[i][j]
                rows[i] = [a - scale * b for a, b in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def eval_poly(poly, x):
    result = 0
    for c in reversed(poly):
        result = x * result + c
    return result


class LearnedFilter:
    def __init__(self, tree, key, max_degree):
        self.tree, self.key = tree, key
        self.upper = tree.h[1].get(key, 0)
        if not self.upper:
            self.poly, self.weights, self.count = [Fraction(1)], [], 0
            return
        groups = defaultdict(list)
        for mask in tree.antichains(1, 2 * max_degree + 1):
            groups[mask.bit_count()].append(mask)
        binomial = [sum(tree.full(1, key, mask) for mask in groups[j])
                    for j in range(2 * max_degree + 2)]
        powers = []
        coeff = [1]
        for _ in binomial:
            powers.append(sum(a * b for a, b in zip(coeff, binomial)))
            new = [0] * (len(coeff) + 1)
            for j, entry in enumerate(coeff):
                new[j] += j * entry
                new[j + 1] += (j + 1) * entry
            coeff = new
        for k in range(max_degree + 1):
            matrix = [[powers[i + j + 1] for j in range(1, k + 1)]
                      for i in range(1, k + 1)]
            tail = unique_solution(matrix, [-powers[i + 1] for i in range(1, k + 1)])
            if tail is None:
                continue
            poly = [Fraction(1)] + tail
            error = sum(a * b * powers[i + j + 1] for i, a in enumerate(poly)
                        for j, b in enumerate(poly))
            if error == 0:
                self.poly = poly
                break
        else:
            raise ValueError("no zero-error filter at the supplied degree budget")
        # q(G) in the binomial basis. The term for each marked antichain
        # gives one contribution to C(G,j) on a padded realization.
        values = [eval_poly(self.poly, j) for j in range(len(self.poly))]
        self.weights = []
        for j in range(len(self.poly)):
            self.weights.extend((mask, values[0]) for mask in groups[j] if values[0])
            values = [b - a for a, b in zip(values, values[1:])]
        self.count = self.prefix(self.upper)

    @lru_cache(maxsize=None)
    def prefix(self, stop):
        self.tree.stats["distinct filtered prefixes"] += 1
        value = sum(w * self.tree.prefix(1, self.key, mask, stop) for mask, w in self.weights)
        assert value.denominator == 1 and 0 <= value <= stop
        return int(value)

    def unrank(self, rank):
        if not 0 <= rank < self.count:
            raise ValueError("genuine rank out of range")
        low, high = 0, self.upper
        while low + 1 < high:
            middle = (low + high) // 2
            if self.prefix(middle) <= rank:
                low = middle
            else:
                high = middle
        assert self.prefix(low) == rank and self.prefix(low + 1) == rank + 1
        return self.tree.decode(1, self.key, low)

    def rank(self, word):
        key, padded = self.tree.encode(1, word)
        if key != self.key:
            raise ValueError("word in another root fiber")
        assert self.prefix(padded + 1) - self.prefix(padded) == 1
        return self.prefix(padded)


def audit_histogram(tree, key):
    @lru_cache(maxsize=None)
    def count(node, state):
        hist = Counter()
        if tree.deficit.get((node, state), 0):
            hist[1] = tree.deficit[node, state]
        if node >= tree.n:
            hist[0] = len(tree.leaf_values.get((node, state), []))
        else:
            for kl, kr in tree.splits.get((node, state), ()):
                for i, a in count(2 * node, kl).items():
                    for j, b in count(2 * node + 1, kr).items():
                        hist[i + j] += a * b
        return hist
    return count(1, key)


def audit_catalog(leaves, p, cap):
    result = defaultdict(set)

    def visit(i, energy, residue, word):
        if i == len(leaves):
            result[energy, residue].add(tuple(word))
            return
        for digit, (q, r) in leaves[i]:
            if energy + q <= cap:
                visit(i + 1, energy + q, (residue + r) % p, word + [digit])
    visit(0, 0, 0, [])
    return result


def run(name, leaves, p, cap, deficits, targets, stop_at_first, degree):
    upper, pairs = padded_tables(leaves, p, cap, deficits)
    tree = GhostTree(leaves, p, cap, upper)
    filters = []
    states = []
    for key in targets:
        filt = LearnedFilter(tree, key, degree)
        filters.append(filt)
        words = set()
        for rank in range(filt.count):
            word = filt.unrank(rank)
            assert filt.rank(word) == rank and word not in words
            words.add(word)
        states.append(words)
        if stop_at_first and words:
            break
    # Audits are performed after all input selection and both rank directions.
    physical = audit_catalog(leaves, p, cap)
    print(name)
    for filt, words in zip(filters, states):
        assert words == physical[filt.key]
        hist = audit_histogram(tree, filt.key)
        assert sum(hist.values()) == filt.upper and hist[0] == filt.count
        assert sum(g * eval_poly(filt.poly, g)**2 * size for g, size in hist.items()) == 0
        print("  root", filt.key, "padded", filt.upper, "true", filt.count,
              "degree", len(filt.poly) - 1, "marked terms", len(filt.weights),
              "nonzero ghost counts",
              [g for g, mass in sorted(hist.items()) if g and mass])
    print("  constructed upper-table pair tests:", pairs,
          "stored upper entries:", sum(map(len, upper.values())))
    print("  acquisition / rank costs:", dict(tree.stats))


def coarsened_native():
    from tower_exterior_mass import Tower

    n, p, root = 8, 17, 3
    alphabet = 1
    while (alphabet + 1)**n <= p:
        alphabet += 1
    cap = n * alphabet**2
    exterior = Tower(n, p, root, cap, width=2)
    compressed = exterior.inside()
    upper = {}
    positions = [None] * n
    leaves = [None] * n

    def expand(original, heap):
        node = exterior.nodes[original]
        upper[heap] = {(e, r): row[node.labels[r]]
                       for e, row in enumerate(compressed[original])
                       for r in range(p) if row[node.labels[r]]}
        if node.left is None:
            position, = node.coords
            positions[heap - n] = position
            leaves[heap - n] = [(x, (x*x, x * pow(root, position, p) % p))
                                for x in exterior.digits]
        else:
            expand(node.left, 2 * heap)
            expand(node.right, 2 * heap + 1)

    expand(exterior.root, 1)
    tree = GhostTree(leaves, p, cap, upper)
    inside_ops = sum(cap + 1 - a for node in exterior.nodes if node.left is not None
                     for i, *_ in node.tensor for a in range(cap + 1)
                     if compressed[node.left][a][i])
    table_cells = sum(len(node.bins) * (cap + 1) for node in exterior.nodes)
    selected = []
    for energy in range(1, cap + 1):
        key = (energy, 0)
        filt = LearnedFilter(tree, key, n // 2)
        physical_ranks = []
        for rank in range(filt.count):
            word = filt.unrank(rank)
            assert filt.rank(word) == rank
            _, padded_rank = tree.encode(1, word)
            original_order = tuple(word[positions.index(j)] for j in range(n))
            physical_ranks.append((padded_rank, original_order))
        selected.append((filt, physical_ranks))
        if filt.count:
            break
    prep_charges = dict(tree.stats)

    # Separate checks: physical ball enumeration and the exterior script's
    # original-coordinate decoder are used only after selection/ranking.
    independent_shells = exterior.direct()
    print("Native exterior-partition input", (n, p, root), "input-derived cap", cap)
    print("  cell-tensor raw residue pairs:", (n - 1) * p * p,
          "compressed upper cells:", table_cells, "upper convolution products:", inside_ops)
    print("  expanded positive entries:", sum(map(len, upper.values())),
          "derived sites with local deficit:", sorted(tree.active))
    for filt, physical_ranks in selected:
        e, _ = filt.key
        shell = {word for _, word in physical_ranks}
        assert len(shell) == filt.count and shell == independent_shells[e]
        hist = audit_histogram(tree, filt.key)
        upper_bound, exterior_defect = exterior.bounds(compressed, e)
        assert filt.upper == upper_bound == sum(hist.values())
        first = sum(g * count for g, count in hist.items())
        second = sum(comb(g, 2) * count for g, count in hist.items())
        third = sum(comb(g, 3) * count for g, count in hist.items())
        assert upper_bound - filt.count <= first <= exterior_defect
        original_ranks = {}
        for rank in range(filt.upper):
            word = exterior.decode(compressed, exterior.root, e, 0, rank)
            if word is not None:
                original_ranks[rank] = tuple(word[j] for j in range(n))
        assert dict(physical_ranks) == original_ranks
        print("  energy", e, "upper", upper_bound, "old exterior D", exterior_defect,
              "unnormalized binomial moments 1,2,3", (first, second, third),
              "learned polynomial", tuple(map(str, filt.poly)), "physical", filt.count,
              "marked terms", len(filt.weights))
    print("  preparation charges before external audits:", prep_charges)
    print("  independent original padded ranks checked:", sum(f.upper for f, _ in selected))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--coarsened", action="store_true",
                        help="use the original native input-derived exterior partition")
    args = parser.parse_args()
    if args.coarsened:
        coarsened_native()
        return
    n, p, root, cap = 8, 97, 8, 6
    assert pow(root, n, p) == p - 1
    leaves = [[(x, (x * x, x * pow(root, i, p) % p))
               for x in range(-isqrt(cap), isqrt(cap) + 1)] for i in range(n)]
    deficits = {node: {(1, r): 1 + (node + r) % 3 for r in range(p)}
                for node in (2, 4, 5, 6, 7)}
    run("Native original coefficient lattice", leaves, p, cap, deficits,
        [(e, 0) for e in range(1, cap + 1)], True, 4)

    p, cap = 5, 4
    leaves = [[(0, (0, 0)), (1, (1, w))] for w in [1, 2, 4, 3, 1, 4, 2, 3]]
    deficits = {node: {(1, r): 2**80 + node + r for r in range(p)}
                for node in (2, 4, 5, 6, 7)}
    run("Constructed rare-mass fixture", leaves, p, cap, deficits, [(4, 0)], False, 4)


if __name__ == "__main__":
    main()
