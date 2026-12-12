"""Learn rank intervals with a linear ghost-count filter on the native tower."""

from bisect import bisect_right
from fractions import Fraction
from functools import cache

from ghost_filtered_tower import GhostTree
from tower_exterior_mass import Tower


def native_tables(n, prime, root):
    a = 1
    while (a + 1)**n <= prime:
        a += 1
    cap = n*a*a
    exterior = Tower(n, prime, root, cap, width=2)
    compressed = exterior.inside()
    tables, leaves, positions = {}, [None]*n, [None]*n

    def convert(idx, heap):
        node = exterior.nodes[idx]
        tables[heap] = {(e, s): row[node.labels[s]]
                        for e, row in enumerate(compressed[idx])
                        for s in range(prime) if row[node.labels[s]]}
        if node.left is None:
            pos, = node.coords
            positions[heap-n] = pos
            leaves[heap-n] = [(x, (x*x, x*pow(root, pos, prime) % prime))
                              for x in exterior.digits]
        else:
            convert(node.left, 2*heap)
            convert(node.right, 2*heap+1)

    convert(exterior.root, 1)
    return exterior, GhostTree(leaves, prime, cap, tables), positions


class IntervalFilter:
    def __init__(self, tree, energy, modulus=1, residue_prefix=None):
        if modulus < 1 or (modulus > 1 and residue_prefix is None):
            raise ValueError("modular rounding requires a positive modulus and a prefix reader")
        self.modulus = modulus
        self.residue_prefix = residue_prefix
        self.tree = tree
        self.key = energy, 0
        self.upper = tree.h[1].get(self.key, 0)
        self.intervals, self.ends, self.before = [], [], [0]
        self.groups = [[] for _ in range(4)]
        for mask in tree.antichains(1, 3):
            self.groups[mask.bit_count()].append(mask)
        self.tests = 0
        start = 0
        while start < self.upper:
            good, bad = start, self.upper+1
            while bad-good > 1:
                mid = (good+bad)//2
                if self.fit(start, mid)[0] < self.modulus:
                    good = mid
                else:
                    bad = mid
            assert good > start
            residual, coeff = self.fit(start, good)
            self.intervals.append((start, good, coeff, residual))
            self.ends.append(good)
            self.before.append(self.before[-1]+self.local_count(start, good, coeff))
            start = good
        self.count = self.before[-1]

    @cache
    def moments(self, stop):
        if not stop:
            return 0, 0, 0, 0
        b = [sum(self.tree.prefix(1, self.key, mask, stop) for mask in group)
             for group in self.groups]
        return b[0], b[1], b[1]+2*b[2], b[1]+6*b[2]+6*b[3]

    def local(self, start, stop):
        return tuple(a-b for a, b in zip(self.moments(stop), self.moments(start)))

    @cache
    def fit(self, start, stop):
        self.tests += 1
        _, m1, m2, m3 = self.local(start, stop)
        coeff = -Fraction(m2, m3) if m3 else Fraction(0)
        return m1+coeff*m2, coeff

    def local_count(self, start, stop, coeff):
        m0, m1, m2, _ = self.local(start, stop)
        score = m0+2*coeff*m1+coeff**2*m2
        ceiling_count = score.numerator//score.denominator
        if self.modulus == 1:
            return ceiling_count
        residue = self.residue_prefix(stop) - self.residue_prefix(start)
        return ceiling_count - (ceiling_count - residue) % self.modulus

    def prefix_count(self, stop):
        k = bisect_right(self.ends, stop)
        if k == len(self.intervals):
            return self.count
        start, _, coeff, _ = self.intervals[k]
        return self.before[k]+self.local_count(start, stop, coeff)

    def padded_rank(self, rank):
        assert 0 <= rank < self.count
        low, high = 0, self.upper
        while low+1 < high:
            mid = (low+high)//2
            if self.prefix_count(mid) <= rank:
                low = mid
            else:
                high = mid
        assert self.prefix_count(low) == rank and self.prefix_count(low+1) == rank+1
        return low


def main():
    n, prime, root = 8, 17, 3
    exterior, tree, positions = native_tables(n, prime, root)
    physical = {}
    print("native input", (n, prime, root), "pigeonhole cap", exterior.cap)
    for e in range(1, exterior.cap+1):
        filt = IntervalFilter(tree, e)
        acquisition_tests = filt.tests
        residual = filt.fit(0, filt.upper)[0] if filt.upper else 0
        words = {}
        for j in range(filt.count):
            padded = filt.padded_rank(j)
            word = tree.decode(1, (e, 0), padded)
            assert tree.encode(1, word) == ((e, 0), padded)
            words[padded] = tuple(word[positions.index(i)] for i in range(n))
        assert len(words) == len(set(words.values())) == filt.count
        physical[e] = words
        rounded = sum(v > 0 for _, _, _, v in filt.intervals)
        print("  grade", e, "padded", filt.upper, "global V", residual,
              "pieces", len(filt.intervals), "positive-residual pieces", rounded,
              "interval tests", acquisition_tests, "physical", filt.count)
        if words:
            break
    print("  preparation work", dict(tree.stats))
    # External audits start after the unknown-ground search and both rank directions.
    truth = exterior.direct()
    for e, words in physical.items():
        assert set(words.values()) == truth[e]
        for i in range(tree.h[1].get((e, 0), 0)):
            try:
                tree.decode(1, (e, 0), i)
            except ValueError:
                assert i not in words
            else:
                assert i in words


if __name__ == "__main__":
    main()
