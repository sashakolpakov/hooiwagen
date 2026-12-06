"""Round marked interval counts using independent physical counts modulo 2 and 3."""
from bisect import bisect_right
from collections import Counter
from functools import cache

from adaptive_tower_filter import IntervalFilter, native_tables


class ModularReader:
    def __init__(self, tree, modulus):
        self.tree, self.modulus = tree, modulus
        self.stats = Counter()

    @cache
    def full(self, v, key):
        """Exact physical count modulo the small modulus at an ordinary split."""
        self.stats["named physical fibers"] += 1
        if v >= self.tree.n:
            return len(self.tree.leaf_values.get((v, key), ())) % self.modulus
        result = 0
        for left_key, right_key in self.tree.splits.get((v, key), ()):
            self.stats["named splits tested"] += 1
            result += self.full(2*v, left_key)*self.full(2*v+1, right_key)
            result %= self.modulus
        return result

    @cache
    def prefix(self, v, key, stop):
        self.stats["physical prefix residues"] += 1
        tree = self.tree
        if not stop:
            return 0
        if stop >= tree.ordinary[v, key]:
            return self.full(v, key)
        if v >= tree.n:
            return stop % self.modulus
        ends = tree.ends[v, key]
        boundary = bisect_right(ends, stop)
        child_keys = tree.splits[v, key]
        result = 0
        for left_key, right_key in child_keys[:boundary]:
            result += self.full(2*v, left_key)*self.full(2*v+1, right_key)
        offset = stop - (ends[boundary-1] if boundary else 0)
        left_key, right_key = child_keys[boundary]
        left_rank, right_rank = divmod(offset, tree.h[2*v+1][right_key])
        result += self.prefix(2*v, left_key, left_rank)*self.full(2*v+1, right_key)
        if right_rank:
            try:
                tree.decode(2*v, left_key, left_rank)
            except ValueError:
                pass  # This entire partial block has a nonphysical left half.
            else:
                result += self.prefix(2*v+1, right_key, right_rank)
        return result % self.modulus


def main():
    exterior, tree, positions = native_tables(8, 17, 3)
    readers = [ModularReader(tree, p) for p in (2, 3)]
    found = {}
    for energy in range(1, exterior.cap + 1):
        key = energy, 0

        def residue(stop):
            r2, r3 = [reader.prefix(1, key, stop) for reader in readers]
            return (3*r2 + 4*r3) % 6

        reference = IntervalFilter(tree, energy)
        joint = IntervalFilter(tree, energy, modulus=6, residue_prefix=residue)
        print(f"Energy {energy}: pieces {len(reference.intervals)} -> {len(joint.intervals)}, "
              f"interval tests {reference.tests} -> {joint.tests}, "
              f"physical count {joint.count}, root count mod 6 {residue(joint.upper)}")
        assert reference.count == joint.count
        found[energy] = set()
        for j in range(joint.count):
            rank = joint.padded_rank(j)
            digits = tree.decode(1, key, rank)
            assert tree.encode(1, digits) == (key, rank)
            assert joint.prefix_count(rank) == j and joint.prefix_count(rank+1) == j+1
            original = tuple(digits[positions.index(i)] for i in range(len(digits)))
            found[energy].add(original)
        if joint.count:
            break
    print("Modular readout charges:", [dict(reader.stats) for reader in readers])
    # Independent physical enumeration starts after acquisition and ranking.
    direct = exterior.direct()
    assert all(words == direct[e] for e, words in found.items())


if __name__ == "__main__":
    main()
