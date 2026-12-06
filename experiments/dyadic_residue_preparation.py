"""Count and rank native shortest words by halving the coefficient degree."""

import argparse
from bisect import bisect_right
from dataclasses import dataclass, field
from itertools import combinations

from flint import fmpz

from pinned_interval_preparation import antipodal_audit, canonical, digit_patterns, rotate


@dataclass
class Bin:
    energy: int
    words: list = field(default_factory=list)
    ranks: dict = field(default_factory=dict)

    def add(self, word, residue):
        self.ranks[word] = len(self.words)
        self.words.append((word, residue))


def catalogue(child, cap):
    """Canonical orbit representatives attaining each needed label's least energy."""
    m, p = child.degree, child.prime
    bins, light = {}, set()
    pins = 0
    for energy in range(1, cap):
        for size in range(1, min(m, energy) + 1):
            patterns = [v for v in digit_patterns(size, energy) if v[0] > 0]
            if not patterns:
                continue
            for rest in combinations(range(1, m), size - 1):
                sites = (0, *rest)
                for digits in patterns:
                    pins += 1
                    residue = sum(child.powers[i] * x for i, x in zip(sites, digits)) % p
                    if not residue:
                        continue
                    key = pow(residue, 2 * m, p)
                    if energy > cap // 2 and p - key not in light:
                        continue
                    if key in bins and bins[key].energy < energy:
                        continue
                    word = tuple(zip(sites, digits))
                    if canonical(word, m)[0] != word:
                        continue
                    if key not in bins:
                        bins[key] = Bin(energy)
                    bins[key].add(word, residue)
                    if energy <= cap // 2:
                        light.add(key)
    return bins, {min(k, p - k) for k in light}, pins


class Level:
    def __init__(self, degree, prime, root, cap, child=None):
        self.degree, self.prime, self.root = degree, prime, root
        self.child = child
        self.powers = tuple(pow(root, i, prime) for i in range(degree))
        self.minimum = None
        self.orbits = self.inherited = self.pins = self.probes = 0
        self.blocks, self.ends, self.by_key = [], [], {}
        if child is None:
            if prime**2 <= cap:
                self.minimum, self.orbits = prime**2, 1
            return
        # The 2d signed monomials have distinct, nonzero residues at this root.
        if cap <= 2:
            return

        bins, candidates, self.pins = catalogue(child, cap)
        self.probes = len(candidates)
        self.minimum = child.minimum
        winners = []
        for k in sorted(candidates):
            if k not in bins or prime - k not in bins:
                continue
            a, b = bins[k], bins[prime - k]
            energy = a.energy + b.energy
            if energy > cap:
                continue
            if self.minimum is None or energy < self.minimum:
                self.minimum = energy
                winners.clear()
            if energy == self.minimum:
                winners.append((k, a, b))
        if child.minimum == self.minimum:
            self.inherited = child.orbits
        self.orbits = self.inherited
        for k, a, b in winners:
            self.by_key[k] = len(self.blocks)
            self.blocks.append((a, b))
            self.orbits += len(a.words) * len(b.words)
            self.ends.append(self.orbits)
        if winners:
            self.rotation = {pow(child.root, j, prime): j for j in range(degree)}

    def orbit_word(self, index):
        if self.child is None:
            return ((0, self.prime),)
        if index < self.inherited:
            return tuple((2 * i, x) for i, x in self.child.orbit_word(index))
        block = bisect_right(self.ends, index)
        a, b = self.blocks[block]
        start = self.ends[block - 1] if block else self.inherited
        left, right = divmod(index - start, len(b.words))
        even, r = a.words[left]
        odd, s = b.words[right]
        relative = -r * pow(self.root * s, -1, self.prime) % self.prime
        odd = rotate(odd, self.rotation[relative], self.child.degree)
        joined = [(2 * i, x) for i, x in even] + [(2 * i + 1, x) for i, x in odd]
        return canonical(joined, self.degree)[0]

    def orbit_rank(self, word):
        if self.child is None:
            return 0
        even = tuple((i // 2, x) for i, x in word if i % 2 == 0)
        odd = tuple((i // 2, x) for i, x in word if i % 2)
        if not even or not odd:
            return self.child.orbit_rank(even or odd)
        r = sum(self.child.powers[i] * x for i, x in even) % self.prime
        key = pow(r, self.degree, self.prime)
        if key > self.prime - key:
            key = self.prime - key
            even, odd = odd, even
        block = self.by_key[key]
        a, b = self.blocks[block]
        left = a.ranks[canonical(even, self.child.degree)[0]]
        right = b.ranks[canonical(odd, self.child.degree)[0]]
        start = self.ends[block - 1] if block else self.inherited
        return start + left * len(b.words) + right

    def unrank(self, rank):
        if not 0 <= rank < 2 * self.degree * self.orbits:
            raise ValueError("rank outside the shortest shell")
        index, shift = divmod(rank, 2 * self.degree)
        return rotate(self.orbit_word(index), shift, self.degree)

    def rank(self, word):
        """Inverse on a shortest word in sparse physical coordinates."""
        rep, shift = canonical(word, self.degree)
        return 2 * self.degree * self.orbit_rank(rep) + shift


def search(degree, prime, root, cap=None):
    if degree < 1 or degree & (degree - 1) or prime < 3 or not fmpz(prime).is_prime():
        raise ValueError("expected a power-of-two degree and an odd prime")
    if pow(root, degree, prime) != prime - 1:
        raise ValueError("the root must have order twice the degree")
    if cap is not None and cap < 1:
        raise ValueError("the energy cap must be positive")
    if degree == 1:
        return Level(1, prime, prime - 1, prime**2 if cap is None else cap), 0, 0
    budget = 3 if cap is None else cap
    pins = probes = 0
    while True:
        level = Level(1, prime, prime - 1, budget)
        while level.degree < degree:
            d = 2 * level.degree
            level = Level(d, prime, pow(root, degree // d, prime), budget, level)
            pins += level.pins
            probes += level.probes
        if level.orbits or cap is not None:
            return level, pins, probes
        budget += 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", nargs=3, type=int, metavar=("DEGREE", "PRIME", "ROOT"),
                        default=(128, 257, 3))
    parser.add_argument("--cap", type=int, help="solve through this cap in one pass")
    parser.add_argument("--audit", action="store_true", help="compare with the separate antipodal join")
    args = parser.parse_args()
    result, pins, probes = search(*args.instance, args.cap)
    d, p = result.degree, result.prime
    physical = 2 * d * result.orbits
    inherited = 2 * d * result.inherited
    origin = f"inherited={inherited} mixed={physical - inherited}" if result.child else f"base={physical}"
    print(f"degree={d} minimum={result.minimum} physical={physical} {origin}")
    print(f"over all caps and degrees pinned candidates={pins} class-pair probes={probes}, "
          f"last root join={result.probes}")
    if args.audit:
        if d == 1:
            assert result.orbits == int(args.cap is None or p * p <= args.cap)
            expected = {((0, p),)} if result.orbits else set()
        else:
            found, _, _ = antipodal_audit(d, p, result.powers, result.minimum or args.cap)
            assert set(found) == ({result.minimum} if result.orbits else set())
            expected = found.get(result.minimum, set())
        assert {result.orbit_word(i) for i in range(result.orbits)} == expected
        for rank in range(2 * d * result.orbits):
            assert result.rank(result.unrank(rank)) == rank
        print("independent shell and every physical rank verified")
