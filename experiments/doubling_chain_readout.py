"""Count and reversibly index a signed binary score fiber using its doubling chains.

The large example uses two chains and integer operations on one bounded progression.
The exhaustive comparisons use tiny cubes with at most two recovered chains.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from math import gcd
from random import Random


def ceil_div(a, b):
    return -((-a) // b)


@dataclass
class Chain:
    base: int
    indices: list

    @property
    def cap(self):
        return (1 << len(self.indices)) - 1


class CompiledScore:
    def __init__(self, weights, offset=0):
        self.weights = tuple(weights)
        self.offset = offset
        self.left = offset + sum(min(0, weight) for weight in weights)
        self.sign_mask = sum(1 << i for i, weight in enumerate(weights) if weight < 0)
        self.zeros = tuple(i for i, weight in enumerate(weights) if weight == 0)
        bins = defaultdict(list)
        for i, w in enumerate(weights):
            if w:
                bins[abs(w)].append(i)

        # An occurrence can follow exactly one occurrence at half its weight.
        tails = defaultdict(list)
        self.chains = []
        for w, indices in sorted(bins.items()):
            for i in indices:
                if w % 2 == 0 and tails[w // 2]:
                    chain = tails[w // 2].pop()
                else:
                    chain = Chain(w, [])
                    self.chains.append(chain)
                chain.indices.append(i)
                tails[w].append(chain)
        minimum = sum(max(0, len(indices) - (len(bins.get(w // 2, ())) if w % 2 == 0 else 0))
                      for w, indices in bins.items())
        assert len(self.chains) == minimum

    def evaluate(self, physical):
        return self.offset + sum(w for i, w in enumerate(self.weights) if physical & (1 << i))

    def from_registers(self, registers, zero_code):
        mask = self.sign_mask
        for chain, value in zip(self.chains, registers):
            for j, i in enumerate(chain.indices):
                mask ^= ((value >> j) & 1) << i
        for j, i in enumerate(self.zeros):
            mask |= ((zero_code >> j) & 1) << i
        return mask

    def to_registers(self, physical):
        normalized = physical ^ self.sign_mask
        registers = [sum(((normalized >> i) & 1) << j for j, i in enumerate(chain.indices))
                     for chain in self.chains]
        zeros = sum(((physical >> i) & 1) << j for j, i in enumerate(self.zeros))
        return registers, zeros


@dataclass(frozen=True)
class Progression:
    first: tuple
    step: tuple
    length: int

    def value(self, index):
        return tuple(a + index * b for a, b in zip(self.first, self.step))


def bounded_progression(chains, target):
    if len(chains) > 2:
        raise ValueError("the replay implements the closed form for at most two chains")
    if not chains:
        return Progression((), (), int(target == 0))
    if len(chains) == 1:
        chain = chains[0]
        register, residue = divmod(target, chain.base)
        return Progression((register,), (0,), int(residue == 0 and 0 <= register <= chain.cap))

    first, second = chains
    g = gcd(first.base, second.base)
    if target % g:
        return Progression((0, 0), (0, 0), 0)
    a, b, t = first.base // g, second.base // g, target // g
    u = (t * pow(a, -1, b)) % b if b > 1 else 0
    v = (t - a * u) // b
    lo = max(ceil_div(-u, b), ceil_div(v - second.cap, a))
    hi = min((first.cap - u) // b, v // a)
    return Progression((u + lo * b, v - lo * a), (b, -a), max(0, hi - lo + 1))


class TargetFiber:
    def __init__(self, score, target):
        self.score = score
        self.target = target
        self.progression = bounded_progression(score.chains, target - score.left)
        self.count = self.progression.length << len(score.zeros)

    def unrank(self, rank):
        if rank < 0 or rank >= self.count:
            raise IndexError(rank)
        j, zeros = divmod(rank, 1 << len(self.score.zeros))
        return self.score.from_registers(self.progression.value(j), zeros)

    def rank(self, physical):
        if physical < 0 or physical.bit_length() > len(self.score.weights):
            raise ValueError("mask outside bit cube")
        regs, zeros = self.score.to_registers(physical)
        if self.progression.length == 0:
            raise ValueError("empty target")
        if len(regs) == 2:
            first = self.progression.first[0]
            stride = self.progression.step[0]
            j, residue = divmod(regs[0] - first, stride)
            if residue:
                raise ValueError("mask outside progression")
        else:
            j = 0
        if not (0 <= j < self.progression.length and tuple(regs) == self.progression.value(j)):
            raise ValueError("mask outside target")
        return (j << len(self.score.zeros)) | zeros


def add_factor(poly, weight, sign):
    result = Counter(poly)
    for x, count in poly.items():
        result[x + weight] += sign * count
    return {x: count for x, count in result.items() if count}


def small_cases():
    rng = Random(1903)
    cases = [(), (0, 0), (2, -4, 8), (6, -6), (1, -2, 3, 6, 0)]
    for _ in range(60):
        weights = []
        for _ in range(2):
            base = rng.randint(1, 5)
            weights.extend(base << i for i in range(rng.randrange(5)))
        weights.extend([0] * rng.randrange(3))
        rng.shuffle(weights)
        cases.append(tuple(w if rng.randrange(2) else -w for w in weights))

    fibers = words = checked_knot_tables = 0
    for weights in cases:
        score = CompiledScore(weights, rng.randint(-11, 11))
        direct = defaultdict(set)
        for bits in product((0, 1), repeat=len(weights)):
            mask = sum(bit << i for i, bit in enumerate(bits))
            direct[score.evaluate(mask)].add(mask)
        width = sum(map(abs, weights))
        for target in range(score.left - 1, score.left + width + 2):
            fiber = TargetFiber(score, target)
            expected = direct.get(target, set())
            assert fiber.count == len(expected)
            assert {fiber.unrank(j) for j in range(fiber.count)} == expected
            assert all(fiber.unrank(fiber.rank(mask)) == mask for mask in expected)
            fibers += 1
            words += len(expected)
        raw = {t - score.left: len(masks) for t, masks in direct.items()}
        telescoped = {0: 1 << len(score.zeros)}
        for chain in score.chains:
            raw = add_factor(raw, chain.base, -1)
            telescoped = add_factor(telescoped, chain.base * (chain.cap + 1), -1)
        assert raw == telescoped
        checked_knot_tables += 1
    print(f"small: {len(cases)} signed cubes, {fibers} target fibers, {words} verified "
          f"rank/unrank words, {checked_knot_tables} independent mixed differences")


def count_by_second_residue(first, second, t):
    # Condition on the second register's interval and count its admissible residue.
    # The large fixture uses relatively prime bases.
    a, b = first.base, second.base
    assert gcd(a, b) == 1
    lo = max(0, ceil_div(t - a * first.cap, b))
    hi = min(second.cap, t // b)
    residue = t * pow(b, -1, a) % a
    return max(0, (hi - residue) // a - ceil_div(lo - residue, a) + 1)


def large_case():
    a, b = (1 << 41) + 15, (1 << 53) + 111
    first_length, second_length = 246, 231
    weights = [a << j for j in range(first_length)] + [b << j for j in range(second_length)]
    weights.extend([0] * 7)
    rng = Random(20261204)
    rng.shuffle(weights)
    weights = tuple(w if rng.randrange(2) else -w for w in weights)
    score = CompiledScore(weights, offset=-(1 << 172) + 19)
    first, second = score.chains
    assert [(c.base, len(c.indices)) for c in score.chains] == [(a, first_length), (b, second_length)]
    normalized_target = (a << (first_length - 1)) + (b << (second_length - 1))
    target = score.left + normalized_target
    fiber = TargetFiber(score, target)
    reference = count_by_second_residue(first, second, normalized_target)
    assert fiber.count == reference << len(score.zeros) and reference > 1 << 170
    high = {0: 1 << len(score.zeros)}
    for c in score.chains:
        high = add_factor(high, c.base * (c.cap + 1), -1)
    assert len(high) == 4
    # Independent raw mixed differences at the four jumps and nearby points.
    # The count on the cyclic group has no wrap here by the choice of P.
    p = (1 << 521) - 1
    assert 8 * (sum(map(abs, weights)) + a + b) < p
    probes = {s + d for s in high for d in (0, 1, -1, a, -b)}
    for s in probes:
        value = (count_by_second_residue(first, second, s)
                 - count_by_second_residue(first, second, s - a)
                 - count_by_second_residue(first, second, s - b)
                 + count_by_second_residue(first, second, s - a - b))
        assert (value << len(score.zeros)) == high.get(s, 0)

    ranks = {0, 1, fiber.count // 2, fiber.count - 2, fiber.count - 1}
    ranks.update(rng.randrange(fiber.count) for _ in range(64))
    for j in ranks:
        mask = fiber.unrank(j)
        assert score.evaluate(mask) == target and fiber.rank(mask) == j
    active = [abs(w) for w in weights if w]
    excess = len(active) - len({(w & -w).bit_length() for w in active})
    print(f"large: {len(weights)} signed bits ({len(score.zeros)} zero), "
          f"chain lengths {first_length},{second_length}, valuation surplus {excess}, "
          f"{len(high)} mixed knots, {len(probes)} pointwise mixed checks")
    print(f"  positive-bit solutions {reference}")
    print(f"  target assignments {fiber.count}, floor log2 {fiber.count.bit_length()-1}, "
          f"{len(ranks)} exact rank/unrank probes")


if __name__ == "__main__":
    small_cases()
    large_case()
