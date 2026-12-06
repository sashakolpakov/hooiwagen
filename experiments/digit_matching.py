"""Verify the three-band matching reduction in the manuscript's two-string CVP proof.

Run with python3 -B experiments/digit_matching.py (Python 3.10+, standard
library). At d=2 every selector and every allowed-triple mask is tested. At
d=3 the replay uses all 36 perfect matchings and 512 reproducible nonmatchings.
It tests feasibility at the stated radius using actual modular products. The
final 16-coordinate test enumerates a Euclidean ball for distances and ties.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations, product
from math import gcd, isqrt, prod
from random import Random


@dataclass
class Graph:
    base: int
    n: int
    width: int
    modulus: int
    multiplier: int
    correction_exponent: int | None
    weights: tuple
    pins: dict

    @property
    def radius4(self):
        return self.n - len(self.pins)


def make_graph(d, base, family):
    triples = list(product(range(d), repeat=3))
    stride = 2*d + 1
    w = (1, stride, stride**2)
    offsets = [sum(a*b for a, b in zip(w, triple)) for triple in triples]
    last = max(offsets)
    starts = [(i+1)*(2*last+1) for i in range(3)]
    width = 1
    while base**width <= d*d:
        width += 1
    z = base**width
    weights = tuple(z**offset for offset in offsets)
    low_multiplier = 1
    pins = {}
    for i, start in enumerate(starts):
        other = [t for t in range(3) if t != i]
        band = prod(sum(z**(w[t]*h) for h in range(d)) for t in other)
        low_multiplier += z**start * band
        for a in range(d):
            block = start + w[i]*a + (d-1)*sum(w[t] for t in other)
            for j in range(width):
                pins[width*block+j] = int(j == 0)
    assert len(pins) == 3*d*width

    needed = max(64, 8*len(triples), 32*width*(starts[-1]+2*last+2))
    n = 1 << (needed-1).bit_length()
    if family == "2^n":
        assert base == 2
        modulus, multiplier, exponent = 1 << n, low_multiplier, None
    else:
        assert (base, family) in ((2, "2^n+1"), (3, "(3^n+1)/2"))
        modulus = (base**n+1) // (2 if base == 3 else 1)
        for exponent in range(n//2, 3*n//4):
            multiplier = low_multiplier + base**exponent
            if gcd(multiplier, modulus) == 1:
                break
        else:
            raise AssertionError("No unit correction found")
    assert gcd(multiplier, modulus) == 1
    assert multiplier*sum(weights) < base**(7*n//8) < modulus
    return Graph(base, n, width, modulus, multiplier, exponent, weights, pins)


def matching_masks(d):
    """Choose an independent bijection from the first part to each other part."""
    orders = list(permutations(range(d)))
    return {sum(1 << ((i*d+p[i])*d+s[i]) for i in range(d))
            for p in orders for s in orders}


def output_excess4(graph, selected, high_place):
    """Four times the excess above the grid radius when all triples are allowed."""
    y = sum(w for j, w in enumerate(graph.weights) if selected & (1 << j))
    x = graph.multiplier*y % graph.modulus
    if high_place:
        high, x = divmod(x, high_place)
        assert high == y  # This copy has only Boolean digits outside the pins.
    digits = {}
    position = 0
    while x:
        x, digit = divmod(x, graph.base)
        if digit:
            digits[position] = digit
        position += 1
    pinned = sum((digits.get(i, 0)-wanted)**2 for i, wanted in graph.pins.items())
    # At a free half-integer target, (2u-1)^2 - 1 = 4u(u-1).
    free = sum(u*(u-1) for i, u in digits.items() if i not in graph.pins)
    return 4*(pinned+free)


def check_graph(d, base, family, selectors, allowed_masks, matches):
    graph = make_graph(d, base, family)
    v = len(graph.weights)
    e = graph.correction_exponent
    high_place = 0 if e is None else base**e
    excess = {s: output_excess4(graph, s, high_place) for s in selectors}
    assert {s for s in selectors if excess[s] == 0} == matches
    yes = 0
    for allowed in allowed_masks:
        # The top v output digits vanish. A missing triple frees its top digit
        # and pins its selector. This exchanges two target entries at equal cost.
        free_y = allowed.bit_count()
        free_x = graph.n - len(graph.pins) - v + (v-free_y)
        assert free_x + free_y == graph.radius4
        actual = {s for s in selectors
                  if excess[s] + 4*(s & ~allowed).bit_count() == 0}
        expected = {s for s in matches if s & ~allowed == 0}
        assert actual == expected
        yes += bool(actual)
    print(f"d={d} q={family} n={graph.n} L={graph.width} "
          f"unit_shift={e} 4R={graph.radius4} selectors={len(selectors)} "
          f"matchings={len(matches)} allowed_masks={len(allowed_masks)} "
          f"yes={yes} no={len(allowed_masks)-yes}")
    return yes


def tiny_cvp():
    """Three singleton parts. Enumerate the translated 16-dimensional ball of radius 3/2."""
    n, q, multiplier = 8, 256, 15
    syndrome = [1 << i for i in range(n)] + [-multiplier*(1 << i) for i in range(n)]
    for allowed in (False, True):
        # Pin x[1:4] to one and compensate for y[0] using x[7].
        t2 = [1, 2, 2, 2, 1, 1, 1, int(not allowed)] + [int(allowed)] + [0]*7
        radius4 = sum(t % 2 for t in t2)
        assert radius4 == 5
        cap4 = radius4+4
        least_tail = [0]*(len(t2)+1)
        for i in reversed(range(len(t2))):
            least_tail[i] = least_tail[i+1] + t2[i] % 2
        costs = Counter()

        def visit(i, left, residue):
            if i == len(t2):
                if residue % q == 0:
                    costs[cap4-left] += 1
                return
            limit = isqrt(left-least_tail[i+1])
            lo, hi = (t2[i]-limit+1)//2, (t2[i]+limit)//2
            for digit in range(lo, hi+1):
                visit(i+1, left-(2*digit-t2[i])**2, residue+digit*syndrome[i])

        visit(0, cap4, 0)
        best4 = min(costs)
        assert (best4, costs[best4]) == ((5, 1) if allowed else (9, 3))
        print(f"physical d=1 b=2 n={n} q={q} A={multiplier} allowed={int(allowed)} "
              f"R={Fraction(radius4,4)} squared_distance={Fraction(best4,4)} "
              f"ties={costs[best4]}")


def main():
    for d in (2, 3):
        matches = matching_masks(d)
        limit = 1 << (d**3)
        if d == 2:
            selectors = list(range(limit))
        else:
            random = Random(20261205)
            nonmatches = {0, limit-1}
            while len(nonmatches) < 512:
                mask = random.randrange(limit)
                if mask not in matches:
                    nonmatches.add(mask)
            selectors = sorted(matches | nonmatches)
        assert len(matches) == (4 if d == 2 else 36)
        for base, family in ((2, "2^n"), (2, "2^n+1"), (3, "(3^n+1)/2")):
            yes = check_graph(d, base, family, selectors, selectors, matches)
            if d == 2:
                assert yes == 175
    tiny_cvp()


if __name__ == "__main__":
    main()
