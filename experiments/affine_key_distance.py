"""Find a true physical key by descending its exact Hamming distance.

The local binary pairs admit 00, 10 and 01. A signed list of affine coordinate
flats represents a Boolean predicate on these keys. Each term has a product of
local distance polynomials. Integer packing evaluates this product exactly. At
the least occupied degree only, replace one local polynomial by its bit-one
part to read the count of closest keys with that bit set. All terms and all
refreshes are charged. For m pairs, the packed integer for one product has
O(m^2) bits. The product factorization used here is fixture-specific.
"""

from collections import Counter
from functools import cache
from itertools import product


@cache
def local(stride, center, mask, value):
    total = x_one = y_one = 0
    for digit in (0, 1, 2):
        if digit & mask == value:
            monomial = 1 << (stride * (digit ^ center).bit_count())
            total += monomial
            if digit == 1:
                x_one += monomial
            if digit == 2:
                y_one += monomial
    return total, x_one, y_one


class GradedCloud:
    def __init__(self, pairs, terms):
        self.pairs = pairs
        self.terms = tuple(terms)
        # Each individual coefficient is at most 3^pairs. The signed total
        # also has this bound once all terms of the Boolean predicate are added.
        self.stride = (3**pairs).bit_length()
        self.slot = (1 << self.stride) - 1
        self.work = Counter()

    def refresh(self, center):
        if not 0 <= center < 1 << (2 * self.pairs):
            raise ValueError("center outside the physical key space")
        self.work["refreshes"] += 1
        products = []
        signed = 0
        for sign, mask, value in self.terms:
            self.work["term transfers"] += 1
            whole = 1
            factors = []
            for j in range(self.pairs):
                shift = 2 * j
                factor = local(
                    self.stride, center >> shift & 3, mask >> shift & 3, value >> shift & 3
                )
                self.work["local factors"] += 1
                if not factor[0]:
                    break
                factors.append(factor)
                whole *= factor[0]
            else:
                signed += sign * whole
                products.append((sign, whole, factors))
        if not signed:
            return None
        assert signed > 0
        degree = ((signed & -signed).bit_length() - 1) // self.stride
        offset = degree * self.stride
        count = signed >> offset & self.slot
        bits = [0] * (2 * self.pairs)
        for sign, whole, factors in products:
            for j, (factor, x_one, y_one) in enumerate(factors):
                rest = whole // factor
                bits[2 * j] += sign * ((rest * x_one >> offset) & self.slot)
                bits[2 * j + 1] += sign * ((rest * y_one >> offset) & self.slot)
                self.work["one-bit coefficients"] += 2
        assert all(0 <= b <= count for b in bits)
        assert (
            sum(count - b if center >> j & 1 else b for j, b in enumerate(bits)) == count * degree
        )
        return degree, count, bits

    def descend(self, center):
        distances = []
        while True:
            result = self.refresh(center)
            if result is None:
                assert not distances
                return None, distances
            degree, count, bits = result
            assert not distances or degree == distances[-1] - 1
            distances.append(degree)
            if degree == 0:
                assert count == 1
                return center, distances
            j = next(j for j, b in enumerate(bits) if (b < count if center >> j & 1 else b > 0))
            center ^= 1 << j


def physical(pairs, terms):
    words = []
    for digits in product((0, 1, 2), repeat=pairs):
        word = sum(digit << (2 * j) for j, digit in enumerate(digits))
        weight = sum(sign for sign, mask, value in terms if word & mask == value)
        assert weight in (0, 1)
        if weight:
            words.append(word)
    return words


def exhaustive():
    pairs = 3
    # The final positive term restores the intersection of two holes.
    for terms in ([(1, 0, 0), (-1, 3, 1), (-1, 12, 8), (1, 15, 9)], [(1, 0, 0), (-1, 0, 0)]):
        cloud = GradedCloud(pairs, terms)
        actual = physical(pairs, terms)
        for center in range(1 << (2 * pairs)):
            expected = sorted(((w ^ center).bit_count(), w) for w in actual)
            query = cloud.refresh(center)
            if expected:
                distance = expected[0][0]
                winners = [w for d, w in expected if d == distance]
                assert query == (
                    distance,
                    len(winners),
                    [sum(w >> j & 1 for w in winners) for j in range(2 * pairs)],
                )
            else:
                assert query is None
            word, path = cloud.descend(center)
            if actual:
                assert word in winners and path[0] == distance
            else:
                assert word is None and not path
        print("small feasible keys", len(actual), "centers", 1 << (2 * pairs), dict(cloud.work))


def first_deviation_terms(pairs, prefix, targets):
    # The solver receives the holes. Target words are used only to construct
    # this test input and independently audit its output.
    terms = [(1, 0, 0)]
    for i in range(prefix, pairs):
        previous = (1 << (2 * i)) - 1
        mask = (1 << (2 * (i + 1))) - 1
        permitted = {w & mask for w in targets}
        for base in sorted({w & previous for w in targets}):
            for digit in (0, 1, 2):
                candidate = base | (digit << (2 * i))
                if candidate not in permitted:
                    terms.append((-1, mask, candidate))
    return terms


def rare_nearest(tied):
    pairs, prefix = 36, 8
    # Fix the first prefix pairs to 10 inside a cylinder. Leave all keys outside
    # untouched. Within it retain one or three designated suffixes.
    start = sum((1 if i < prefix else 3) << (2 * i) for i in range(pairs))
    if tied:
        targets = [
            sum((2 if i >= prefix and i % 3 == j else 1) << (2 * i) for i in range(pairs))
            for j in range(3)
        ]
    else:
        targets = [sum((1 if i < prefix or i % 2 == 0 else 2) << (2 * i) for i in range(pairs))]
    terms = first_deviation_terms(pairs, prefix, targets)
    cloud = GradedCloud(pairs, terms)
    # All closest keys of the unrestricted product lie in the cylinder. Each
    # bad suffix pair has exactly two distance-one repairs.
    initial = cloud.refresh(start)
    assert initial[:2] == (pairs - prefix, len(targets))
    majority = sum((2 * b > initial[1]) << j for j, b in enumerate(initial[2]))
    assert (majority in targets) != tied
    if tied:
        assert sum(sign for sign, mask, value in terms if majority & mask == value) == 0
    result, path = cloud.descend(start)
    assert result in targets and path == list(range(pairs - prefix, -1, -1))
    assert cloud.work["refreshes"] == len(path) + 1
    print(
        "large physical bits",
        2 * pairs,
        "base size",
        3**pairs,
        "true keys",
        3**pairs - 3 ** (pairs - prefix) + len(targets),
        "holes",
        len(terms) - 1,
        "codimensions",
        (2 * (prefix + 1), 2 * pairs),
        "initial background ties",
        2 ** (pairs - prefix),
        "true nearest",
        initial[1],
        "distance",
        path[0],
        "recovered",
        hex(result),
    )
    print("large total work", dict(cloud.work), "including one initial audit refresh")


if __name__ == "__main__":
    exhaustive()
    rare_nearest(False)
    rare_nearest(True)
