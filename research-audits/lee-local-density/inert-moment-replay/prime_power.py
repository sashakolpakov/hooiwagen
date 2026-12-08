"""Split four-way mod-3 floor collisions by lifting raw odd moments to modulus 9.

Two independent checks use both forward and inverse raw jets, and test the
necessity examples at modulus 3. Requires python-flint 0.9.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product

from flint import fmpq_poly, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from check import unique_solution


class Unramified:
    def __init__(self, modulus):
        self.g = fmpq_poly(modulus)
        self.f = len(modulus)-1
        self.order = 4*self.f
        mod3 = fmpz_mod_poly_ctx(3)(modulus)
        self.field = fq_default_ctx(modulus=mod3, var="a")
        self.polys = fq_default_poly_ctx(self.field)
        self.powers = [self.mod9(fmpq_poly([0, 1])**i) for i in range(self.order)]
        assert self.mod9(fmpq_poly([0, 1])**self.order) == self.powers[0]
        assert self.powers[self.order//2] == (8,) + (0,)*(self.f-1)
        self.inverse_lookup = {self.field.gen()**((-i) % self.order): i
                               for i in range(self.order)}

    def mod9(self, x):
        reduced = x % self.g
        return tuple(int(reduced[i]) % 9 for i in range(self.f))

    def moment(self, word, odd):
        powers = [self.powers[(odd*i) % self.order] for i in word]
        return tuple(sum(v[j] for v in powers) % 9 for j in range(self.f))

    @lru_cache(maxsize=None)
    def jet(self, values):
        # The lift need not consist of Teichmueller representatives. The
        # derivative recurrence computes the exact rational exponential.
        series = [fmpq_poly([1])]
        lifts = [fmpq_poly(list(v)) for v in values]
        for degree in range(1, 2*len(values)+1):
            numerator = sum((b * series[degree-2*j-1] for j, b in enumerate(lifts)
                             if 2*j+1 <= degree), fmpq_poly([]))
            series.append((2*numerator % self.g) / degree)
        jet = []
        for coefficient in series:
            residue = []
            for i in range(self.f):
                c = coefficient[i]
                denominator = int(c.denominator)
                if denominator % 3 == 0:
                    return None
                residue.append(int(c.numerator) * pow(denominator, -1, 3) % 3)
            jet.append(self.field(residue))
        return tuple(jet)

    def decode(self, forward, inverse=None, parity=None, precision=None):
        k = len(forward)
        if precision is None:
            precision = (9,)*k
        def agrees(proposed, target, direction):
            return all(all((x-y) % precision[j] == 0 for x, y in
                           zip(self.moment(proposed, direction*(2*j+1)), value))
                       for j, value in enumerate(target))
        maximum = k if inverse is None else 2*k
        assert inverse is None or parity in (0, 1)
        jets = [self.jet(forward)]
        if inverse is not None:
            jets.append(self.jet(inverse))
        if any(jet is None for jet in jets):
            return None
        zero, one = self.field.zero(), self.field.one()
        for degree in range(maximum+1):
            if parity is not None and degree % 2 != parity:
                continue
            # Test each exact degree so the genuine reduced denominator is
            # unique with constant coefficient 1, including a repeated root.
            rows, rhs = [], []
            for reverse, jet in enumerate(jets):
                for i in range(1, 2*k+1):
                    row = []
                    for j in range(degree+1):
                        pos = degree-j if reverse else j
                        coefficient = jet[i-pos] if i >= pos else zero
                        if i == pos:
                            coefficient -= one if i % 2 == 0 else -one
                        row.append(coefficient)
                    rows.append(row[1:])
                    rhs.append(-row[0])
            solution = unique_solution(rows, rhs)
            if solution is None:
                continue
            denominator = self.polys([one, *solution])
            if denominator.degree() != degree:
                continue
            word = []
            for t, multiplicity in denominator.roots():
                if t in self.inverse_lookup:
                    word.extend([self.inverse_lookup[t]] * multiplicity)
            if len(word) != degree or any(i+self.order//2 in word for i in word):
                continue
            if not agrees(word, forward, 1):
                continue
            if inverse is not None and not agrees(word, inverse, -1):
                continue
            return tuple(sorted(word))
        return None


def halves(ambient_value, r, lane):
    # alpha^2=beta. At odd r the public basis is (1,beta,alpha^r,alpha^r beta).
    even = (ambient_value[0], ambient_value[2])
    odd = fmpq_poly([ambient_value[1], ambient_value[3]])
    adjust = lane.powers[(-(r-1)//2) % lane.order]
    return even, lane.mod9(odd * fmpq_poly(list(adjust)))


def floor_decoder(raw, lane):
    components = [halves(value, 2*j+1, lane) for j, value in enumerate(raw)]
    word = []
    for v in (0, 1):
        b = tuple(pair[v] for pair in components)
        part = lane.decode(b)
        if part is None or len(part) != 2 or {j % 2 for j in part} != {0, 1}:
            return None
        word.extend(v+2*j for j in part)
    return tuple(sorted(word, key=lambda i: i % 4))


def independent_moment(word, odd):
    # Work first in Z[X]/(X^8+1), then reduce by the chosen quartic mod 9.
    raw = [0]*8
    for i in word:
        j = i*odd % 16
        raw[j % 8] += 1 if j < 8 else -1
    for j in reversed(range(4, 8)):
        raw[j-2] -= 4*raw[j]
        raw[j-4] += raw[j]
    return tuple(i % 9 for i in raw[:4])


def run():
    # (X^4+4X²-1)(X^4-4X²-1) = X^8-18X^4+1. Each mod-3
    # factor is irreducible because 3 has order 4 modulo 16.
    ambient = Unramified([-1, 0, 4, 0, 1])
    lane = Unramified([-1, 4, 1])
    old, floor = defaultdict(list), {}
    for word in product(*(range(v, 16, 4) for v in range(4))):
        b = tuple(independent_moment(word, r) for r in (1, 3))
        assert tuple(ambient.moment(word, r) for r in (1, 3)) == b
        lifted_frobenius = sum((c*fmpq_poly(list(ambient.powers[(3*i) % 16]))
                                for i, c in enumerate(b[0])), fmpq_poly([]))
        assert ambient.mod9(lifted_frobenius) == b[1]
        assert b not in floor and floor_decoder(b, lane) == word
        floor[b] = word
        old[tuple(tuple(x % 3 for x in v) for v in b)].append(word)
    assert Counter(map(len, old.values())) == {4: 64}
    negatives = set()
    for b in floor:
        for delta in (1, 3):
            corrupted = ((b[1][0]+delta) % 9,) + b[1][1:]
            negatives.add((b[0], corrupted))
    assert negatives.isdisjoint(floor)
    assert all(floor_decoder(b, lane) is None for b in negatives)
    print(f"n=8, p=3, k=2, four floor slots: {len(old)} four-way mod-3 fibers; "
          f"{len(floor)} occupied mod-9 tuples, all recovered, {len(negatives)} rejected controls.")

    # Both jets are supplied separately. <3> mod 16 does not contain -1.
    # This enumerates all integer vectors of Lee weight zero through four.
    truth = {}
    by_weight = Counter()
    mixed = set()
    for weight in range(5):
        for word in combinations_with_replacement(range(16), weight):
            if any(i+8 in word for i in word):
                continue
            pos = tuple(independent_moment(word, r) for r in (1, 3))
            neg = tuple(independent_moment(word, r) for r in (-1, -3))
            key = pos, neg, weight % 2
            assert key not in truth and ambient.decode(*key) == word
            truth[key] = word
            by_weight[weight] += 1
            if weight <= 3:
                precision = (3, 9, 3)
                data = tuple(tuple(i % modulus for i in independent_moment(word, r))
                             for r, modulus in zip((1, 3, 5), precision))
                assert data not in mixed and ambient.decode(data, precision=precision) == word
                mixed.add(data)
    assert by_weight[4] == 2816 and len(truth) == 3649
    assert any(ambient.jet(b) is None for b in [
        ((0,0,0,0),(1,0,0,0)), ((0,0,0,0),(0,1,0,0))])
    # Changing representatives by multiples of 9 preserves every recovered
    # coefficient; include the x=3 case where the residue moments vanish.
    for word in [(), (0, 0, 0), (2, 2, 2, 2), (1, 6, 8, 8)]:
        values = tuple(independent_moment(word, r) for r in (1, 3))
        lifted = tuple(tuple(x + 9*(i-2*j-1) for i, x in enumerate(v))
                       for j, v in enumerate(values))
        assert ambient.jet(values) == ambient.jet(lifted)
    print(f"both supplied jets and parity mod 9: all {len(truth)} signed words recovered; "
          f"Lee-weight census {dict(sorted(by_weight.items()))}.")
    print(f"one jet, k=3, precisions (3,9,3): all {len(mixed)} words of Lee weight at most 3 recovered.")
    # At modulus 3 compare +1 and -2 (one jet) and +3 and -3 (both
    # jets and parity), including all four odd powers used in this fixture.
    for a, b in [((0,), (8,8)), ((0,0,0), (8,8,8))]:
        for r in (1, 3, -1, -3):
            assert all((x-y) % 3 == 0 for x,y in
                       zip(independent_moment(a,r), independent_moment(b,r)))
    print("Mod-3 threshold controls: +1 and -2 collide; +3 and -3 also have the same parity.")


if __name__ == "__main__":
    run()
