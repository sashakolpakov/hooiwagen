"""Exact shifted self-join from one nonnegative catalog in a native ideal."""

from bisect import bisect_left
from fractions import Fraction
from math import isqrt


def bounded_words(weights, radius, signed):
    word = [0] * len(weights)

    def visit(i, energy, total):
        if i == len(weights):
            yield tuple(word), energy, total
            return
        limit = isqrt(radius - energy)
        for digit in range(-limit if signed else 0, limit + 1):
            word[i] = digit
            yield from visit(i + 1, energy + digit * digit, total + weights[i] * digit)

    yield from visit(0, 0, 0)


class OrderedKeys:
    """Order statistics on a fixed sorted alphabet via a Fenwick tree."""

    def __init__(self, keys):
        self.keys = sorted(keys)
        self.counts = [0] * (len(self.keys) + 1)
        self.size = 0

    def earlier_neighbors_and_insert(self, key):
        index = bisect_left(self.keys, key) + 1
        count = 0
        i = index - 1
        while i:
            count += self.counts[i]
            i -= i & -i

        neighbors = []
        if self.size:
            ranks = {(count - 1) % self.size, count % self.size}
            for rank in sorted(ranks):
                pos = 0
                step = 1 << (len(self.keys).bit_length() - 1)
                while step:
                    nxt = pos + step
                    if nxt < len(self.counts) and self.counts[nxt] <= rank:
                        pos = nxt
                        rank -= self.counts[nxt]
                    step >>= 1
                neighbors.append(self.keys[pos])

        i = index
        while i < len(self.counts):
            self.counts[i] += 1
            i += i & -i
        self.size += 1
        return neighbors


def signed_orbit(word):
    orbit = set()
    for _ in word:
        orbit.add(word)
        orbit.add(tuple(-c for c in word))
        word = (-word[-1],) + word[:-1]
    return orbit


def run(n, p, omega, cap):
    assert pow(omega, n, p) == p - 1
    weights = [pow(omega, i, p) for i in range(n)]
    cheapest = {}
    count = 0
    for word, energy, total in bounded_words(weights[1:], cap // 2, signed=False):
        count += 1
        r = total % p
        record = energy, word
        if r not in cheapest or record < cheapest[r]:
            cheapest[r] = record

    ordered = OrderedKeys(cheapest)
    retained = []
    edge_count = 0
    for r in sorted(cheapest, key=lambda key: (cheapest[key][0], key)):
        energy_x, x = cheapest[r]
        for s in ordered.earlier_neighbors_and_insert(r):
            edge_count += 1
            energy_y, y = cheapest[s]
            pivot = (s - r + p // 2) % p - p // 2
            if pivot * pivot + energy_x + energy_y > cap:
                continue
            f = (pivot,) + tuple(u - v for u, v in zip(x, y))
            assert pivot and sum(w * c for w, c in zip(weights, f)) % p == 0
            q = sum(c * c for c in f)
            assert 0 < q <= cap
            retained.append((q, f))

    assert retained
    optimum = min(q for q, _ in retained)
    ground = [f for q, f in retained if q == optimum]
    observed = set().union(*(signed_orbit(f) for f in ground))

    # The physical ball enters only after constructing the complete edge law.
    exact = {
        f for f, q, total in bounded_words(weights, optimum, signed=True)
        if q and total % p == 0
    }
    assert observed <= exact and all(sum(c*c for c in f) == optimum for f in exact)
    print(f"n={n} p={p} cap={cap} catalog={count} keys={len(cheapest)} "
          f"edges={edge_count} retained={len(retained)} optimum={optimum} "
          f"ground_edges={len(ground)} mass={Fraction(len(ground), len(retained))} "
          f"signed_rotations_recovered={len(observed)}/{len(exact)}")


if __name__ == "__main__":
    for fixture in [(8, 3217, 279, 12), (16, 1153, 194, 5),
                    (8, 337, 191, 7), (16, 47809, 21588, 8)]:
        run(*fixture)
