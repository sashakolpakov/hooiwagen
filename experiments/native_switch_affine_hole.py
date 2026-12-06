"""Learn the missing affine plane of the degree-16 native switch chart."""

from collections import Counter
from itertools import product

from congruence_dither_anchors import SplitBall, energy

# Written switch graph for the odd chart. Bit one emits a negative digit.
SITES = (0, 1, 2, 3, 6, 9, 11)
CORE = frozenset((2, 9, 11))
EXTRA = {0: 1, 1: 1, 3: 1, 6: 0}
STATES = tuple(product((0, 1), repeat=2))


def switch_graph():
    return tuple(
        {
            (escaped, odd): tuple(
                (
                    escaped or (site in EXTRA and bit != EXTRA[site]),
                    odd ^ (site in CORE and bit),
                )
                for bit in (0, 1)
            )
            for escaped, odd in STATES
        }
        for site in SITES
    )


def price_hole(graph, prefix, mask, value):
    fixed = sum(bit << i for i, bit in enumerate(prefix))
    remaining = len(graph) - len(prefix)
    if mask >> len(prefix):
        cube = 1 << (remaining - 1)
    else:
        cube = (1 << remaining) if (fixed & mask).bit_count() % 2 == value else 0
    rows = Counter({((0, 0), 0): 1})
    for i, layer in enumerate(graph):
        choices = (prefix[i],) if i < len(prefix) else (0, 1)
        following = Counter()
        for (state, parity), count in rows.items():
            for bit in choices:
                following[layer[state][bit], parity ^ (bit & (mask >> i))] += count
        rows = following
    accepted = sum(
        n
        for ((escaped, odd), parity), n in rows.items()
        if (escaped or odd) and parity == value
    )
    assert accepted <= cube
    return cube - accepted


def normals(basis, dimension):
    pivots = sorted(basis)
    for free in range(dimension):
        if free in basis:
            continue
        normal = 1 << free
        for pivot in pivots:
            if (normal & basis[pivot]).bit_count() % 2:
                normal ^= 1 << pivot
        yield normal


def acquire_hole(graph):
    calls = 0

    def missing(prefix=(), mask=0, value=0):
        nonlocal calls
        calls += 1
        return price_hole(graph, prefix, mask, value)

    def witness(mask, value):
        prefix = ()
        for _ in graph:
            prefix += (0,) if missing(prefix + (0,), mask, value) else (1,)
        assert missing(prefix, mask, value) == 1
        return sum(bit << i for i, bit in enumerate(prefix))

    total = missing()
    if not total:
        return None, (), 0, calls
    origin = witness(0, 0)
    basis = {}
    while True:
        for normal in normals(basis, len(graph)):
            opposite = 1 ^ ((origin & normal).bit_count() % 2)
            if missing((), normal, opposite):
                delta = origin ^ witness(normal, opposite)
                while delta.bit_length() - 1 in basis:
                    delta ^= basis[delta.bit_length() - 1]
                assert delta
                basis[delta.bit_length() - 1] = delta
                break
        else:
            break
    if total != 1 << len(basis):
        raise ValueError("The acquired affine hull contains additional assignments")
    return origin, tuple(basis.values()), total, calls


def main():
    graph = switch_graph()
    origin, basis, total, queries = acquire_hole(graph)
    assert origin is not None and len(basis) == 2 and total == 4
    p, omega, cap = 47809, 21588, 8
    powers = tuple(pow(omega, i, p) for i in range(16))
    native = []
    for coefficients in product((0, 1), repeat=len(basis)):
        assignment = origin
        for coefficient, row in zip(coefficients, basis, strict=True):
            if coefficient:
                assignment ^= row
        word = [0] * 16
        word[13] = 1
        for i, site in enumerate(SITES):
            word[site] = 1 - 2 * (assignment >> i & 1)
        assert sum(d * d for d in word) == cap
        if sum(a * b for a, b in zip(word, powers, strict=True)) % p == 0:
            native.append(tuple(word))
    assert len(native) == 1
    audited = {word for word in SplitBall(p, powers, cap).fiber(0, cap) if any(word)}
    assert native[0] in audited and min(map(energy, audited)) == cap
    print(
        f"switches={len(graph)} accepted={(1 << len(graph)) - total} "
        f"hole_dimension={len(basis)} hole_size={total} count_queries={queries}"
    )
    print(f"original_energy={cap} word={native[0]}")


if __name__ == "__main__":
    main()
