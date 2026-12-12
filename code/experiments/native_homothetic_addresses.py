"""Certify the exponents and exhaust a finite native residue-class ball."""

from collections import Counter
from itertools import product

from flint import arb, ctx


def gaussian_series(q):
    """Enclose sum_{j in Z} q^(j²) by a geometric tail from j=9."""
    partial = 1 + 2 * sum(q ** (j * j) for j in range(1, 9))
    tail = 2 * q**81 / (1 - q**19)
    return partial.union(partial + tail)


def check_exponents():
    ctx.prec = 128
    pi = arb.pi()
    log_two = arb(2).log()
    log2 = lambda x: x.log() / log_two
    theta = lambda t: gaussian_series((-pi / t**2).exp())
    g = arb(2).sqrt().sqrt()
    s0 = arb(34) / 25
    u = arb(67310) / 10**6
    z = gaussian_series(1 / arb(26))
    count = log2(z) + u * log2(arb(26))
    cold = count - u * pi / (g**2 * log_two) + log2(theta((arb(3) / 8).sqrt() * s0))
    hot = count + log2(g * theta(s0 / 2) / s0)
    assert cold < arb("0.238383") and hot < arb("0.232931") and count < arb("0.423308")
    assert theta(arb(1)) / 2 < theta(s0 / 2) / s0
    assert 2 * pi * u < g**2 and 26 * (-pi / g**2).exp() > 1
    print("word / low-width / high-width exponents", *(v.str(13) for v in (count, cold, hot)))


def check_native_ball():
    p, omega = 17, 2
    evaluate = lambda z: sum(a * omega**j for j, a in enumerate(z)) % p
    energy = lambda z: sum(a * a for a in z)
    points = [z for z in product(range(-6, 7), repeat=4) if energy(z) <= 36 and not evaluate(z)]
    minimum = min(energy(z) for z in points if any(z))
    shell = [z for z in points if energy(z) == minimum]
    assert (minimum, len(shell)) == (5, 8)

    def same_class(x, f, m):
        diffs = tuple(a - b for a, b in zip(x, f))
        return all(d % m == 0 for d in diffs) and evaluate(tuple(d // m for d in diffs)) == 0

    parities = Counter(energy(x) for x in points if any(same_class(x, f, 2) for f in shell))
    assert sorted(parities.items()) == [(5, 8), (17, 16), (21, 16), (25, 16), (29, 8), (33, 32)]
    for m in (2, 3, 4, 5, 17):
        scores = Counter(energy(x) for x in points if any(same_class(x, f, m) for f in shell))
        for f in shell:
            exceptional = {f, tuple(-a for a in f)} if m == 2 else {f}
            lower = 3 * minimum if m == 2 else (m - 1) ** 2 * minimum
            assert all(energy(x) >= lower for x in points if x not in exceptional and same_class(x, f, m))
        print("degree 4, p=17, modulus", m, "winning residues through 36:", sorted(scores.items()))

    def gaussian_product(a, b, z):
        iz = (-z[2], -z[3], z[0], z[1])
        return tuple(a * x + b * y for x, y in zip(z, iz))

    # If ||f+gamma*z|| <= 6 and |gamma| >= sqrt(5), then ||z|| < 4.
    for a, b in ((2, 1), (2, -1), (2, 2)):
        winners = set()
        for f in shell:
            exceptional = {gaussian_product(u, v, f) for u, v in ((0, 0), (0, 1), (0, -1), (1, 0), (-1, 0))}
            for z in points:
                gz = gaussian_product(a, b, z)
                w = tuple(x + y for x, y in zip(f, gz))
                if energy(w) <= 36:
                    assert not evaluate(w)
                    if a * a + b * b == 5 and z not in exceptional:
                        assert energy(w) >= 3 * minimum
                    winners.add(w)
        print("Gaussian modulus", (a, b), "winning residues through 36:", sorted(Counter(map(energy, winners)).items()))


if __name__ == "__main__":
    check_exponents()
    check_native_ball()
