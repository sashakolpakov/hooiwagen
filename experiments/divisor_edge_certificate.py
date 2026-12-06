"""Exact native first-shell, principal ideal and conductor-edge certificate.

Run with python3 and python-flint. The finite shell verifier is for cap four.
Two energy-five LLL rows also generate the native ideal, although their
cofactor ideals and all conjugates have zero overlap with every minimum's
cofactor. This concerns those two anchors, not the entire LLL basis (which
also contains minima), additive combinations, or other window sources.
"""

from itertools import combinations, product
from math import comb, gcd

from flint import fmpz, fmpz_poly
from folded_anchor_windows import evaluate, native_basis, reduce_rows


def first_shell(n, p, root):
    """Enumerate the signed-rotation pin x[0]=1; a single double is checked apart."""
    assert fmpz(p).is_prime() and pow(root, n, p) == p - 1
    powers = [pow(root, j, p) for j in range(n)]
    assert all(2 * v % p for v in powers)
    counts = []
    for energy in range(1, 5):
        words = []
        for sites in combinations(range(1, n), energy - 1):
            for signs in product((-1, 1), repeat=energy - 1):
                if (1 + sum(c * powers[j] for j, c in zip(sites, signs))) % p:
                    continue
                word = [0] * n
                word[0] = 1
                for site, sign in zip(sites, signs):
                    word[site] = sign
                words.append(tuple(word))
        counts.append(len(words))
        if words:
            return energy, counts, words
    raise ValueError("no word through four")


def signed_rotation_orbit(word):
    result = set()
    for _ in range(len(word)):
        result.add(word)
        result.add(tuple(-v for v in word))
        word = (-word[-1],) + word[:-1]
    return result


def conductor_determinants(word):
    """Return Delta_m = determinant of the coefficient Gram of f times O_m."""
    n = len(word)
    x = fmpz_poly([0, 1])
    f = fmpz_poly(list(word))
    conjugate = fmpz_poly([word[0]] + [-word[n - j] for j in range(1, n)])
    profile = f * conjugate % (x**n + 1)
    delta = {}
    m = n
    while m:
        relative_mean = fmpz_poly([profile[j * (n // m)] for j in range(m)])
        delta[m] = int((x**m + 1).resultant(relative_mean))
        assert delta[m] > 0
        m //= 2
    return delta


def short_generator_obstruction(n, p, root, minimum_norm):
    """Check (g,h)=P and coprimality of every conjugate anchor window.

    If T_g=(g)P^-1, then N(T_g)=|N(g)|/p. Coprime rational ideal norms
    force coprime ideals, also after any Galois conjugation of T_g. Since
    (g,h) is contained in P and its norm divides gcd(|N(g)|,|N(h)|)=p,
    the two displayed short anchors generate P exactly.
    """
    rows = reduce_rows(native_basis(n, p, root), 0.99)
    modulus = fmpz_poly([1] + [0] * (n - 1) + [1])
    cofactor = minimum_norm // p
    records = []
    for index in (27, 59):
        word = rows[index]
        assert sum(c * c for c in word) == 5
        assert evaluate(word, root, p) == 0
        norm = abs(int(modulus.resultant(fmpz_poly(word))))
        assert norm % p == 0 and gcd(norm // p, cofactor) == 1
        records.append((index, norm, [(i, c) for i, c in enumerate(word) if c]))
    assert [norm // p for _, norm, _ in records] == [10437828481, 1088156161]
    assert gcd(*(norm for _, norm, _ in records)) == p
    return records


def main():
    n, p, root = 64, 78977, 51892
    assert 2 ** (n // 4) <= p < 2 ** (n // 4 + 1)
    energy, counts, words = first_shell(n, p, root)
    assert counts == [0, 0, 0, 4] and energy == 4
    f = fmpz_poly(list(words[0]))
    x = fmpz_poly([0, 1])
    assert f == 1 + x + x**4 - x**46
    assert set(words) <= signed_rotation_orbit(words[0])
    norm = int((x**n + 1).resultant(f))

    # Try the dyadic prime and each pair above the first other split prime.
    ell = 2 * n + 1
    while ell == p or not fmpz(ell).is_prime():
        ell += 2 * n
    roots = [u for u in range(ell) if pow(u, n, ell) == ell - 1]
    matched = [u for u in roots if int(f(u)) % ell == 0]
    assert ell == 257 and len(roots) == n and matched == [9, 25]
    assert norm == 2 * p * ell**2 == 10432703746
    assert int(f(root)) % p == 0 and int(f(1)) % 2 == 0
    # Every displayed prime contributes valuation one by the absolute norm.
    assert norm * 19**32 < 40**32  # mu / g(fR) > 19/10

    delta = conductor_determinants(words[0])
    assert delta[n] == norm**2
    # For g=(1-X)f up to a root, the raw principal guide gR has first
    # child (1-X^2)f O_32. Its ratio exceeds sqrt(e), using e < 87/32.
    assert delta[32] * 32**16 > p * ell**2 * 87**16
    for m in delta:
        if m < n:
            assert 8 ** (2 * m) * delta[m] ** 2 < 13 ** (2 * m) * delta[2 * m]
    assert delta[32] * 5**32 > 16**32  # 4 / g(f O_32) < 5/4
    anchors = short_generator_obstruction(n, p, root, norm)
    print("minimum and signed pins:", energy, counts, "one orbit")
    print("principal ideal: dyadic * native * split roots", matched, "above", ell)
    print(
        "number of input-selected unordered auxiliary pairs with repetitions:",
        comb(n + 1, 2),
    )
    print("normalized trace Gram determinants by degree:", delta)
    print("all edge ratios < 13/8; after first edge 4/g < 5/4")
    print("energy-five native LLL anchors (row, absolute norm, signed word):", anchors)
    print(
        "gcd of anchor norms:",
        gcd(*(value for _, value, _ in anchors)),
        "= p; hence (g,h)=P",
    )
    print(
        "minimum cofactor norm:", norm // p, "; coprime to both anchor cofactor norms"
    )
    print(
        "every Galois-conjugate layer window of these two anchors has zero matched mass"
    )


if __name__ == "__main__":
    main()
