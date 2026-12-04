"""Exact finalist for the two-sublines energy-five sieve. Requires python-flint."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import count

from flint import fmpq_poly, fmpz
from two_anchor_grade_five import orbit, pure_five
from two_anchor_subline_renewal import (
    AUX,
    ETA,
    MODULUS,
    ONE,
    M,
    N,
    Y,
    anchor_pool,
    determinant,
    independent_counts,
    native,
    polynomial,
    reading,
    signed_terms,
    squared,
)


def conjugate(z):
    return fmpq_poly([v if j % 2 == 0 else -v for j, v in enumerate(z)])


def hermitian(v, w, V, W):
    a, b = v
    c, d = w
    A, B = V
    C, D = W
    return a * C - c * A, c * B - a * D, d * A - b * C, b * D - d * B


def eliminate(h, k):
    a, b, c, d = h
    e, f, g, j = k
    return a * f - e * b, a * j + c * f - e * d - g * b, c * j - g * d


@lru_cache(None)
def sqrt_setup(p):
    h, s = p - 1, 0
    while h % 2 == 0:
        h //= 2
        s += 1
    a = next(a for a in count(2) if pow(a, (p - 1) // 2, p) == p - 1)
    return h, s, pow(a, h, p)


def sqrt_mod(x, p):
    if not x:
        return 0
    if pow(x, (p - 1) // 2, p) != 1:
        return None
    h, s, c = sqrt_setup(p)
    t, r = pow(x, h, p), pow(x, (h + 1) // 2, p)
    while t != 1:
        y, i = t, 0
        while y != 1:
            y = y * y % p
            i += 1
        z = pow(c, 2 ** (s - i - 1), p)
        r = r * z % p
        c = z * z % p
        t = t * c % p
        s = i
    assert r * r % p == x
    return r


def roots(coefficients, p):
    a, b, c = coefficients
    if not a:
        if not b:
            return [(0, 1)] if c else None
        return [(0, 1), (1, -c * pow(b, -1, p) % p)]
    s = sqrt_mod((b * b - 4 * a * c) % p, p)
    if s is None:
        return []
    return [(1, z) for z in {(-b + h) * pow(2 * a, -1, p) % p for h in (s, -s)}]


def gauges():
    p, eta = AUX, ETA
    while True:
        for j in range(1, 2 * M, 2):
            yield p, pow(eta, j, p)
        p += 2 * M
        while not fmpz(p).is_prime():
            p += 2 * M
        eta = next(
            pow(a, (p - 1) // (2 * M), p)
            for a in count(2)
            if pow(a, (p - 1) // 2, p) == p - 1
        )


def build_table(p, eta):
    powers = [pow(eta, j, p) for j in range(M)]
    banks = {3: {}, 4: {}}

    def insert(bank, key, encoded):
        old = bank.get(key)
        if old is None:
            bank[key] = encoded
        elif isinstance(old, int):
            bank[key] = [old, encoded]
        else:
            old.append(encoded)

    for grade in (3, 4):
        for terms in signed_terms(grade):
            encoded = 0
            for site, sg in terms:
                encoded = 64 * encoded + site + (M if sg < 0 else 0)
            insert(banks[grade], reading(terms, powers, p), encoded)
    for j in range(M):
        for bit in (0, 1):
            insert(
                banks[4],
                (2 if not bit else -2) * powers[j] % p,
                (1 << 29) + 2 * j + bit,
            )
    return banks


def decode(v, grade):
    if v & (1 << 29):
        return ((v % 64 // 2, -2 if v % 2 else 2),)
    terms = []
    for _ in range(grade):
        c = v % 64
        terms.append((c % M, -1 if c >= M else 1))
        v //= 64
    return tuple(terms)


def price_shortlist(shortlist=None, prime=70657, omega=315):
    """Consume a stream of (i,j,k,l) tuples; return successful pair -> verified orbit set."""
    anchors, lower_pure = anchor_pool(prime, omega)
    full_fixture = shortlist is None and (prime, omega) == (70657, 315)
    if shortlist is None:
        from conductor_subline_sieve import survivors

        shortlist = survivors(anchors)
    assert not lower_pure
    pure = pure_five(prime, omega)

    @lru_cache(None)
    def indep(i, j):
        return bool(determinant(anchors[i], anchors[j]))

    @lru_cache(None)
    def fullrow(i, j):
        v, w = anchors[i], anchors[j]
        return tuple(
            c % MODULUS
            for c in hermitian(v, w, tuple(map(conjugate, v)), tuple(map(conjugate, w)))
        )

    @lru_cache(None)
    def anchor_at(i, p, eta):
        def read(q):
            value = 0
            for c in reversed(list(q)):
                value = (value * eta + int(c)) % p
            return value

        return tuple(map(read, anchors[i]))

    @lru_cache(None)
    def modrow(i, j, p, eta):
        return tuple(
            c % p
            for c in hermitian(
                anchor_at(i, p, eta),
                anchor_at(j, p, eta),
                anchor_at(i, p, -eta),
                anchor_at(j, p, -eta),
            )
        )

    def contains(i, j, word):
        if not indep(i, j):
            return not determinant(anchors[i], word)
        a, b = determinant(anchors[i], word), determinant(anchors[j], word)
        return not (a * conjugate(b) - b * conjugate(a)) % MODULUS

    stats = Counter()
    seen = defaultdict(set)
    alternative = defaultdict(list)

    def make_gauge(p, eta):
        table = build_table(p, eta)
        lights = [(ONE, 1, 1)] + [
            (1 + sg * Y**j, (1 + sg * pow(eta, j, p)) % p, 2)
            for j in range(1, M // 2 + 1)
            for sg in (-1, 1)
        ]
        # This ambient set uses no native prime or root. A single membership
        # check rules out all normalized half-word shapes in one orientation.
        attainable = set()
        for _, key, e in lights:
            inverse_key = pow(key, -1, p)
            attainable.update(h * inverse_key % p for h in table[5 - e])
        return table, lights, attainable

    def check(pair, point, p, data):
        table, lights, attainable = data

        def accept(word):
            if native(word, prime, omega) and all(contains(*s, word) for s in pair):
                assert sum(map(squared, word)) == 5
                seen[pair].add(orbit(word))

        for ori in (0, 1):
            h, z = point[ori], point[1 - ori]

            def orient(a, b, ori=ori):
                return (b, a) if ori else (a, b)

            if not z:
                for q in pure:
                    accept(orient(q, fmpq_poly()))
            if not h:
                continue
            slope = z if h == 1 else z * pow(h, -1, p) % p
            stats["ambient slope tests"] += 1
            if slope not in attainable:
                continue
            for light, key, e in lights:
                recs = table[5 - e].get(key * slope % p)
                if recs is None:
                    continue
                for r in [recs] if isinstance(recs, int) else recs:
                    stats["exact physical trials"] += 1
                    accept(orient(light, polynomial(decode(r, 5 - e))))

    primary = make_gauge(AUX, ETA)

    def consume(pair, point, p, eta):
        if (p, eta) == (AUX, ETA):
            check(pair, point, p, primary)
        else:
            alternative[p, eta].append((pair, point))

    for i, j, k, l in shortlist:
        assert 0 <= i < j < len(anchors) and 0 <= k < l < len(anchors)
        pair = tuple(sorted(((i, j), (k, l))))
        stats["shortlist entries"] += 1
        if not indep(i, j) or not indep(k, l):
            base = (i, j) if not indep(i, j) else (k, l)
            other = (k, l) if base == (i, j) else (i, j)
            if contains(*other, anchors[base[0]]):
                for p, eta in gauges():
                    point = anchor_at(base[0], p, eta)
                    if any(point):
                        consume(pair, point, p, eta)
                        break
            stats["singleton cases"] += 1
            continue
        for p, eta in gauges():
            coeff = tuple(
                c % p for c in eliminate(modrow(i, j, p, eta), modrow(k, l, p, eta))
            )
            solutions = roots(coeff, p)
            if solutions is not None:
                for point in solutions:
                    consume(pair, point, p, eta)
                break
            if not any(x % MODULUS for x in eliminate(fullrow(i, j), fullrow(k, l))):
                stats["coincident sublines"] += 1
                break
            stats["retried projections"] += 1
    primary = None
    for (p, eta), work in alternative.items():
        data = make_gauge(p, eta)
        for pair, point in work:
            check(pair, point, p, data)
        del data
    true = independent_counts(prime, omega)
    assert true[:4] == [0] * 4
    pool = set().union(*seen.values()) if seen else set()
    if full_fixture:
        assert stats["shortlist entries"] == 1835605
        assert len(seen) == 15 and len(pool) == 3
        assert true[4] == 21 * 2 * N
    print(
        "finalist",
        dict(stats),
        "successful pairs",
        len(seen),
        "physical orbits",
        len(pool),
        "all native first-shell orbits",
        true[4] // (2 * N),
        flush=True,
    )
    for word in sorted(pool):
        pair = next(keys for keys, words in sorted(seen.items()) if word in words)
        print(
            "word",
            tuple((j, c) for j, c in enumerate(word) if c),
            "from",
            pair,
            flush=True,
        )
    return dict(seen)


if __name__ == "__main__":
    import sys

    def input_pairs(lines):
        for line in lines:
            if line.strip() and not line.startswith("#"):
                yield tuple(map(int, line.split()[:4]))

    if len(sys.argv) == 1:
        price_shortlist()
    else:
        with open(sys.argv[1]) as stream:
            price_shortlist(input_pairs(stream))
