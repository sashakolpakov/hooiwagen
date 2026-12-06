"""Exact cyclic substring renewal on a native first-shell branch.

The transfer stores counts, raw-score moments, extrema and the difference gcd.
Only the independent audit enumerates whole words.
"""

from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd


def neg(word):
    return tuple(-v for v in word)


def guards(n, forbidden):
    """Compile position-qualified literal patterns on x followed by -x."""
    blocked = [set() for _ in range(n)]
    prefixes = {()}
    for start, pat in forbidden:
        assert 1 <= len(pat) <= n
        for w in (pat, neg(pat)):
            prefixes.update(w[:j] for j in range(1, len(w) + 1))
        for pos in range(2 * n) if start is None else (start,):
            end = pos + len(pat) - 1
            blocked[end % n].add(neg(pat) if (end // n) % 2 else pat)
    states = sorted(prefixes)
    alphabet = (-1, 0, 1)
    trie = {}
    for i in range(n):
        for state in states:
            for digit in alphabet:
                extended = state + (digit,)
                if any(extended[-len(w) :] == w for w in blocked[i]):
                    continue
                nxt = extended
                while nxt not in prefixes:
                    nxt = nxt[1:]
                trie[i, state, digit] = nxt
    return states, trie


def merge(a, b):
    if a is None:
        return b
    if b is None:
        return a
    return (
        a[0] + b[0],
        a[1] + b[1],
        a[2] + b[2],
        min(a[3], b[3]),
        max(a[4], b[4]),
        gcd(a[5], b[5], a[3] - b[3]),
    )


def shift(a, dx):
    n, s, ss, low, high, stride = a
    return n, s + n * dx, ss + 2 * dx * s + n * dx * dx, low + dx, high + dx, stride


def admits(row, value):
    return (
        row is not None
        and row[3] <= value <= row[4]
        and (not row[5] or (value - row[3]) % row[5] == 0)
    )


@cache
def moments(forbidden=(), pins=()):
    n, prime, omega, target = 8, 241, 111, -241
    h = [(pow(omega, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)]
    states, trie = guards(n, forbidden)
    fixed = dict(pins)
    result = None
    for initial in states:
        dp = {(initial, 0, 0, 0, 0): (1, 0, 0, 0, 0, 0)}
        for i, hi in enumerate(h):
            new = {}
            for (state, e, f, r, s), row in dp.items():
                for digit in (fixed[i],) if i in fixed else (-1, 0, 1):
                    nxt = trie.get((i, state, digit))
                    if nxt is None:
                        continue
                    left = i % 2 == 0
                    a, b = e + left * digit * digit, f + (not left) * digit * digit
                    if a > 2 or b > 3:
                        continue
                    dx = hi * digit
                    key = nxt, a, b, (r + left * dx) % 2, (s + (not left) * dx) % 2
                    new[key] = merge(new.get(key), shift(row, dx))
            dp = new
        result = merge(result, dp.get((neg(initial), 2, 3, 0, target % 2)))
    return result


def pins_at(start, pat, n=8):
    return tuple(
        sorted(((start + j) % n, -x if ((start + j) // n) % 2 else x) for j, x in enumerate(pat))
    )


def residual_mass(row, c, target=-241):
    if row is None:
        return 0
    count, raw, square = row[:3]
    first = raw - count * target
    second = square - 2 * target * raw + count * target * target
    return count - 2 * c * first + c * c * second


def fit(row, target=-241):
    count, raw, square = row[:3]
    first = raw - count * target
    second = square - 2 * target * raw + count * target * target
    return Fraction(first, second) if second else Fraction(0)


def select(forbidden, depth=4, K=8):
    root = moments(forbidden)
    c = fit(root)
    mass = residual_mass(root, c)
    tested, candidates = 0, []

    def visit(pattern):
        nonlocal tested
        for digit in (-1, 0, 1):
            pat = pattern + (digit,)
            if pat < neg(pat):
                # The signed orbit event is unchanged by global negation.
                continue
            tested += 1
            updated = forbidden + ((None, pat),)
            w = 1 - residual_mass(moments(updated), c) / mass
            if w < Fraction(1, K):
                continue
            # Certify each orientation on its original unpruned superset.
            if all(not admits(moments((), pins_at(i, pat)), -241) for i in range(16)):
                candidates.append((w, pat))
            if len(pat) < depth:
                visit(pat)

    visit(())
    if not candidates:
        return None, tested
    w, pat = max(candidates)
    individual = max(
        residual_mass(moments(forbidden, pins_at(i, pat)), c) / mass for i in range(16)
    )
    return (pat, w, individual), tested


def brute(forbidden):
    prime, omega = 241, 111
    h = [(pow(omega, i, prime) + 120) % prime - 120 for i in range(8)]
    words = []
    for x in product((-1, 0, 1), repeat=8):
        if sum(z * z for z in x[::2]) != 2 or sum(z * z for z in x[1::2]) != 3:
            continue
        a = sum(i * j for i, j in zip(h[::2], x[::2]))
        b = sum(i * j for i, j in zip(h[1::2], x[1::2]))
        if a % 2 or b % 2 != 1:
            continue
        stream = x + neg(x) + x
        if any(
            any(stream[i : i + len(pat)] == pat for i in (range(16) if start is None else (start,)))
            for start, pat in forbidden
        ):
            continue
        words.append((x, a + b))
    return words


def audit(forbidden):
    rows = brute(forbidden)
    exact = None
    for _, y in rows:
        exact = merge(exact, (1, y, y * y, y, y, 0))
    assert exact == moments(forbidden)
    return len(rows), sum(raw == -241 for _, raw in rows)


def replay():
    forbidden = ()
    assert audit(forbidden) == (192, 1)
    for _ in range(2):
        result, tests = select(forbidden)
        if result is None:
            break
        pat, orbit, individual = result
        after = forbidden + ((None, pat),)
        n, hits = audit(after)
        assert hits == 1
        print(
            "pattern",
            pat,
            "orbit",
            orbit,
            "largest orientation",
            individual,
            "tests",
            tests,
            "remaining",
            n,
            "genuine",
            hits,
        )
        if not forbidden:
            assert individual < Fraction(1, 8) <= orbit
        forbidden = after
    assert forbidden
    # Nonclosed qualified patterns exercise both types of signed boundary.
    audit(((14, (1, 0, -1)), (7, (0, 1, 1, -1)), (1, (-1, 0))))


if __name__ == "__main__":
    replay()
