"""An input HNF row supplies masked site readings on a native nonzero coset."""

from itertools import combinations
from math import comb, isqrt
from random import Random

from translated_phase_probes import evaluate, stable_base

N, P, ROOT, CAP = 8, 337, 191, 6
ROOTS = [pow(ROOT, j, P) for j in range(1, 2 * N, 2)]


def row_reduce(rows):
    arr = [[x % P for x in row] for row in rows]
    pivots = []
    for i in range(len(arr[0])):
        k = len(pivots)
        u = next((j for j in range(k, len(arr)) if arr[j][i]), None)
        if u is None:
            continue
        arr[k], arr[u] = arr[u], arr[k]
        inv = pow(arr[k][i], -1, P)
        arr[k] = [v * inv % P for v in arr[k]]
        for j, row in enumerate(arr):
            if j != k:
                arr[j] = [(v - row[i] * w) % P for v, w in zip(row, arr[k])]
        pivots.append(i)
        if len(pivots) == len(arr):
            break
    return arr, pivots


def crt(readings):
    return [
        sum(v * pow(r, -i, P) for r, v in readings.items()) * pow(N, -1, P) % P
        for i in range(N)
    ]


def programs(supplier, cap):
    rng = Random(614)
    cubic = {
        r: [rng.randrange(P), rng.randrange(1, P), rng.randrange(P), rng.randrange(P)]
        for r in ROOTS[: N // 2]
    }
    obs = {r: [] for r in ROOTS}
    for t in range(8):
        local = {}
        for r, (a0, a1, b0, b1) in cubic.items():
            local[r] = (a0 + a1 * t) % P
            local[-r % P] = (b0 + b1 * t + t**3) % P
        center, _ = stable_base([0] * N, cap, crt(local), P)
        for r in ROOTS:
            a, b = evaluate(center, r, P), evaluate(center, -r, P)
            assert (a, b) == (local[r], local[-r % P])
            z, w = (
                (evaluate(supplier, r, P) - a) % P,
                (evaluate(supplier, -r, P) - b) % P,
            )
            if z or w:
                # A site-specific fixed projectivity, not passed to the fitter.
                num, den = ((r * z + w) % P, (z + (r + 2) * w) % P)
                assert (r * (r + 2) - 1) % P
                obs[r].append((a, b, num, den))
    return obs


def fit(observations):
    points = set()
    for sub in combinations(observations, 5):
        rows = [(h1 * a, h1 * b, h1, -h0 * a, -h0 * b, -h0) for a, b, h0, h1 in sub]
        arr, pivots = row_reduce(rows)
        if len(pivots) != 5:
            continue
        free = next(i for i in range(6) if i not in pivots)
        vector = [0] * 6
        vector[free] = 1
        for i, row in zip(pivots, arr):
            vector[i] = -row[free] % P
        a, b, c, d, e, f = vector
        det = (a * e - b * d) % P
        if det:
            points.add(
                (
                    (b * f - c * e) * pow(det, -1, P) % P,
                    (c * d - a * f) * pow(det, -1, P) % P,
                )
            )
    return points


def ball(n, cap):
    if not n:
        yield ()
        return
    for a in range(-isqrt(cap), isqrt(cap) + 1):
        for tail in ball(n - 1, cap - a * a):
            yield (a,) + tail


def dyadic_grade(word):
    """Valuation below (1-X)^n=(2), computed by expansion in X-1 modulo 2."""
    return next(
        (j for j in range(N) if sum(comb(i, j) * word[i] for i in range(j, N)) % 2),
        None,
    )


def price(roots, values, cap):
    """Enumerate four bounded digits; solve the remaining four in one residue field."""
    half = N // 2
    vand = [[pow(r, j, P) for j in range(half, N)] for r in roots]
    matrix, pivots = row_reduce(
        [row + [int(i == j) for j in range(half)] for i, row in enumerate(vand)]
    )
    assert pivots == list(range(half))
    inverse = [row[half:] for row in matrix]
    output = set()
    for head in ball(half, cap):
        rhs = [(val - evaluate(head, r, P)) % P for r, val in zip(roots, values)]
        tail = [sum(v * h for v, h in zip(row, rhs)) % P for row in inverse]
        word = head + tuple(v - P if 2 * v > P else v for v in tail)
        if (
            sum(v * v for v in word) <= cap
            and dyadic_grade(word) is not None
            and evaluate(word, ROOT, P) == 0
        ):
            output.add(word)
    return output


def run():
    # Apply X^{-1} to the unreduced first systematic native row (p-omega)+X.
    donor = (1,) + (0,) * (N - 2) + (ROOT - P,)
    assert evaluate(donor, ROOT, P) == 0
    branches = 0
    for cap in range(1, 1 + sum(v * v for v in donor)):
        # The center construction and this donor ignore the dyadic coset parameter,
        # so all N possible nonzero coset branches reuse the same fitted sites.
        obs = programs(donor, cap)
        lists = {r: fit(obs[r]) for r in ROOTS}
        assert all(len(s) == 1 for s in lists.values())
        table = {r: next(iter(s))[0] for r, s in lists.items()}
        hits = set()
        for sub in combinations(ROOTS, N // 2):
            hits.update(price(sub, [table[r] for r in sub], cap))
            branches += 1
        if hits:
            break
    assert cap == CAP
    # Independent full-ball audit, used only AFTER the blind selector.
    native = [x for x in ball(N, CAP) if any(x) and evaluate(x, ROOT, P) == 0]
    assert min(sum(v * v for v in x) for x in native) == CAP
    true = max(
        (x for x in native if dyadic_grade(x) == 1), key=lambda x: tuple(reversed(x))
    )
    assert true in hits
    good = [
        r
        for r in ROOTS
        if next(iter(lists[r])) == (evaluate(true, r, P), evaluate(true, -r, P))
    ]
    assert len(good) == 4
    assert all(-r % P in good for r in good)
    print("n,p,omega, native donor squared cost", N, P, ROOT, sum(v * v for v in donor))
    print(
        "caps through, cubic probes, fitted lists per cap, four-site branches, returned words",
        cap,
        8 * cap,
        len(lists),
        branches,
        len(hits),
    )
    print(
        "correct ordered sites, isolated coset optimum, original minimum",
        sorted(good),
        true,
        CAP,
    )


if __name__ == "__main__":
    run()
