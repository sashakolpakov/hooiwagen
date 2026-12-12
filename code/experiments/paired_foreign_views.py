"""Reproduce paired nonnative views, source-state merging and local saturation."""

from collections import defaultdict
from fractions import Fraction
from math import isqrt


def ball(n, cap):
    if not n:
        yield ()
        return
    radius = isqrt(cap)
    for x in range(-radius, radius + 1):
        for rest in ball(n - 1, cap - x * x):
            yield (x, *rest)


def energy(word):
    return sum(x * x for x in word)


def rotate(g, j):
    n = len(g)
    return tuple(g[(i - j) % n] * (-1 if ((i - j) // n) % 2 else 1) for i in range(n))


def evaluate(word, p, omega):
    return sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p


def product(a, b):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[(i + j) % n] += (-1 if i + j >= n else 1) * x * y
    return tuple(out)


def add(z, w):
    return tuple(a + b for a, b in zip(z, w))


def multiply(z, w):
    a, b = z
    c, d = w
    return (a * c - b * d, a * d + b * c)


def exact_div(z, g):
    a, b = multiply(z, (g[0], -g[1]))
    den = energy(g)
    if a % den or b % den:
        return None
    return (a // den, b // den)


def gcd_gaussian(z, w):
    while w != (0, 0):
        num = multiply(z, (w[0], -w[1]))
        den = energy(w)
        q = tuple((2 * x + den) // (2 * den) for x in num)
        qw = multiply(q, w)
        z, w = w, (z[0] - qw[0], z[1] - qw[1])
    if z == (0, 0):
        return z
    a, b = z
    return next(
        v for v in ((a, b), (-a, -b), (b, -a), (-b, a)) if v[0] > 0 and v[1] >= 0
    )


def lanes(y):
    m = len(y) // 2
    return tuple(zip(y[:m], y[m:]))


def summary(w):
    content = (0, 0)
    for z in lanes(w):
        content = gcd_gaussian(content, z)
    return content, energy(w)


def permitted_generator(content, prime, pole):
    """Keep every other local factor, and up to pole copies of the marked prime."""
    prime_part = (1, 0)
    exponent = 0
    while (new := exact_div(content, prime)) is not None:
        content = new
        if exponent < pole:
            prime_part = multiply(prime_part, prime)
        exponent += 1
    return multiply(prime_part, content)


def proportional(a, b):
    aa, bb = lanes(a), lanes(b)
    pivot = next((j for j, w in enumerate(aa) if w != (0, 0)), None)
    return pivot is not None and all(
        multiply(x, bb[pivot]) == multiply(y, aa[pivot]) for x, y in zip(aa, bb)
    )


def select_image(records, prime, pole):
    best = None
    for (content, raw_energy), witness in records.items():
        div = permitted_generator(content, prime, pole)
        cost = raw_energy // energy(div)
        if best is None or cost < best[0]:
            divided = [exact_div(z, div) for z in lanes(witness)]
            assert all(z is not None for z in divided)
            word = tuple(z[0] for z in divided) + tuple(z[1] for z in divided)
            assert energy(word) == cost
            best = cost, word
    return best


def coefficient_pairs(p, theta, s, budget):
    for a, b, c, d in ball(4, budget):
        if (a or b or c or d) and (a + b * theta + s * (c + d * theta)) % p == 0:
            yield (a, b), (c, d)


def reconstruction_control():
    p = 65537
    theta = pow(3, (p - 1) // 4, p)
    assert theta * theta % p == p - 1
    # The decoder receives only s, theta, and the radius.
    s = -(1 + theta) * pow(2 - theta, -1, p) % p
    pairs = list(coefficient_pairs(p, theta, s, 20))
    assert pairs and all(multiply(a, (2, -1)) == multiply(c, (1, 1)) for a, c in pairs)
    print(
        f"p={p}: all {len(pairs)} coefficient pairs through cost 20 recover the same nonrational Gaussian slope"
    )


def replay(p, omega, grade_g, index_g, grade_h, index_h, expected):
    n = 8
    # Numerical anchor grades and representative indices are fixture parameters.
    # The chart never receives a minimum, its syndrome, or any of its coordinates.
    pool = defaultdict(set)
    for g in ball(n, max(grade_g, grade_h)):
        if energy(g) in (grade_g, grade_h) and evaluate(g, p, omega) == 0:
            pool[energy(g)].add(min(rotate(g, j) for j in range(2 * n)))
    g, h = sorted(pool[grade_g])[index_g], sorted(pool[grade_h])[index_h]
    prime = gcd_gaussian((p, 0), (-pow(omega, n // 2, p), 1))
    assert energy(prime) == p
    # Blindly read every cost-two syzygy before constructing either output.
    first = list(coefficient_pairs(p, pow(omega, n // 2, p), 1, 2))
    assert len(first) == 4 and all(a == (-c[0], -c[1]) for a, c in first)
    tables = [{} for _ in range(4)]
    image_words = [set(), set(), set()]
    trials = 0
    for y in ball(n, 3):
        if not any(y):
            continue
        # The source is the full punctured ball of radius squared 3.
        # The following assertion independently checks foreign status on this fixture.
        assert evaluate(y, p, omega)
        trials += 1
        even = tuple(v if j % 2 == 0 else 0 for j, v in enumerate(y))
        odd = tuple(v if j % 2 else 0 for j, v in enumerate(y))
        w = add(product(even, g), product(odd, h))
        v = add(y, w)
        assert evaluate(y, p, omega) == evaluate(v, p, omega)
        lists = (product(y, g), product(y, h), w, tuple(p * p * t for t in w))
        for i, output in enumerate(lists):
            if any(output):
                tables[i].setdefault(summary(output), output)
                if i < 3:
                    image_words[i].add(output)
    actual = [select_image(t, prime, 0) for t in tables[:3]]
    too_shallow = select_image(tables[3], prime, 1)
    lifted = select_image(tables[3], prime, 2)
    assert all(evaluate(r[1], p, omega) == 0 for r in (*actual, too_shallow, lifted))
    # Independent global certification and a separate projective incidence test,
    # neither of which uses Gaussian divisibility or the attained-state selector.
    costs = [
        (energy(y), y)
        for y in ball(n, expected)
        if any(y) and not evaluate(y, p, omega)
    ]
    assert min(e for e, _ in costs) == expected
    minima = [y for e, y in costs if e == expected]
    incidence = [
        any(proportional(v, f) for v in rows for f in minima) for rows in image_words
    ]
    assert incidence == [False, False, True]
    assert actual[2][0] == lifted[0] == expected and too_shallow[0] == p * expected
    print(
        f"p={p}: {trials} foreign trials, {len(tables[2])} joint states; "
        f"single minima {actual[0][0]}, {actual[1][0]}; paired {actual[2][0]} (global {len(minima)} words); "
        f"p^2-scaled image at allowed pole 1,2 gives {too_shallow[0]}, {lifted[0]}"
    )


def valuation(q, p):
    if not q:
        return float("inf")
    a, b = q.as_integer_ratio()
    level = 0
    while a % p == 0:
        a //= p
        level += 1
    while b % p == 0:
        b //= p
        level -= 1
    return level


def high_views(n, scale, s):
    # y[0]=1 and y[-1]=0 fix both ends of the signed cycle.
    prior = {0}
    layers = []
    for i in range(n):
        digits = (1,) if i == 0 else (0,) if i + 1 == n else (0, 1)
        edges = [
            (prev, x, x, s * x + scale * (2 * x - prev))
            for prev in sorted(prior)
            for x in digits
        ]
        layers.append(edges)
        prior = set(digits)
    return layers


def edge_multipliers(layers, cap):
    edges = sorted({(u, v) for layer in layers for _, _, u, v in layer})
    digits = range(-isqrt(cap), isqrt(cap) + 1)
    found = set()
    for u, v in edges:
        if u:
            found.update((Fraction(h, u), Fraction()) for h in digits)
        for a, b in edges:
            det = u * b - v * a
            if not det:
                continue
            for h in digits:
                for k in digits:
                    found.add(
                        (Fraction(h * b - v * k, det), Fraction(u * k - h * a, det))
                    )
    return found


def bellman(layers, cap, alpha, beta):
    # need=1 means every costed prefix digit so far was zero.
    next_cost = {(0, False): 0}
    suffix = []
    choices = []
    for layer in reversed(layers):
        current = {}
        pointers = {}
        for prev, x, u, v in layer:
            raw = alpha * u + beta * v
            if raw.denominator != 1 or raw.numerator**2 > cap:
                continue
            z = raw.numerator
            for need in (True, False):
                state = (prev, need)
                tail = (x, need and z == 0)
                if tail not in next_cost:
                    continue
                total = z * z + next_cost[tail]
                if total <= cap and (state not in current or total < current[state]):
                    current[state] = total
                    pointers[state] = (tail, z)
        suffix.append(current)
        choices.append(pointers)
        next_cost = current
    suffix.reverse()
    choices.reverse()
    state = (0, True)
    if state not in suffix[0]:
        return None, suffix
    word = []
    for step in choices:
        state, z = step[state]
        word.append(z)
    return tuple(word), suffix


def large_height_replay():
    n, p, omega, cap = 8, 257, 2, 5
    s = (1 << 149) + 1
    scale = (1 << 160) * p**2
    layers = high_views(n, scale, s)
    assert pow(omega, n, p) == p - 1 and s % p != 0
    pairs = edge_multipliers(layers, cap)
    for H, expected in [(2, None), (3, 5)]:
        best = None
        for alpha, beta in pairs:
            if valuation(alpha + s * beta, p) < 1 or H + valuation(beta, p) < 1:
                continue
            word, _ = bellman(layers, cap, alpha, beta)
            if word is not None:
                assert evaluate(word, p, omega) == 0 and energy(word) > 0
                if best is None or energy(word) < best:
                    best = energy(word)
        assert best == expected
    alpha, beta = -Fraction(s, scale), Fraction(1, scale)
    word, suffix = bellman(layers, cap, alpha, beta)
    assert energy(word) == 5
    # The prefix y=(1,1) emits (2,1) at cost 5. A closing transition
    # is compulsory. The backward table proves a positive remaining cost.
    assert suffix[2][1, False] > 0
    assert all(
        energy(w) >= 5 for w in ball(n, 4) if any(w) and not evaluate(w, p, omega)
    )
    print(
        f"p={p}: {sum(map(len, layers))} edges, {len(pairs)} exact multiplier pairs; "
        f"{scale.bit_length()}-bit scale; native pole budgets H=2,3 return empty,5; "
        f"prefix (1,1) has spent 5 and needs {suffix[2][1, False]} more"
    )


if __name__ == "__main__":
    large_height_replay()
    reconstruction_control()
    replay(193, 64, 8, 1, 7, 1, 5)
    replay(337, 191, 9, 0, 9, 1, 6)
    replay(97, 8, 7, 0, 7, 2, 4)
