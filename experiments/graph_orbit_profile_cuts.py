"""Two-dimensional replay of the cut-or-orbit-mass estimate, using exact scores."""

from fractions import Fraction
from heapq import heapify, heappop, heappush
from math import cos, isqrt, pi, sin


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def distance(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b))


def rounded(x):
    """Nearest integer, with odd tie-breaking."""
    return (1 if x >= 0 else -1) * int(abs(x) + Fraction(1, 2))


def reduced_basis(p, omega):
    a, b = (p, 0), (-omega, 1)
    while True:
        if dot(a, a) > dot(b, b):
            a, b = b, a
        step = rounded(Fraction(dot(a, b), dot(a, a)))
        if not step:
            break
        b = tuple(y - step * x for x, y in zip(a, b))
    # The Gaussian ideal at this split prime is a scaled square lattice.
    assert dot(a, b) == 0 and dot(a, a) == dot(b, b) == p
    return a, b


def times(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cheapest_outside(symbols, centers):
    """Sorted Cartesian sum of the two local score lists."""
    first, y = symbols[0]
    queue = [(2 * (score + first), x, y, score, 0) for score, x in symbols]
    heapify(queue)
    visited = 0
    while queue:
        total, x, y, score, j = heappop(queue)
        visited += 1
        if all(distance((x, y), center) > 2 for center in centers):
            return total, (x, y), visited
        if j + 1 < len(symbols):
            next_score, next_y = symbols[j + 1]
            heappush(queue, (2 * (score + next_score), x, next_y, score, j + 1))
    raise AssertionError("fixture exhausted")


def run(p):
    assert prime(p) and p % 4 == 1
    omega = next(y for i in range(2, p) if (y := pow(i, (p - 1) // 4, p)) ** 2 % p == p - 1)
    B = 1 << (p - 1).bit_length()
    d, s, Q = 2, 512, 2**120
    assert p <= B <= 2 * p
    a = 1 << (16 * d * (B + 2) - 1).bit_length()
    assert 2 * Q**2 > p * (1 + a + d)**2 * (1 + a * a) * (2 * B + 1)
    raw = (1, pow(omega, -1, p))
    approx = tuple(parity + 2 * rounded(Fraction(Q * value - parity * p, 2 * p))
                   for value, parity in zip(raw, (1, 0)))
    error = tuple(A - Fraction(Q * u, p) for A, u in zip(approx, raw))
    M = (s + error[0], error[1])
    delta = isqrt((s**2 * B) // (100*d)**2)
    limit = 1 + (3 * s * (isqrt(B) + 1) + 2 * delta - 1) // (2 * delta)
    assert delta >= 2
    # F(t)=(1+exp(2*pi*i*k*t_0/Q))/2, T={0}. The first zero
    # occurs near s*sqrt(p/2), using only the prime and graph scale.
    k = Q // (s * isqrt(2 * p))

    def lower(b):
        dist = abs((2 * k * delta * b) % (2 * Q) - Q)
        return max(0, dist - k * delta)**2

    symbols = sorted((lower(b), b) for b in range(-limit, limit + 1))
    lattice = reduced_basis(p, omega)
    centers, found = [], set()
    occupied = evaluations = 0
    for _ in range(4):
        score, center, work = cheapest_outside(symbols, centers)
        assert score == 0
        evaluations += work
        centers.append(center)
        target = times(tuple(delta * v for v in center),
                       (M[0] / dot(M, M), -M[1] / dot(M, M)))
        scales = [rounded(dot(row, target) / p) for row in lattice]
        word = tuple(sum(coef * row[j] for coef, row in zip(scales, lattice)) for j in range(2))
        assert (word[0] + omega * word[1]) % p == 0
        z = times(M, word)
        assert all(t.denominator == 1 for t in z)
        profile = tuple(rounded(t / delta) for t in z)
        if any(word) and distance(profile, center) <= d:
            assert distance(word, target) <= Fraction(p, 9)
            occupied += 1
            if dot(word, word) == p:
                found.add(word)
    score, nxt, work = cheapest_outside(symbols, centers)
    evaluations += work
    assert score > 0 and all(distance(nxt, c) > d for c in centers)
    # For these centers the four full 3-by-3 neighborhoods lie in the box.
    excluded = {(u + i, v + j) for u, v in centers for i in (-1, 0, 1) for j in (-1, 0, 1)}
    assert len(excluded) == 36 and all(max(map(abs, b)) <= limit for b in excluded)
    assert all(distance(a, b) > d for i, a in enumerate(centers) for b in centers[i + 1:])
    # The squared norm of a nonzero native word is a positive multiple of p.
    # This independent shell audit tests all four ground words and their scores.
    shell = set()
    for x in range(-isqrt(p), isqrt(p) + 1):
        y = isqrt(p - x*x)
        if x*x + y*y == p:
            for yy in (-y, y):
                if (x + omega * yy) % p == 0:
                    shell.add((x, yy))
    assert len(shell) == 4 and found.issubset(shell)
    for word in shell - found:
        profile = tuple(rounded(t / delta) for t in times(M, word))
        assert all(distance(profile, c) > d for c in centers)
        assert 2 * sum(lower(t) for t in profile) >= score
    max_Z = (2 * isqrt(B) + 1)**2 - 1
    certified = Fraction(score, Q**2 * max_Z)
    # Separate floating audit of the clean-state mass using the centered box
    # character sum. The certificate above already used exact rational integers.
    side = 2 * isqrt(B) + 1
    def dirichlet(coeff):
        c = (k * coeff + Q // 2) % Q - Q // 2
        if c == 0:
            return side
        top = (side * c + Q) % (2 * Q) - Q
        return sin(pi * top / Q) / sin(pi * c / Q)
    Z = (side**2 + dirichlet(approx[0] + s) * dirichlet(-approx[1])) / 2 - 1
    ground_weight = sum(cos(pi * ((k * ((approx[0] + s) * x - approx[1] * y)) % Q)
                            / Q)**2 for x, y in shell)
    if not found:
        assert ground_weight / Z >= float(certified)
    print(f"p={p} omega={omega} B={B} delta={delta} symbols={len(symbols)} "
          f"centers={centers} excluded_profiles={len(excluded)} popped={evaluations} "
          f"occupied_cuts={occupied} directly_recovered={sorted(found)} "
          f"remaining_orbit_bound={float(certified):.8g} exact_bound={certified} "
          f"observed_ground_probability={ground_weight / Z:.8g}")
    return len(found)


if __name__ == "__main__":
    assert run(2002001) > 0
    other = next(p for p in range(2000001, 2010000, 4) if prime(p))
    assert run(other) == 0
