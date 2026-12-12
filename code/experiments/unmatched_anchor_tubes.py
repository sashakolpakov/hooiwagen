"""Price the exact integral edit cone of three foreign anchors without listing their edits."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt, lcm, prod


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def energy(a):
    return dot(a, a)


def evaluate(a, p, omega):
    return sum(x * pow(omega, j, p) for j, x in enumerate(a)) % p


def physical_ball(n, cap):
    if not n:
        yield ()
        return
    r = isqrt(cap)
    for h in range(-r, r + 1):
        for tail in physical_ball(n - 1, cap - h * h):
            yield (h, *tail)


def scaled_directions(n):
    return tuple(
        tuple((-1) ** ((i & j).bit_count()) for j in range(n)) for i in range(3)
    )


def projection_search(rows, C, readings, budget, p, root):
    n = len(rows[0])
    projection = tuple(dot(readings, column) for column in zip(*rows))
    found = set()
    visits = 0

    def visit(prefix, remainder):
        nonlocal visits
        visits += 1
        i = len(prefix)
        if i == n:
            if (
                tuple(dot(v, prefix) for v in rows) == readings
                and evaluate(prefix, p, root) == 0
            ):
                found.add(prefix)
            return
        v = projection[i]
        radius = isqrt(remainder)
        low = -((radius - v) // C)
        high = (radius + v) // C
        for k in range(low, high + 1):
            visit((*prefix, k), remainder - (C * k - v) ** 2)

    visit((), budget)
    return found, visits


def cone_search(rows, cap, fraction, p, root):
    """Enumerate integral projections; the coordinate DFS pays the residual radius."""
    C = energy(rows[0])
    assert all(
        dot(x, y) == (C if i == j else 0)
        for i, x in enumerate(rows)
        for j, y in enumerate(rows)
    )
    r = isqrt(C * cap)
    found = set()
    visits = 0
    for readings in product(range(-r, r + 1), repeat=len(rows)):
        K = energy(readings)
        if not 0 < K <= C * cap:
            continue
        max_cost = min(cap, int(Fraction(K, C) / (1 - fraction)))
        budget = C * C * max_cost - C * K
        if budget < 0:
            continue
        records, steps = projection_search(rows, C, readings, budget, p, root)
        found.update(records)
        visits += steps
    return found, visits


def construct_edits(rows, f, L, p, omega, budget, C):
    e = energy(f)
    readings = tuple(dot(row, f) for row in rows)
    K = energy(readings)
    edits = []
    for row, h in zip(rows, readings):
        x = tuple(
            L * v - h * (L // K) * dot(readings, col) + h * (L // e) * z
            for v, col, z in zip(row, zip(*rows), f)
        )
        edits.append(x)
    # These checks use literal integer anchors, edits, native output and syndromes.
    used = sum(
        energy(tuple(t - L * z for t, z in zip(x, u))) for x, u in zip(edits, rows)
    )
    assert used <= budget and used * e == L * L * (C * e - K)
    assert tuple(e * dot(readings, col) for col in zip(*edits)) == tuple(
        K * L * h for h in f
    )
    return tuple(evaluate(x, p, omega) for x in edits), used


def audit(p, omega, cap):
    n = 8
    rows = scaled_directions(n)
    C = energy(rows[0])
    L = lcm(*range(1, C * cap + 1))
    fraction = Fraction(1, 4)
    budget = int(C * L**2 * fraction)
    assert all(evaluate(row, p, omega) * L % p for row in rows)
    actual, nodes = cone_search(rows, cap, fraction, p, omega)
    assert actual
    pairs = set()
    for subset in combinations(rows, 2):
        partial, _ = cone_search(subset, cap, fraction, p, omega)
        pairs.update(partial)
    assert not pairs
    # Independent whole-ball check; the above decoder had only the cap and input directions.
    words = [f for f in physical_ball(n, cap) if any(f) and not evaluate(f, p, omega)]
    mu = min(energy(f) for f in words)

    def relative(f, idx):
        return 1 - Fraction(sum(dot(f, rows[i]) ** 2 for i in idx), C * energy(f))

    reference = {f for f in words if relative(f, range(3)) <= fraction}
    assert reference == actual
    minima = [f for f in words if energy(f) == mu]
    assert min(energy(f) for f in actual) == mu
    best3 = min(relative(f, range(3)) for f in minima)
    best2 = min(relative(f, idx) for f in minima for idx in combinations(range(3), 2))
    assert best3 == fraction and best2 > fraction
    checks = [construct_edits(rows, f, L, p, omega, budget, C) for f in sorted(actual)]
    foreign = [
        (f, sig, cost)
        for f, (sig, cost) in zip(sorted(actual), checks)
        if prod(sig) % p and energy(f) == mu
    ]
    assert foreign
    f, sig, cost = foreign[0]
    print(
        f"p={p}: first shell {mu}, {len(actual)} cone words, {nodes} projection DFS nodes. "
        f"Best angles {best3} at three arms, {best2} at two. "
        f"Recovered {f}, three foreign syndromes {sig}, exact edit cost {cost} "
        f"({budget.bit_length()}-bit budget)."
    )


def times(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1])


def gaussian_audit():
    p, omega, cap = 337, 191, 6
    rows = scaled_directions(4)
    C = 4
    zeros = (0,) * C
    basis = tuple(u + zeros for u in rows) + tuple(zeros + u for u in rows)
    rho = Fraction(1, 12)
    L = lcm(*range(1, C * cap + 1))
    assert all(evaluate(u, p, omega) * L % p for u in rows)
    records, nodes = cone_search(basis, cap, rho, p, omega)
    assert records
    eligible_pairs = set()
    for i, j in combinations(range(3), 2):
        rs, _ = cone_search(
            tuple(basis[h] for h in (i, j, i + 3, j + 3)), cap, rho, p, omega
        )
        eligible_pairs.update(rs)
    assert not eligible_pairs
    physical = [
        y for y in physical_ball(8, cap) if any(y) and not evaluate(y, p, omega)
    ]
    mu = min(map(energy, physical))

    def relative(f, indices):
        return 1 - Fraction(
            sum(dot(f[:4], rows[i]) ** 2 + dot(f[4:], rows[i]) ** 2 for i in indices),
            C * energy(f),
        )

    assert {f for f in physical if relative(f, range(3)) <= rho} == records
    best2 = min(
        relative(f, ss)
        for f in physical
        if energy(f) == mu
        for ss in combinations(range(3), 2)
    )
    assert best2 == Fraction(1, 6) and mu == min(map(energy, records))
    winners = []
    for f in sorted(records):
        e = energy(f)
        if e != mu:
            continue
        k = tuple((dot(a, f[:4]), dot(a, f[4:])) for a in rows)
        K = sum(energy(z) for z in k)
        assert relative(f, range(3)) == rho and L % K == 0 and L % e == 0
        fz = tuple(zip(f[:4], f[4:]))
        z = tuple(
            (dot(tuple(h[0] for h in k), col), dot(tuple(h[1] for h in k), col))
            for col in zip(*rows)
        )
        X = []
        for a, (r, t) in zip(rows, k):
            x = []
            for h, zz, ff in zip(a, z, fz):
                update = tuple((L // e) * b - (L // K) * c for b, c in zip(ff, zz))
                v, w = times((r, -t), update)
                x.append((L * h + v, w))
            X.append(tuple(x))
        scaled = tuple(tuple(w[0] for w in xx) + tuple(w[1] for w in xx) for xx in X)
        cost = sum(
            energy(tuple(t - L * z for t, z in zip(x, a + zeros)))
            for x, a in zip(scaled, rows)
        )
        assert cost == rho * C * L**2
        for ff, col in zip(fz, zip(*X)):
            sm = [times(c, h) for c, h in zip(k, col)]
            assert tuple(e * sum(vals) for vals in zip(*sm)) == tuple(
                L * K * x for x in ff
            )
        sig = tuple(evaluate(x, p, omega) for x in scaled)
        if prod(sig) % p and any(t for _, t in k):
            winners.append((f, k, sig))
    assert winners
    f, k, sig = winners[0]
    print(
        f"Gaussian p={p}: {len(records)} cone records, {nodes} visits, 1/12 versus 1/6. "
        f"Recovered {f}, nonreal coefficients proportional to {k}, foreign syndromes {sig}."
    )


if __name__ == "__main__":
    audit(337, 191, 6)
    audit(97, 8, 4)
    gaussian_audit()
