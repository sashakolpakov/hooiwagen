"""Sparse affine-flat joins over a prime field, with integer multiplicities.

Each row (a_1,...,a_d,b) means a.x=b. For two signed expansions whose
combined support has at most p distinct nonempty flats, equality is decided
by reducing equations and coalescing equal flats. Indeed a maximal flat in
the support of a nonzero difference has a point outside the other flats:
each other flat covers at most a 1/p fraction of it. At that point just its
nonzero coefficient remains.
"""

from collections import Counter
from itertools import product


class ProvenOverflow(Exception):
    """No signed expansion within the requested cap represents the same function."""


class UncertifiedOverflow(Exception):
    """The coalesced expansion is too long for the cap and the uniqueness test."""


def canonical(p, dimension, equations):
    rows = [[x % p for x in row] for row in equations]
    if any(len(row) != dimension + 1 for row in rows):
        raise ValueError("Incorrect equation dimensions")
    rank = 0
    for j in range(dimension):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][j], -1, p)
        unit = rows[rank] = [a * inv % p for a in rows[rank]]
        for i, row in enumerate(rows):
            if i != rank and row[j]:
                rows[i] = [(a - row[j] * b) % p for a, b in zip(row, unit)]
        rank += 1
    if any(row[-1] for row in rows[rank:]):
        return None
    return tuple(tuple(row) for row in rows[:rank])


def normalize(p, dimension, terms):
    coefficients = Counter()
    for weight, equations in terms:
        flat = canonical(p, dimension, equations)
        if flat is not None:
            coefficients[flat] += weight
    return {flat: value for flat, value in coefficients.items() if value}


def projection(p, dimension, flat, keep):
    if len(set(keep)) != len(keep) or any(i < 0 or i >= dimension for i in keep):
        raise ValueError("Invalid coordinate projection")
    omitted = [j for j in range(dimension) if j not in keep]
    order = [*omitted, *keep]
    rows = canonical(p, dimension, (tuple(row[j] for j in order) + (row[-1],) for row in flat))
    n_omit = len(omitted)
    out = tuple(row[n_omit:] for row in rows if not any(row[:n_omit]))
    return out, p ** (dimension - len(flat) - (len(keep) - len(out)))


def join(p, dimension, left, right, keep, cap):
    """Inputs are canonical expansions on the same ambient physical domain."""
    if cap < 0 or max(len(left), len(right)) > cap:
        raise ValueError("Supply two expansions within the nonnegative input cap")
    totals = Counter()
    for a, value in left.items():
        for b, other in right.items():
            hit = canonical(p, dimension, a + b)
            if hit is not None:
                image, multiplicity = projection(p, dimension, hit, keep)
                totals[image] += value * other * multiplicity
    result = {flat: value for flat, value in totals.items() if value}
    if len(result) > cap:
        if len(result) + cap <= p:
            raise ProvenOverflow(f"{len(result)} coalesced flats cannot be replaced by {cap}")
        raise UncertifiedOverflow("The two competing supports could exceed the field size")
    return result


def pin(p, dimension, terms, axis, value):
    row = tuple(int(i == axis) for i in range(dimension)) + (value,)
    return normalize(p, dimension, ((w, flat + (row,)) for flat, w in terms.items()))


def fixed_coordinate(p, dimension, flat, axis):
    residual = [int(i == axis) for i in range(dimension)] + [0]
    for row in flat:
        lead = next(i for i, coeff in enumerate(row[:-1]) if coeff)
        c = residual[lead]
        if c:
            residual = [(a - c * b) % p for a, b in zip(residual, row)]
    return None if any(residual[:-1]) else (-residual[-1]) % p


def mass(p, dimension, terms):
    return sum(w * p ** (dimension - len(flat)) for flat, w in terms.items())


def witness(p, dimension, terms):
    """For a nonnegative table, None exactly when empty. Uses no p-entry scans."""
    remaining = mass(p, dimension, terms)
    if not remaining:
        return None, 0
    if remaining < 0:
        raise ValueError("A physical count must be nonnegative")
    point = []
    tests = 0
    for axis in range(dimension):
        fixed = Counter()
        uniform = 0
        for flat, w in terms.items():
            value = fixed_coordinate(p, dimension, flat, axis)
            size = p ** (dimension - len(flat))
            if value is None:
                uniform += w * (size // p)
            else:
                fixed[value] += w * size
        lo, hi = 0, p - 1
        while lo < hi:
            mid = (lo + hi) // 2
            subtotal = (mid - lo + 1) * uniform + sum(w for x, w in fixed.items() if lo <= x <= mid)
            tests += 1
            if not 0 <= subtotal <= remaining:
                raise ValueError("A physical interval count failed its bounds")
            if subtotal:
                hi, remaining = mid, subtotal
            else:
                lo = mid + 1
        point.append(lo)
        terms = pin(p, dimension, terms, axis, lo)
        assert mass(p, dimension, terms) == remaining > 0
    return tuple(point), tests


def value_at(p, terms, point):
    return sum(
        w
        for flat, w in terms.items()
        if all((sum(a * x for a, x in zip(row[:-1], point)) - row[-1]) % p == 0 for row in flat)
    )


def small_replay():
    p, dim = 11, 3
    # Left is the union of two planes. The overlap must be subtracted once.
    a, b = (1, 1, 0, 3), (0, 1, 1, 5)
    left = normalize(p, dim, [(1, (a,)), (1, (b,)), (-1, (a, b))])
    right = normalize(p, dim, [(1, ()), (-1, ((1, 0, 0, 2),))])
    keep = (2, 0)
    result = join(p, dim, left, right, keep, 10)
    direct = Counter()
    for x in product(range(p), repeat=dim):
        direct[x[2], x[0]] += value_at(p, left, x) * value_at(p, right, x)
    assert all(value_at(p, result, key) == count for key, count in direct.items())
    key, tests = witness(p, len(keep), result)
    assert key == min(key for key, count in direct.items() if count)
    assert witness(p, dim, {}) == (None, 0)

    def axes(q):
        a = normalize(q, 2, [(1, ((1, 0, j),)) for j in (0, 1)])
        b = normalize(q, 2, [(1, ((0, 1, j),)) for j in (0, 1)])
        return a, b

    for q, expected in ((11, ProvenOverflow), (2, UncertifiedOverflow)):
        try:
            join(q, 2, *axes(q), (0, 1), 2)
        except expected:
            pass
        else:
            raise AssertionError("Missing or incorrectly classified cap overflow")
    # At p=2 the four-point product is actually the constant-one function.
    assert all(
        value_at(2, axes(2)[0], x) * value_at(2, axes(2)[1], x) == 1
        for x in product(range(2), repeat=2)
    )
    print(
        "Small projected join: distinct flats, physical mass, first label, bisections",
        len(result),
        sum(direct.values()),
        key,
        tests,
    )


def certified_prime():
    # For every prime divisor l of p, the displayed test forces 2^100 to
    # divide the multiplicative order of a mod l, hence to divide l-1.
    # All such l exceed sqrt(p), proving p prime.
    for k in range(1, 501, 2):
        p = (k << 100) + 1
        for a in (3, 5, 7):
            if pow(a, (p - 1) // 2, p) == p - 1:
                return p, k, a
    raise ArithmeticError("No certified prime in the fixture range")


def native_replay():
    p, k, generator = certified_prime()
    omega = pow(generator, (p - 1) // 8, p)
    assert pow(omega, 4, p) == p - 1
    # Original coordinates f0 + f1 X + f2 X^2 + f3 X^3. On this chart
    # f2=f1=s. Both children report (r,s); signs below encode their native
    # contribution as r and -r. Hence shared labels enforce f(omega)=0.
    w2, w3 = pow(omega, 2, p), pow(omega, 3, p)
    left_rows = ((1, -w2, 1), (1, -w2 - 1, 5))  # f0=1 or f0=5+s.
    right_rows = tuple((1, omega, -u * w3) for u in (2, 3))  # f3=2 or 3.
    left = normalize(p, 2, [(1, (row,)) for row in left_rows] + [(-1, left_rows)])
    right = normalize(p, 2, [(1, (row,)) for row in right_rows])
    assert mass(p, 2, left) == 2 * p - 1 and mass(p, 2, right) == 2 * p
    result = join(p, 2, left, right, (0, 1), 4)
    key, tests = witness(p, 2, result)
    r, s = key
    f0 = (r - w2 * s) % p
    f3 = (-r - omega * s) * pow(w3, -1, p) % p
    residues = (f0, s, s, f3)
    word = tuple((x + p // 2) % p - p // 2 for x in residues)
    assert (f0 == 1 or f0 == (5 + s) % p) and f3 in (2, 3)
    assert any(word) and sum(x * pow(omega, j, p) for j, x in enumerate(word)) % p == 0
    assert len(result) == mass(p, 2, result) == 4
    print(
        "Native degree four: prime bits, Proth k and witness, p, omega",
        p.bit_length(),
        k,
        generator,
        p,
        omega,
    )
    print(
        "Child term pairs, joint labels, interval tests, recovered physical word",
        len(left) * len(right),
        len(result),
        tests,
        word,
    )


if __name__ == "__main__":
    small_replay()
    native_replay()
