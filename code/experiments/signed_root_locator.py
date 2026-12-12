"""Input-only sparse locator interpolation; standard library only.

python3 experiments/signed_root_locator.py
No minimum, sign pattern or locator is supplied to the search. This is a
finite search in declared coefficient windows, not a uniform sparsity claim.
"""

from collections import Counter
from itertools import combinations
from math import comb, isqrt
from time import perf_counter


def energy(x):
    return sum(a * a for a in x)


def ball(n, cap, prefix=()):
    if n == 0:
        yield prefix
        return
    for a in range(-isqrt(cap), isqrt(cap) + 1):
        yield from ball(n - 1, cap - a * a, prefix + (a,))


def solve(rows, size, p):
    """Unique affine coefficient solution, or None for a singular jet basis."""
    matrix = [[*a, b] for a, b in rows]
    for col in range(size):
        pivot = next((j for j in range(col, size) if matrix[j][col]), None)
        if pivot is None:
            return None
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        inverse = pow(matrix[col][col], -1, p)
        matrix[col] = [v * inverse % p for v in matrix[col]]
        for j in range(size):
            if j != col:
                a = matrix[j][col]
                matrix[j] = [(u - a * v) % p for u, v in zip(matrix[j], matrix[col])]
    return tuple(row[-1] for row in matrix)


def jet(degree, order, value, p):
    return (
        0 if order > degree else comb(degree, order) * pow(value, degree - order, p) % p
    )


def polynomial(degree, center, window, coefficients, p):
    """Expand the input-generated monic, trace-free shifted window."""
    terms = [(degree, 1), (degree - 1, degree * center)] + list(
        zip(window, coefficients)
    )
    result = [0] * (degree + 1)
    for exponent, coefficient in terms:
        for j in range(exponent + 1):
            result[j] = (
                result[j]
                + coefficient * comb(exponent, j) * pow(-center, exponent - j, p)
            ) % p
    assert result[-1] == 1 and result[-2] == 0
    return tuple(result)


def evaluate(poly, root, p):
    value = 0
    for a in reversed(poly):
        value = (root * value + a) % p
    return value


def divide(poly, root, p):
    quotient, carry = [0] * (len(poly) - 1), poly[-1]
    for j in reversed(range(len(quotient))):
        quotient[j] = carry
        carry = (poly[j] + root * carry) % p
    assert carry == 0
    return quotient


def decode_locator(poly, roots, n, p, work):
    """Exact factorization by all allowed roots, including repeated roots."""
    remaining, multiplicities = list(poly), []
    for root in roots:
        count = 0
        while len(remaining) > 1:
            work["root_evaluations"] += 1
            if evaluate(remaining, root, p):
                break
            remaining = divide(remaining, root, p)
            work["linear_divisions"] += 1
            count += 1
        multiplicities.append(count)
    if remaining != [1]:
        return None
    # Exclude padding by cancelling antipodal roots: L must be the actual l1 norm.
    if any(multiplicities[i] and multiplicities[i + n] for i in range(n)):
        work["antipodal_rejections"] += 1
        return None
    word = tuple(multiplicities[i] - multiplicities[i + n] for i in range(n))
    assert any(word) and sum(abs(a) for a in word) == len(poly) - 1
    assert sum(a * roots[i] for i, a in enumerate(word)) % p == 0
    return word


def degree_candidates(n, p, roots, degree, sparse, shifted, work, seen):
    """Completeness for the declared window: a true split locator supplies L
    vanishing Hasse jets. Their restriction to r unknown coefficients has rank
    r, since a nonzero difference of degree <L cannot have L zeros counted
    with multiplicity. Thus one of the enumerated r-row bases recovers it.
    Per window there are at most (2nL)^r bases; no field-value scan is used.
    """
    centers = roots if shifted else (0,)
    for center in centers:
        work["centers"] += 1
        positions = range(1, degree - 1) if shifted else range(degree - 1)
        for size in range(min(sparse, len(positions)) + 1):
            for window in combinations(positions, size):
                if not shifted and 0 not in window:
                    continue  # A nonzero-root monic polynomial has nonzero constant term.
                work["windows"] += 1
                rows = set()
                for root in roots:
                    for order in range(max(window, default=-1) + 1):
                        row = tuple(jet(j, order, root - center, p) for j in window)
                        work["jet_rows"] += 1
                        if any(row):
                            base = (
                                jet(degree, order, root - center, p)
                                + degree
                                * center
                                * jet(degree - 1, order, root - center, p)
                            ) % p
                            rows.add((row, -base % p))
                work["distinct_jet_rows"] += len(rows)
                for seed in combinations(sorted(rows), size):
                    work["jet_bases_tried"] += 1
                    coefficients = solve(seed, size, p)
                    if coefficients is None:
                        work["singular_bases"] += 1
                        continue
                    poly = polynomial(degree, center, window, coefficients, p)
                    if poly in seen:
                        work["duplicate_polynomials"] += 1
                        continue
                    seen.add(poly)
                    work["polynomials"] += 1
                    word = decode_locator(poly, roots, n, p, work)
                    if word is not None:
                        work["valid_locators"] += 1
                        yield word, (center, window, coefficients, poly)


def search(n, p, omega, sparse, shifted=True, supplied_cap=None):
    assert pow(omega, n, p) == p - 1 and (p - 1) % (2 * n) == 0
    roots = tuple(pow(omega, j, p) for j in range(2 * n))
    digit = 1
    while (digit + 1) ** n <= p:
        digit += 1
    cap = n * digit * digit if supplied_cap is None else supplied_cap
    work, seen, deferred = Counter(), set(), {}
    for bound in range(1, cap + 1):
        work["output_caps"] += 1
        if bound >= 2:
            for word, certificate in degree_candidates(
                n, p, roots, bound, sparse, shifted, work, seen
            ):
                q = energy(word)
                assert q >= bound  # No antipodal padding survives the exact check.
                deferred.setdefault(q, {})[word] = certificate
        if bound in deferred:
            return bound, deferred[bound], work, cap
    return None, {}, work, cap


def canonical(x):
    n, bits = len(x), []
    for a in range(n):
        bits.append(sum(comb(i, a) * value for i, value in enumerate(x) if i >= a) % 2)
    v = next((i for i, bit in enumerate(bits) if bit), n)
    if v >= n // 2 or any(bits[v + (1 << j)] for j in range(n.bit_length() - 1)):
        return False
    return sum(comb(i, v) * value for i, value in enumerate(x) if i >= v) % 4 == 1


def verify(n, p, omega, q, found):
    """Independent physical enumeration occurs strictly after acquisition."""
    roots = tuple(pow(omega, i, p) for i in range(n))
    native = [
        x
        for x in ball(n, q)
        if any(x) and sum(a * b for a, b in zip(roots, x)) % p == 0
    ]
    minimum = min(map(energy, native))
    shell = {x for x in native if energy(x) == minimum}
    assert q == minimum and set(found) == shell
    remaining, orbits = set(shell), 0
    while remaining:
        x, orbit = next(iter(remaining)), set()
        for _ in range(2 * n):
            orbit.add(x)
            x = (-x[-1],) + x[:-1]
        assert len(orbit) == 2 * n and orbit <= shell
        assert sum(map(canonical, orbit)) == 1
        remaining.difference_update(orbit)
        orbits += 1
    return len(native), len(shell), orbits


def multiplicity_control():
    """Actual higher Hasse jets are indispensable in this algebraic control."""
    p, n, omega, degree, center, window = 17, 4, 2, 10, 2, (7, 8)

    def row(root, order):
        lhs = tuple(jet(j, order, root - center, p) for j in window)
        rhs = (
            -(
                jet(degree, order, root - center, p)
                + degree * center * jet(degree - 1, order, root - center, p)
            )
            % p
        )
        return lhs, rhs

    assert solve((row(1, 0), row(2, 0)), 2, p) is None
    coefficients = solve((row(1, 0), row(1, 1)), 2, p)
    poly = polynomial(degree, center, window, coefficients, p)
    work = Counter()
    word = decode_locator(
        poly, tuple(pow(omega, j, p) for j in range(2 * n)), n, p, work
    )
    assert coefficients == (1, 3) and word == (3, 7, 0, 0)
    print(
        "PASS Hasse multiplicity control: two ordinary root rows are singular; "
        "orders 0,1 recover (U−2)^7(U−1)^3, word=(3,7,0,0), energy58; not a minimum claim"
    )


def main():
    start = perf_counter()
    fixtures = ((4, 17, 2, 0), (8, 17, 3, 1), (8, 337, 191, 1), (8, 97, 8, 2))
    for n, p, omega, sparse in fixtures:
        q, found, work, cap = search(n, p, omega, sparse)
        assert q is not None
        checked, count, orbits = verify(n, p, omega, q, found)
        word = min(found)
        center, window, coefficients, poly = found[word]
        print(
            f"PASS n={n}, p={p}, omega={omega}, sparse={sparse}: "
            f"input cap={cap}, minimum={q}, all {count} words/{orbits} orbits; "
            f"canonical parity reps={orbits}, independent native words={checked}"
        )
        print(
            f"  word={word}; center={center}; shifted window={window}; "
            f"coefficients={coefficients}; locator ascending={poly}"
        )
        print(f"  work={dict(work)}")
        if (n, p) == (8, 337):
            monomial_q, monomial, cost, _ = search(
                n, p, omega, 2, shifted=False, supplied_cap=q
            )
            assert monomial_q is None and not monomial
            print(
                f"  strict coverage control: ALL monomial trinomials through degree {q} "
                f"miss the minimum; work={dict(cost)}"
            )
    multiplicity_control()
    print(
        f"PASS total runtime {perf_counter() - start:.3f}s; declared windows only, no uniform coverage claim"
    )


if __name__ == "__main__":
    main()
