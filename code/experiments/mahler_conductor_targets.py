"""Exact affine width-k transfer on a Mahler-small filter and its norm tower."""

from collections import deque
from itertools import product
from math import gcd, isqrt

from flint import fmpz, fmpz_mat, fmpz_poly


def reduce_word(polynomial, n):
    result = [0] * n
    for i, coefficient in enumerate(polynomial):
        result[i % n] += coefficient * (-1 if i // n % 2 else 1)
    return result


def shift(v, amount):
    n = len(v)
    return tuple(
        v[(i - amount) % n] * (-1 if (i - amount) // n % 2 else 1) for i in range(n)
    )


def relative_norm(g):
    a = fmpz_poly(g[::2])
    b = fmpz_poly(g[1::2])
    return list(map(int, (a * a - fmpz_poly([0, 1]) * b * b).coeffs()))


def evaluate(v, root, p):
    return sum(x * pow(root, j, p) for j, x in enumerate(v)) % p


def energy(v):
    return sum(x * x for x in v)


def degree_candidate(degree, p, omega):
    rows = [[0] * (degree + 1) for _ in range(degree + 1)]
    rows[0][0] = p
    for j in range(1, degree + 1):
        rows[j][0], rows[j][j] = -pow(omega, j, p), 1
    first = fmpz_mat(rows).lll(delta=0.99, eta=0.51, gram="exact").tolist()[0]
    g = [int(coefficient) for coefficient in first]
    while not g[-1]:
        g.pop()
    divisor = gcd(*g) * (1 if g[-1] > 0 else -1)
    return [x // divisor for x in g]


def inverse_column(matrix, modulus):
    inverse = matrix.inv()
    numerator = tuple(int(inverse[j, 0] * modulus) for j in range(matrix.nrows()))
    assert tuple(matrix * fmpz_mat([[x] for x in numerator])) == (modulus,) + (0,) * (
        matrix.nrows() - 1
    )
    return numerator


def multiplication_matrix(coefficients):
    return fmpz_mat(
        [shift(coefficients, j) for j in range(len(coefficients))]
    ).transpose()


def inverse_classes(g, n, p, omega, target):
    g = reduce_word(g, n)
    matrix = multiplication_matrix(g)
    modulus = abs(int(matrix.det()))
    assert modulus % p == 0 and evaluate(g, omega, p) == 0
    numerator = inverse_column(matrix, modulus)
    generators = [tuple(p * x % modulus for x in numerator)]
    for j in range(1, n):
        rho = pow(omega, j, p)
        generators.append(
            tuple(
                (u - rho * x) % modulus for u, x in zip(shift(numerator, j), numerator)
            )
        )
    generators = set(generators)
    origin = tuple(target * x % modulus for x in numerator)
    found = {origin}
    pending = deque([origin])
    while pending:
        current = pending.popleft()
        for gen in generators:
            point = tuple((x + y) % modulus for x, y in zip(current, gen))
            if point not in found:
                found.add(point)
                pending.append(point)
    assert len(found) == modulus // p
    return modulus, numerator, sorted(found)


def sum_output(coefficients, digits, i):
    n = len(digits)
    return sum(
        c * digits[(i - j) % n] * (-1 if i < j else 1)
        for j, c in enumerate(coefficients)
    )


def choose(g, n, p, root, target, nonzero):
    modulus, inverse, classes = inverse_classes(g, n, p, root, target)
    coefficients = reduce_word(g, n)
    while not coefficients[-1]:
        coefficients.pop()
    width = len(coefficients) - 1
    bound = None
    for c in classes:
        centered = tuple((x + modulus // 2) % modulus - modulus // 2 for x in c)
        outputs = tuple(sum_output(coefficients, centered, i) for i in range(n))
        assert all(x % modulus == 0 for x in outputs)
        cost = sum((x // modulus) ** 2 for x in outputs)
        if cost or not nonzero:
            bound = cost if bound is None else min(bound, cost)
    if target == 0:
        bound = (
            energy(coefficients) if bound is None else min(bound, energy(coefficients))
        )
    assert bound is not None
    # All inverse rows have this same norm by negacyclic symmetry.
    limit = isqrt(bound * energy(inverse))
    trials, max_alphabet, best = 0, 0, None
    eta = root * root % p
    for c in classes:
        digits = [
            range(r - ((r + limit) // modulus) * modulus, limit + 1, modulus) for r in c
        ]
        max_alphabet = max(max_alphabet, *(len(values) for values in digits))
        for first in product(*digits[:width]):
            states = {(first, 0): (0, 0)}
            for i in range(width, n):
                next_states = {}
                for (prior, flags), (cost, label) in states.items():
                    for y in digits[i]:
                        trials += 1
                        window = prior + (y,)
                        output, rem = divmod(
                            sum(a * z for a, z in zip(coefficients, reversed(window))),
                            modulus,
                        )
                        assert rem == 0
                        total = cost + output * output
                        if total > bound:
                            continue
                        flag = flags | ((1 << (i % 2)) if output else 0)
                        key = window[1:], flag
                        trial = (
                            total,
                            (label + output * pow(eta, i // 2, p)) % p
                            if i % 2
                            else label,
                        )
                        if key not in next_states or trial < next_states[key]:
                            next_states[key] = trial
                states = next_states
            for (last, flags), (cost, label) in states.items():
                for i in range(width):
                    numerator = sum(
                        a * (first[i - j] if j <= i else -last[i - j])
                        for j, a in enumerate(coefficients)
                    )
                    output, rem = divmod(numerator, modulus)
                    assert rem == 0
                    cost += output * output
                    if output:
                        flags |= 1 << (i % 2)
                        if i % 2:
                            label = (label + output * pow(eta, i // 2, p)) % p
                if cost <= bound and (flags or not nonzero):
                    trial = cost, label, flags
                    if best is None or trial < best:
                        best = trial
    assert best is not None
    cost, right, flags = best
    return cost, (target - root * right) % p, right, flags, trials, max_alphabet


def solve(n, g, p, omega, target, nonzero, stats):
    if target == 0 and not nonzero:
        return (0,) * n
    if n == 1:
        x = (target + p // 2) % p - p // 2
        return (x if x or not nonzero else p,)
    cost, left, right, flags, trials, alphabet = choose(g, n, p, omega, target, nonzero)
    stats.append((n, cost, left, right, trials, alphabet))
    child, eta = relative_norm(g), pow(omega, 2, p)
    a = solve(n // 2, child, p, eta, left, bool(flags & 1), stats)
    b = solve(n // 2, child, p, eta, right, bool(flags & 2), stats)
    word = tuple(x for pair in zip(a, b) for x in pair)
    assert energy(word) == cost and evaluate(word, omega, p) == target
    return word


def candidate_budget(g, n, p, omega, max_degree, budget):
    if len(g) == 1 or evaluate(g, omega, p):
        return "native equation"
    d = n
    while d > 1:
        vector = reduce_word(g, d)
        matrix = multiplication_matrix(vector)
        modulus = abs(int(matrix.det()))
        h, remainder = divmod(modulus, p)
        assert h and not remainder
        if h > 2**max_degree * budget:
            return "index"
        numerator = inverse_column(matrix, modulus)
        # ||C||_F^2 = d*q(vector); ||C^-1||_F^2 = d*q(numerator)/modulus^2.
        # Cancel the d factors in the square of the theorem's Frobenius comparison.
        rhs = modulus * (2 * d) ** max_degree * budget
        if h * h * energy(vector) * energy(numerator) > rhs * rhs:
            return f"Frobenius at degree {d}"
        d, g = d // 2, relative_norm(g)
    return "pass"


def capped_solve(n, p, omega, max_degree, budget, target, nonzero):
    """Return a checked answer or inconclusive in the large-p, large-dimension branch.

    The theorem's separate small-dimension and small-residue alternatives are
    outside this replay. No coset enumeration occurs before all gate checks pass.
    """
    if n < 4 * max_degree or p <= 2 ** (5 * max_degree**2) * budget:
        return None, [(0, "outside acquisition branch")]
    attempts = []
    for degree in range(1, max_degree + 1):
        g = degree_candidate(degree, p, omega)
        status = candidate_budget(g, n, p, omega, max_degree, budget)
        attempts.append((degree, status))
        if status == "pass":
            stats = []
            f = solve(n, g, p, omega, target, nonzero, stats)
            assert evaluate(f, omega, p) == target and (not nonzero or any(f))
            return (g, f, stats), attempts
    return None, attempts


def cyclic_oracle(n, p, omega):
    table = {(0, False): 0}
    for j in range(n):
        new = {}
        for (target, used), cost in table.items():
            for x in (*range(-p // 2 + 1, p // 2 + 1), p):
                key = (target + x * pow(omega, j, p)) % p, used or x != 0
                value = cost + x * x
                new[key] = min(new.get(key, value), value)
        table = new
    return table


def check_mahler_bound(n, g, p, omega, measure):
    """Check the theorem's bound, even using larger rational convolution norms."""
    degree, d = len(g) - 1, n
    original = int(abs(fmpz_poly(g).resultant(fmpz_poly([1] + [0] * (n - 1) + [1]))))
    while d > 1:
        modulus, numerator, _ = inverse_classes(g, d, p, omega, 0)
        assert modulus == original
        lhs = sum(map(abs, reduce_word(g, d))) * sum(map(abs, numerator))
        assert lhs <= (2 * d) ** degree * measure**n
        d, g, omega = d // 2, relative_norm(g), pow(omega, 2, p)


def main():
    n, p, omega = 8, 17, 3
    oracle = cyclic_oracle(n, p, omega)
    for g in ([1, 2, 3], [2, -1, 2]):
        for t in range(p):
            for nonzero in (False, True) if t == 0 else (True,):
                word = solve(n, g, p, omega, t, nonzero, [])
                assert energy(word) == (oracle[t, True] if nonzero else 0)
        print(
            f"n={n} p={p} quadratic {g}: all {p} targets and nonzero zero-target passed"
        )
    # The second filter is reciprocal, with two exactly unit-modulus roots.
    assert int(fmpz_poly([2, -1, 2]).resultant(fmpz_poly([1] + [0] * 7 + [1]))) == p * p
    check_mahler_bound(n, [2, -1, 2], p, omega, 2)
    # These nonreciprocal filters have roots of modulus sqrt(A/(A+1)).
    for n, p, omega in (
        (
            8,
            191571990662560223178015357261903607788112519692619073,
            162594720521252187473922381276816102542348290083945754,
        ),
        (
            8,
            3533695301156183413374900269852077460108949605217227821216188432028068673,
            979932310819489106791873367674238715825258288540734470995456061409330336,
        ),
    ):
        assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
        for t in (0, p // 3):
            answer, attempts = capped_solve(n, p, omega, 2, 1, t, True)
            assert attempts == [(1, "index"), (2, "pass")] and answer is not None
            g, f, stats = answer
            a = g[0]
            assert g == [a, 1, a + 1] and 4 * energy(g) ** 2 < p
            assert a**n < (a + 1) ** n < p
            full = int(fmpz_poly(g).resultant(fmpz_poly([1] + [0] * (n - 1) + [1])))
            assert full == 2 * p
            check_mahler_bound(n, g, p, omega, a + 1)
            if t == 0:
                den, inverse, _ = inverse_classes(g, n, p, omega, 0)
                assert all(
                    sum_output(inverse, f, i) % den == den // 2 for i in range(n)
                )
            print(
                f"prime bits={p.bit_length()} k=2 K=1 attempts={attempts} A={a} h={full // p} "
                f"target={'zero' if not t else 'floor(p/3)'} cost={energy(f)} "
                f"filter cost={energy(g)}, max alphabet={max(s[-1] for s in stats)}, "
                f"interior trials={sum(s[-2] for s in stats)}"
            )

    # Deliberately ill-conditioned quadratic, selected by placing its roots
    # near two primitive 16th roots. Index alone would accept this input at K=1.
    n, p, omega = 8, 39120575617203054559520401, 16133129020451635640135815
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    answer, attempts = capped_solve(n, p, omega, 2, 1, 0, True)
    assert answer is None and attempts == [(1, "index"), (2, "Frobenius at degree 8")]
    print(f"prime bits={p.bit_length()} k=2 K=1 attempts={attempts}: inconclusive")


if __name__ == "__main__":
    main()
