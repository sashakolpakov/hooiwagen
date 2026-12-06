"""Original-prime divisibility certificates for a coarse dyadic ratio."""

import sys
from argparse import ArgumentParser
from pathlib import Path

from flint import fmpz_mat, fmpz_poly
from sympy import Matrix, eye


def energy(word):
    return sum(a * a for a in word)


def multiply(x, y, modulus=None):
    n = len(x)
    poly = fmpz_poly(list(x)) * fmpz_poly(list(y))
    result = tuple(int(poly[i] - poly[i + n]) for i in range(n))
    return result if modulus is None else tuple(c % modulus for c in result)


def move(word, exponent):
    n = len(word)
    result = [0] * n
    for i, value in enumerate(word):
        wrap, j = divmod(exponent * i, n)
        result[j] = value if wrap % 2 == 0 else -value
    return tuple(result)


def resultant(word):
    return abs(int(fmpz_poly(list(word)).resultant(
        fmpz_poly([1] + [0] * (len(word) - 1) + [1]))))


def lift_root(n, p, root, depth):
    modulus = p
    deriv_inv = pow(n * pow(root, n - 1, p), -1, p)
    for _ in range(1, depth):
        value = (pow(root, n, modulus * p) + 1) // modulus
        root += (-value * deriv_inv % p) * modulus
        modulus *= p
    assert pow(root, n, modulus) == modulus - 1
    return root


def exponent(number, p):
    value = 0
    while number % p == 0:
        value += 1
        number //= p
    return value


def exact_valuations(word, p, root):
    n = len(word)
    total = exponent(resultant(word), p)
    precision = total + 1
    high_root = lift_root(n, p, root, precision)
    modulus = p ** precision
    vals = []
    for j in range(1, 2 * n, 2):
        rho = pow(high_root, j, modulus)
        reading = sum(int(a) * pow(rho, i, modulus) for i, a in enumerate(word)) % modulus
        assert reading != 0
        vals.append(exponent(reading, p))
    assert sum(vals) == total
    return tuple(vals)


def twist(orders, gamma):
    n = len(orders)
    return tuple(orders[((gamma * j) % (2 * n)) // 2] for j in range(1, 2 * n, 2))


def pair_orders(orders):
    return tuple(2 * d for d in orders), tuple(
        d + e for d, e in zip(twist(orders, 5), twist(orders, -3)))


def ratio_reading(f, bits):
    n = len(f)
    modulus = 1 << bits
    one = (1,) + (0,) * (n - 1)
    z = Matrix(n, n, lambda i, j: int(i == j + 1) - int(i == 0 and j == n - 1))
    normalized = Matrix(f)
    valuation = 0
    pi_inv = (eye(n) + z).inv()
    while sum(normalized) % 2 == 0:
        normalized = pi_inv * normalized
        assert all(x.q == 1 for x in normalized)
        valuation += 1
    normalized = tuple(int(a) % modulus for a in normalized)
    pi_sigma = (1, -1, 1, -1, 1) + (0,) * (n - 5)
    # (1+X^-3)/(1+X) = X^-3 (1-X+X²).
    pi_tau = move((1, -1, 1) + (0,) * (n - 3), 1)
    pi_tau = multiply((0,) * (n - 3) + (-1, 0, 0), pi_tau, modulus)
    denom = multiply(move(normalized, 5), move(normalized, -3), modulus)
    scale = multiply(pi_sigma, pi_tau, modulus)
    for _ in range(valuation):
        denom = multiply(denom, scale, modulus)
    # x^n is 1 modulo 2 for every unit; successive squaring kills higher bits.
    inv = one
    remaining = n * modulus - 1
    while remaining:
        if remaining % 2:
            inv = multiply(inv, denom, modulus)
        denom = multiply(denom, denom, modulus)
        remaining //= 2
    h = multiply(multiply(normalized, normalized, modulus), inv, modulus)
    a = multiply(f, f)
    b = multiply(move(f, 5), move(f, -3))
    assert tuple((x - y) % modulus for x, y in zip(a, multiply(h, b))) == (0,) * n
    return h


def basis_of_module(p, root, h, bits, orders):
    n = len(h)
    q = 1 << bits
    va, vb = pair_orders(orders)
    max_ord = max(va + vb)
    omega = lift_root(n, p, root, max_ord)
    common = q * p ** max_ord
    rows = []
    for k, exponents in enumerate((va, vb)):
        for j, power in enumerate(exponents):
            if not power:
                continue
            mod = p ** power
            rho = pow(omega, 2 * j + 1, mod)
            carry = common // mod
            values = [carry * pow(rho, i, mod) for i in range(n)]
            rows.append([0] * (k * n) + values + [0] * ((1 - k) * n))
    shifts = [multiply(h, tuple(int(i == j) for i in range(n)), q) for j in range(n)]
    for i in range(n):
        rows.append([common // q * int(i == j) for j in range(n)] +
                    [-common // q * shifts[j][i] for j in range(n)])
    ambient = [[common * int(i == j) for j in range(2 * n)] for i in range(2 * n)]
    dual_scaled = fmpz_mat(ambient + rows).hnf()
    dual_rows = fmpz_mat(dual_scaled.tolist()[:2 * n])
    primal = common * dual_rows.inv().transpose()
    reduced = fmpz_mat([[int(a) for a in row] for row in primal.tolist()]).lll(gram='exact')
    assert abs(int(reduced.det())) == q ** n * p ** (4 * sum(orders))
    return [tuple(map(int, row)) for row in reduced.tolist()]


def short_row(p, root, h, bits, orders):
    basis = basis_of_module(p, root, h, bits, orders)
    combos = list(basis)
    for i, x in enumerate(basis):
        for y in basis[:i]:
            for sign in (-1, 1):
                combos.append(tuple(a + sign * b for a, b in zip(x, y)))
    return min(combos, key=energy)


def row_passes(B, p, bits, orders, row, use_native):
    n = len(orders)
    gain = p ** (8 * sum(orders)) if use_native else 1
    return 2 ** (2 * bits * n) * gain > (4 * B * B * energy(row)) ** n


def symmetry_mass(orders, gamma):
    a, b = pair_orders(orders)
    return sum(min(x + y, v + w) for x, y, v, w in zip(a, twist(b, gamma), twist(a, gamma), b))


def symmetry_passes(B, p, bits, orders, gamma):
    n = len(orders)
    return 2 ** (bits * n) * p ** symmetry_mass(orders, gamma) > (4 * B * B) ** n


def subgroup_order(generators, n):
    group = {1}
    for gamma in generators:
        old = group.copy()
        base = gamma
        while base not in old:
            group.update(base * item % (2 * n) for item in old)
            base = base * gamma % (2 * n)
    return len(group)


def cross(row, word):
    n = len(word)
    a = multiply(word, word)
    b = multiply(move(word, 5), move(word, -3))
    ua, vb = multiply(row[:n], b), multiply(row[n:], a)
    return tuple(x - y for x, y in zip(ua, vb))


def recovered_orders(a, b, p, root):
    n = len(a)
    val_a = exact_valuations(a, p, root)
    val_b = exact_valuations(b, p, root)
    diff = Matrix([i - j for i, j in zip(val_a, val_b)])
    rows = []
    for i, j in enumerate(range(1, 2 * n, 2)):
        row = [0] * n
        row[i] += 2
        row[(5 * j % (2 * n)) // 2] -= 1
        row[(-3 * j % (2 * n)) // 2] -= 1
        rows.append(row)
    offsets, params = Matrix(rows).gauss_jordan_solve(diff)
    vals = list(offsets.subs(dict.fromkeys(params, 0)))
    assert all(x.q == 1 for x in vals)
    for res in (1, 3):
        ids = [i for i, j in enumerate(range(1, 2 * n, 2)) if j % 4 == res]
        least = min(vals[i] for i in ids)
        for i in ids:
            vals[i] -= least
    return tuple(map(int, vals))


def primitive_units(word, p, root):
    n = len(word)
    orders = exact_valuations(word, p, root)
    modulus = p ** (1 + max(orders))
    high_root = lift_root(n, p, root, 1 + max(orders))
    values = []
    for j, order in enumerate(orders):
        rho = pow(high_root, 2 * j + 1, modulus)
        reading = sum(a * pow(rho, i, modulus) for i, a in enumerate(word)) % modulus
        value, rem = divmod(reading, p ** order)
        assert not rem and value % p
        values.append(value % p)
    return tuple(values)


def half_cycle_characters(a, b, p, root):
    n = len(a)
    mask = [pow(u * pow(v, -1, p) % p, (p - 1) // 2, p) != 1 for u, v in
            zip(primitive_units(a, p, root), primitive_units(b, p, root))]
    return tuple(sum(mask[(r * pow(5, j, 2 * n) % (2 * n)) // 2]
                     for j in range(parity, n // 2, 2)) % 2
                 for r in (1, 3) for parity in (0, 1))


def exact_relative_norm_one(a, b):
    n = len(a)
    u = v = (1,) + (0,) * (n - 1)
    for j in range(n // 2):
        rho = pow(5, j, 2 * n)
        u = multiply(u, move(a, rho))
        v = multiply(v, move(b, rho))
    return u == v


def character_rejection():
    p, root, f = CONTROLS[1]
    n = len(f)
    modulus = 8
    nonsquare = next(t for t in range(2, p) if pow(t, (p - 1) // 2, p) == p - 1)
    # CRT idempotent for the place zeta=omega. All other places get zero.
    scale = (nonsquare - 1) * pow(n * modulus, -1, p) % p
    alpha = tuple(modulus * (scale * pow(root, -i, p) % p) + int(i == 0) for i in range(n))
    a = multiply(f, f)
    b = multiply(move(f, 5), move(f, -3))
    ap = multiply(a, alpha)
    bp = multiply(b, move(alpha, 5))
    assert exact_to_dyadic(ap + bp, 3) == ratio_reading(f, 3)
    assert exact_relative_norm_one(ap, bp)
    assert recovered_orders(ap, bp, p, root) == exact_valuations(f, p, root)
    assert half_cycle_characters(a, b, p, root) == (0, 0, 0, 0)
    mask = half_cycle_characters(ap, bp, p, root)
    assert mask == (1, 1, 0, 0)
    print(f"false exact n={n} p={p} same_coarse_and_valuations=True "
          f"relative_norm_one=True original_p_half_cycle_bits={mask}")


def patterns(n, max_mass):
    def nonnegative(remaining, places):
        if places == 1:
            yield (remaining,)
            return
        for i in range(remaining + 1):
            for suffix in nonnegative(remaining - i, places - 1):
                yield (i,) + suffix
    for total in range(1, max_mass + 1):
        for rest in nonnegative(total - 1, n):
            yield (rest[0] + 1,) + rest[1:]


CONTROLS = (
    (337, 191, (-2, 1, 0, 0, 1, 0, 0, 0)),
    (881, 767, (-1, -1, 0, 1, -1, -1, 1, -1)),
    (65537, 2, (2, -1) + (0,) * 14),
    (1697, 1661, (0, 0, 0, 0, 1, 1, 2, -1)),
    (5953, 2840, tuple(int(i in (0, 5, 16, 19)) for i in range(32))),
)


def exact_to_dyadic(row, bits):
    n = len(row) // 2
    numerator, denominator = row[:n], row[n:]
    columns = [multiply(denominator, tuple(int(i == j) for i in range(n))) for j in range(n)]
    exact = Matrix(columns).T.inv() * Matrix(numerator)
    modulus = 1 << bits
    return tuple(int(a.p) * pow(int(a.q), -1, modulus) % modulus for a in exact)


def half_ball_minimum(n, p, root, cap):
    powers = [pow(root, i, p) for i in range(n)]

    def layer(indices):
        costs = {0: 0}
        nonzero_costs = {}

        def walk(at, used, residue):
            if at == len(indices):
                if used:
                    old = nonzero_costs.get(residue, cap + 1)
                    nonzero_costs[residue] = min(old, used)
                costs[residue] = min(costs.get(residue, cap + 1), used)
                return
            digit = 0
            while digit * digit + used <= cap:
                next_cost = used + digit * digit
                amount = digit * powers[indices[at]]
                walk(at + 1, next_cost, (residue + amount) % p)
                if digit:
                    walk(at + 1, next_cost, (residue - amount) % p)
                digit += 1

        walk(0, 0, 0)
        return costs, nonzero_costs

    l, ln = layer(tuple(range(n // 2)))
    r, rn = layer(tuple(range(n // 2, n)))
    return min(
        min((cost + r.get(-resid % p, cap + 1) for resid, cost in ln.items()), default=cap + 1),
        min((cost + l.get(-resid % p, cap + 1) for resid, cost in rn.items()), default=cap + 1),
    )


def explore(extended=False):
    here = Path(__file__).resolve().parent
    fallback = Path.cwd() / "experiments"
    sys.path.insert(0, str(here if (here / "dyadic_ratio_log_join.py").is_file() else fallback))
    from dyadic_ratio_log_join import (
        gaussian_line_word,
        log_quotient,
        read_ratio_from_word,
    )

    for p, root, word in CONTROLS if extended else CONTROLS[:4]:
        n = len(word)
        B = energy(word)
        d_target = exact_valuations(word, p, root)
        S = 0
        while p ** (S + 1) <= B ** (n // 2):
            S += 1
        known_panels = list(patterns(n, S))
        assert d_target in known_panels
        assert half_ball_minimum(n, p, root, B) == B
        for bits in range(1, 9):
            h = ratio_reading(word, bits)
            assert h == read_ratio_from_word(word, bits)[0]
            matched = []
            for orders in known_panels:
                row = short_row(p, root, h, bits, orders)
                if not row_passes(B, p, bits, orders, row, True):
                    continue
                if not any(row[:n]) or not any(row[n:]):
                    continue
                try:
                    recovered = recovered_orders(row[:n], row[n:], p, root)
                    if recovered != orders:
                        continue
                    high_bits = n + 4
                    lifted = exact_to_dyadic(row, high_bits)
                    y = log_quotient(lifted, n, high_bits)
                except (AssertionError, ValueError):
                    continue
                found = gaussian_line_word(y, p, root, high_bits - 1)
                if found is None:
                    continue
                assert sum(a * pow(root, i, p) for i, a in enumerate(found)) % p == 0
                if energy(found) <= B:
                    matched.append((orders, row, energy(found)))
            if not matched:
                continue
            orders, row, q_output = next(item for item in matched if item[0] == d_target)
            assert cross(row, word) == (0,) * n
            ordinary_row = short_row(p, root, h, bits, (0,) * n)
            ordinary_pass = row_passes(B, p, bits, (0,) * n, ordinary_row, False)
            if p == 1697:
                assert len(known_panels) == 1 and bits == 2 and not ordinary_pass
                assert energy(row) == 102 and resultant(word) == p
                assert 2 ** (bits * n) * p ** (4 * sum(orders)) <= (4 * B * B) ** n
            elif n <= 16:
                assert len(known_panels) == 1 and bits == 3 and not ordinary_pass
                assert 2 ** (bits * n) * p ** (4 * sum(orders)) > (4 * B * B) ** n
            print(f"true n={n} p={p} energy={B} panels={len(known_panels)} "
                  f"coarse_bits={bits} row_energy={energy(row)} "
                  f"ordinary_row_energy={energy(ordinary_row)} ordinary_pass={ordinary_pass} "
                  f"exact_native_leaf={q_output}")
            break
        else:
            raise AssertionError("no input-prime row certified the supplied coarse ratio")

    n, p, B, bits = 8, 881, 7, 6
    h = (1, 0, 2) + (0,) * (n - 3)
    gamma = 9
    assert move(h, gamma) == h
    assert 2 ** bits <= 4 * B * B
    for orders in patterns(n, 1):
        assert symmetry_mass(orders, gamma) == 2
        assert symmetry_passes(B, p, bits, orders, gamma)
        assert subgroup_order([gamma], n) > sum(orders)
    print(f"false n={n} p={p} energy_cap={B} coarse_bits={bits} "
          "nonmonomial_gamma9_fixed_panel_excluded=True")
    character_rejection()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="also try all 33 panels at degree 32")
    explore(parser.parse_args().extended)
