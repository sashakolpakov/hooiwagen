"""Select a single rotation-invariant product on the n=8, p=337 first shell.

Needs python-flint, NumPy and PARI/GP. The --audit option separately enumerates
the ternary basis box and checks every product-conditioned energy moment.
"""

import argparse
from itertools import product

import numpy as np
from flint import fmpq_mat, fmpz_mat, fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat
from native_joint_trit_grams import BASE, CAP, GRAM, OMEGA, N, P, passes, source_powers
from native_kloosterman_moments import elliptic_sums


def evaluate(row, point):
    result = point * 0
    for coefficient in reversed(row):
        result = result * point + int(coefficient)
    return result


def coefficients(element, degree):
    digits = list(map(int, element.to_list()))
    return tuple(digits + [0] * (degree - len(digits)))


def native_chart():
    assert abs(int(fmpz_mat(BASE.tolist()).det())) == P
    assert not any((BASE @ [pow(OMEGA, j, P) for j in range(N)]) % P)
    inv = fmpq_mat(GRAM.tolist()).inv()
    assert min(GRAM.diagonal()) == CAP and CAP * max(inv[i, i] for i in range(N)) < 4
    ring = fmpz_mod_poly_ctx(3)
    factors = (ring.gen() ** N + 1).factor()[1]
    modulus = min(
        (polynomial for polynomial, _ in factors),
        key=lambda polynomial: tuple(map(int, polynomial.coeffs())),
    )
    field = fq_default_ctx(modulus=modulus, var="a")
    d = modulus.degree()
    eta = field.gen()
    assert 2 * d == N and eta**N == field(-1)
    readings = [(evaluate(row, eta), evaluate(row, eta.inverse())) for row in BASE]
    direct = nmod_mat(
        [[a for val in pair for a in coefficients(val, d)] for pair in readings], 3
    )
    trace = nmod_mat(
        [
            [int((val * eta**j).trace()) for val in pair for j in range(d)]
            for pair in readings
        ],
        3,
    )
    return field, modulus, direct.inv(), trace.inv()


def product_moments(field, modulus, inverse_trace, max_degree):
    d = modulus.degree()
    labels = [field(list(key)) for key in product(range(3), repeat=d)]
    q = len(labels)
    sums = elliptic_sums(modulus, labels[1:])
    frequencies, _, _, levels, width = source_powers(2 * max_degree)
    traces = (frequencies @ np.array(inverse_trace.tolist(), dtype=int).T) % 3
    normals = [(field(v[:d].tolist()), field(v[d:].tolist())) for v in traces]
    shape = [(a.is_zero(), b.is_zero(), a * b) for a, b in normals]

    def price(h, a_zero, b_zero, ab):
        if h.is_zero():
            # The two axes intersect at the origin.
            return q * int(a_zero) + q * int(b_zero) - 1
        if a_zero and b_zero:
            return q - 1
        if a_zero or b_zero:
            return -1
        return sums[h * ab]

    fourier = np.array(
        [[price(h, *pair) for pair in shape] for h in labels], dtype=object
    )
    moments = []
    for j, level in enumerate(levels):
        value = fourier @ level
        assert np.all(value % 3**j == 0)
        moments.append(value // 3**j)
    table = np.array(moments, dtype=object).T
    table[0, 0] -= 1
    return labels, table, width, len(sums)


def test_grades(labels, table, degree):
    by_grade, pooled = [], []
    for e in range(1, CAP + 1):
        # n E = 2 Tr(h) mod 3 by summing x(rho)x(rho^-1) over all
        # primitive roots. Here n=8, so E equals Tr(h) modulo three.
        allowed = [j for j, h in enumerate(labels) if int(h.trace()) == e % 3]
        survivors = [j for j in allowed if passes(table[j], e, degree, 2 * N)]
        by_grade.append(survivors)
        pooled.append(passes(table[allowed].sum(axis=0), e, degree, 2 * N))
    return by_grade, pooled


def trace_frequency_levels(field, modulus, inverse_trace, degree):
    """Group native source Fourier terms by (zero frequency, A*B)."""
    d = modulus.degree()
    frequencies, _, _, levels, _ = source_powers(2 * degree)
    readings = frequencies @ np.array(inverse_trace.tolist(), dtype=int).T % 3
    groups = {}
    indices = []
    for digits in readings:
        a, b = field(digits[:d].tolist()), field(digits[d:].tolist())
        shape = (a.is_zero() and b.is_zero(), a * b)
        indices.append(groups.setdefault(shape, len(groups)))
    compressed = np.zeros((len(groups), len(levels)), dtype=object)
    for j, level in enumerate(levels):
        np.add.at(compressed[:, j], indices, level)
    return list(groups), compressed


def trace_bins(field, shapes, levels, probes):
    """Contract the product-trace constraints directly over F3 multipliers."""
    size = int(field.order())
    readings = list(product(range(3), repeat=len(probes)))
    primitive = [v for v in readings if next((n for n in v if n), 0) == 1]
    kernel = np.zeros((len(readings), len(shapes)), dtype=object)
    kernel[:] = [size**2 * int(both_zero) for both_zero, _ in shapes]
    targets = np.array(readings, dtype=int)
    for v in primitive:
        # Pair the multiplier v with -v. Their characters sum to 2 or -1.
        c = sum((x * probe for x, probe in zip(v, probes)), field(0))
        offset = (targets @ np.array(v, dtype=int))[:, None]
        if c.is_zero():
            weight = np.array([size**2 * int(z) for z, _ in shapes])
            kernel += np.where(offset % 3 == 0, 2, -1) * weight
        else:
            cinv = c.inverse()
            ab_trace = np.array([int((ab * cinv).trace()) for _, ab in shapes])
            kernel += size * np.where((offset + ab_trace) % 3 == 0, 2, -1)
    values = kernel @ levels
    denominators = len(readings) * 3 ** np.arange(values.shape[1], dtype=object)
    assert np.all(values % denominators == 0)
    values //= denominators
    values[0, 0] -= 1
    return dict(zip(readings, values))


def mass_cap(moments, e, degree):
    """Largest integer atom at e allowed by the truncated moment Gram."""
    lo, hi = 0, int(moments[0]) + 1
    while hi - lo > 1:
        trial = (lo + hi) // 2
        if passes(moments, e, degree, trial):
            lo = trial
        else:
            hi = trial
    return lo


def run_trace_selector(field, modulus, inverse_direct, inverse_trace, audit_table):
    degree = 5
    eta = field.gen()
    basis = [eta**i for i in range(4)]
    shapes, levels = trace_frequency_levels(field, modulus, inverse_trace, degree)

    def price(probes):
        result = trace_bins(field, shapes, levels, probes)
        if audit_table:
            labels, full = audit_table
            check = {v: np.zeros(2 * degree + 1, dtype=object) for v in result}
            for h, moments in zip(labels, full):
                check[tuple(int((h * beta).trace()) for beta in probes)] += moments
            assert all(np.array_equal(result[v], check[v]) for v in result)
        return result

    base = price(basis[:1])
    caps = [mass_cap(base[e % 3,], e, degree) for e in range(1, CAP + 1)]
    assert caps == [6, 5, 13, 16, 13, 40]
    print("Energy trace only: 3 bins, degree-5 integer mass caps", caps)
    selected = [CAP % 3]
    for beta in basis[1:]:
        data = price([basis[0], beta])
        trial_caps = [
            [mass_cap(data[e % 3, trit], e, degree) for trit in range(3)]
            for e in range(1, CAP + 1)
        ]
        assert all(max(row) < 2 * N for row in trial_caps[:-1])
        keep = [trit for trit, cap in enumerate(trial_caps[-1]) if cap >= 2 * N]
        assert len(keep) == 1
        selected.extend(keep)
        print(
            "Scalar probe",
            beta,
            "9 joint bins, lower-grade maxima",
            [max(row) for row in trial_caps[:-1]],
            "at six",
            trial_caps[-1],
        )

    pairing = nmod_mat(
        [[int((xi * beta).trace()) for xi in basis] for beta in basis], 3
    )
    product_digits = pairing.inv() * nmod_mat([[v] for v in selected], 3)
    h = field([int(a) for a in product_digits.entries()])
    assert h == eta
    # eta^2 generates F9. Two absolute trace coordinates give its nondegenerate
    # trace pairing on Tr_{81/9}(beta*h). Every one of the nine values is priced.
    for beta in basis[:2]:
        data = price([basis[0], beta, beta * eta**2])
        for d in (3, 4, 5):
            survivors = [
                [
                    s
                    for s in product(range(3), repeat=2)
                    if passes(data[(e % 3, *s)], e, d, 2 * N)
                ]
                for e in range(1, CAP + 1)
            ]
            if d == 5:
                assert not any(survivors[:-1]) and len(survivors[-1]) == 1
                assert survivors[-1][0] == tuple(
                    int((h * gamma).trace()) for gamma in (beta, beta * eta**2)
                )
            print(
                "F9 probe",
                beta,
                "27 joint bins, degree",
                d,
                "survivors by grade",
                list(map(len, survivors)),
            )
    candidates = decode_representatives(field, modulus, inverse_direct, h)
    accepted = [row for row in candidates if row[0] <= CAP]
    assert len(candidates) == 5 and len(accepted) == 1 and accepted[0][0] == CAP
    print(
        "Four scalar traces",
        selected,
        "select h =",
        h,
        "; 5 first-factor representatives checked, winner",
        accepted[0],
    )


def decode_representatives(field, modulus, inverse_direct, h):
    # Multiplication by X acts as (u,v) -> (eta*u, eta^-1*v).
    d, eta = modulus.degree(), field.gen()
    # The quotient has prime order five. A nontrivial coset generates it.
    quotient_order = (3**d - 1) // (2 * N)
    generator = 1 + eta
    assert quotient_order == 5 and generator ** (2 * N) != field(1)
    physical = []
    for j in range(quotient_order):
        u = eta * generator**j
        v = h / u
        target = [*coefficients(u, d), *coefficients(v, d)]
        reduced = nmod_mat([target], 3) * inverse_direct
        z = np.array([(int(a) + 1) % 3 - 1 for a in reduced.entries()], dtype=int)
        x = z @ BASE
        assert evaluate(x, eta) == u and evaluate(x, eta.inverse()) == v
        assert sum(int(a) * pow(OMEGA, j, P) for j, a in enumerate(x)) % P == 0
        physical.append((int(x @ x), tuple(map(int, x))))
    return sorted(physical)


def audit(field, labels, table):
    lookup = {h: j for j, h in enumerate(labels)}
    checked = np.zeros_like(table)
    eta = field.gen()
    shell = set()
    for z in product((-1, 0, 1), repeat=N):
        if not any(z):
            continue
        x = np.array(z, dtype=int) @ BASE
        e = int(x @ x)
        h = evaluate(x, eta) * evaluate(x, eta.inverse())
        assert e % 3 == int(h.trace())
        key = lookup[h]
        value = 1
        for j in range(table.shape[1]):
            checked[key, j] += value
            value *= e
        if e <= CAP:
            shell.add((e, key))
    assert np.array_equal(checked, table)
    print(
        "Independent physical cube audit",
        3**N - 1,
        "words,",
        table.size,
        "moments, occupied (e,key)",
        shell,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument(
        "--traces",
        action="store_true",
        help="Price scalar and F9 trace bins directly; compare full products only with --audit",
    )
    args = parser.parse_args()
    field, modulus, inverse_direct, inverse_trace = native_chart()
    if args.traces:
        comparison = None
        if args.audit:
            labels, table, _, _ = product_moments(field, modulus, inverse_trace, 5)
            audit(field, labels, table)
            comparison = labels, table
        run_trace_selector(field, modulus, inverse_direct, inverse_trace, comparison)
        return
    labels, table, support, elliptic = product_moments(field, modulus, inverse_trace, 3)
    print(
        "Field",
        modulus,
        "signed energy frequencies",
        support,
        "elliptic traces",
        elliptic,
        "labels",
        len(labels),
        "Fourier modes",
        3**N,
    )
    for d in range(4):
        stages, pooled = test_grades(labels, table, d)
        print(
            "PSD degree",
            d,
            "product labels surviving per grade",
            [len(v) for v in stages],
            "pooled energies surviving",
            [j for j, passed in enumerate(pooled, 1) if passed],
        )
        if not any(stages[:-1]) and len(stages[-1]) == 1:
            break
    assert d == 3 and all(pooled)
    h = labels[stages[-1][0]]
    assert h == field.gen()
    candidates = decode_representatives(field, modulus, inverse_direct, h)
    accepted = [(e, x) for e, x in candidates if 0 < e <= CAP]
    assert len(candidates) == 5 and len(accepted) == 1 and accepted[0][0] == CAP
    print(
        "Selected h",
        h,
        "representatives",
        len(candidates),
        "energies",
        [e for e, _ in candidates],
        "verified winner",
        accepted[0],
    )
    if args.audit:
        audit(field, labels, table)


if __name__ == "__main__":
    main()
