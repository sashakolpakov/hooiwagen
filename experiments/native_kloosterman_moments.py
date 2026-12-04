"""Price degree-two native box moments at a prescribed nonzero product.

Run with python-flint and PARI/GP on PATH.  The default exhaustively audits
the degree-eight lattice.  --large also computes a table over F_(3^32)
without enumerating that field or its native physical box.
"""

import argparse
from itertools import product
from subprocess import run

from flint import fmpz_mat, fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat


def native_setup(n, p, omega):
    assert pow(omega, n, p) == p - 1
    rows = [[p] + [0] * (n - 1)]
    rows.extend(
        [-pow(omega, i, p)] + [int(i == j) for j in range(1, n)] for i in range(1, n)
    )
    basis = [[int(x) for x in row] for row in fmpz_mat(rows).lll().tolist()]
    assert abs(fmpz_mat(basis).det()) == p
    assert all(
        sum(x * pow(omega, j, p) for j, x in enumerate(row)) % p == 0 for row in basis
    )
    ring = fmpz_mod_poly_ctx(3)
    factors = (ring.gen() ** n + 1).factor()[1]
    modulus = min((f for f, _ in factors), key=lambda f: tuple(map(int, f.coeffs())))
    field = fq_default_ctx(modulus=modulus, var="a")
    eta = field.gen()
    assert eta**n == field(-1) and modulus.degree() == n // 2
    powers = [eta**i for i in range(n // 2)]

    def evaluate(word, at):
        result = field(0)
        for coeff in reversed(word):
            result = result * at + coeff
        return result

    readings = [(evaluate(row, eta), evaluate(row, eta.inverse())) for row in basis]
    # Invert the trace pairing on the actual LLL coordinates.  The i-th
    # normal (a,b) reads z_i = Tr(a u + b v) in F_3 throughout the box.
    trace_matrix = [
        [int((value * power).trace()) for value in pair for power in powers]
        for pair in readings
    ]
    inverse = nmod_mat(trace_matrix, 3).inv()
    d = len(powers)
    normals = [
        tuple(field([int(inverse[start + j, i]) for j in range(d)]) for start in (0, d))
        for i in range(n)
    ]
    return field, modulus, basis, readings, normals


def gp_polynomial(coeffs, variable):
    terms = [f"{int(c)}*{variable}^{i}" for i, c in enumerate(coeffs) if c]
    return "(" + "+".join(terms or ["0"]) + ")"


def elliptic_sums(modulus, constants):
    """K(c) = # {y^2 = x^3 + x^2 - c, including infinity} - Q - 1."""
    distinct = sorted(set(constants), key=lambda c: tuple(map(int, c.to_list())))
    q = 3 ** modulus.degree()
    lines = ["a=ffgen(Mod(1,3)*" + gp_polynomial(modulus.coeffs(), "x") + ",'a);"]
    for c in distinct:
        assert not c.is_zero()
        coeff = gp_polynomial(c.to_list(), "a")
        lines.append(f"print(ellcard(ellinit([0,1,0,0,-{coeff}],a))-{q + 1});")
    process = run(
        ["gp", "-fq"],
        input="\n".join(lines) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    if process.stderr:
        raise ValueError(process.stderr)
    values = list(map(int, process.stdout.splitlines()))
    assert len(values) == len(distinct) and all(v * v <= 4 * q for v in values)
    return dict(zip(distinct, values, strict=True))


def normal_products(normals):
    # Opposite normals give equal sums.  A quadratic mixed mark uses only
    # the difference and the sum of its two coordinate normals.
    out = [a * b for a, b in normals]
    for i, (a, b) in enumerate(normals):
        for c, d in normals[:i]:
            out.extend(((a - c) * (b - d), (a + c) * (b + d)))
    return out


def priced_moments(h, q, normals, sums):
    assert not h.is_zero()

    def price(a, b):
        if a.is_zero() and b.is_zero():
            return q - 1
        if a.is_zero() or b.is_zero():
            return -1
        return sums[h * a * b]

    def thirds(value):
        assert value % 3 == 0
        return value // 3

    # z_i is the balanced representative, so its Fourier coefficients at
    # +1,-1 are opposite and purely imaginary.  Its mean on uv=h vanishes.
    count = q - 1
    first = [0] * len(normals)
    second = []
    for i, (a, b) in enumerate(normals):
        row = [
            thirds(2 * (price(a - c, b - d) - price(a + c, b + d)))
            for c, d in normals[:i]
        ]
        row.append(thirds(2 * (count - price(a, b))))
        second.extend(row)
    return [count, *first, *second]


def physical_moments(table, basis):
    n = len(basis)
    b = fmpz_mat(basis)
    first = fmpz_mat([table[1 : n + 1]]) * b
    entries = iter(table[n + 1 :])
    second = fmpz_mat(n, n)
    for i in range(n):
        for j in range(i + 1):
            second[i, j] = second[j, i] = next(entries)
    transformed = b.transpose() * second * b
    return [
        table[0],
        *map(int, first.tolist()[0]),
        *(int(transformed[i, j]) for i in range(n) for j in range(i + 1)),
    ]


def small_audit():
    n, p, omega = 8, 337, 191
    field, modulus, basis, _readings, normals = native_setup(n, p, omega)
    labels = [
        field(list(digits))
        for digits in product(range(3), repeat=n // 2)
        if any(digits)
    ]
    q = len(labels) + 1
    constants = [
        h * c for c in normal_products(normals) if not c.is_zero() for h in labels
    ]
    sums = elliptic_sums(modulus, constants)
    # Independent additive character counts check the elliptic sign and the
    # field identification for every c before comparing the physical moments.
    for c, value in sums.items():
        trace_zero = sum((u + c / u).trace() == 0 for u in labels)
        assert 2 * value == 3 * trace_zero - (q - 1)
    width = 1 + n + n * (n + 1) // 2
    literal = {h: [0] * width for h in labels}
    physical = {h: [0] * width for h in labels}
    eta = field.gen()
    reciprocal = eta.inverse()
    for z in product((-1, 0, 1), repeat=n):
        x = [sum(z[i] * basis[i][j] for i in range(n)) for j in range(n)]
        u = v = field(0)
        for coeff in reversed(x):
            u, v = u * eta + coeff, v * reciprocal + coeff
        h = u * v
        if h.is_zero():
            continue
        for digits, row in ((z, literal[h]), (x, physical[h])):
            marks = [
                1,
                *digits,
                *(digits[i] * digits[j] for i in range(n) for j in range(i + 1)),
            ]
            for k, value in enumerate(marks):
                row[k] += value
    for h in labels:
        table = priced_moments(h, q, normals, sums)
        assert table == literal[h]
        assert physical_moments(table, basis) == physical[h]
    diagonals = [n + 1 + i * (i + 1) // 2 + i for i in range(n)]
    energy = sum(physical[field(1)][j] for j in diagonals)
    print(
        f"n={n}, p={p}, omega={omega}, modulus={modulus}: "
        f"{q - 1} nonzero labels x {width} moments; {len(sums)} elliptic traces; "
        f"all {3**n} native box words audited; energy sum at h=1 is {energy}."
    )


def relative_trace_audit():
    """Independently count the Artin--Schreier hypersurfaces for F_81/F_9."""
    field, _, _, _, _ = native_setup(8, 337, 191)
    elements = [field(list(c)) for c in product(range(3), repeat=4)]
    subfield = [x for x in elements if x**9 == x]
    eta = field.gen()
    q, Q = len(subfield), len(elements)
    assert (q, Q) == (9, 81) and eta**9 != eta
    as_values = [y**3 - y for y in subfield]
    zero = field(0)
    checks = 0
    for betas in ([field(1)], [field(1), eta]):
        targets = list(product(subfield, repeat=len(betas)))
        bin_of = {
            h: tuple(beta * h + (beta * h) ** 9 for beta in betas) for h in elements
        }
        for a, b in ((field(1), eta), (zero, eta), (zero, zero)):
            literal = dict.fromkeys(targets, 0)
            for u, v in product(elements, repeat=2):
                trace = int((a * u + b * v).trace())
                literal[bin_of[u * v]] += 2 if trace == 0 else -1
            # literal stores twice the real part of each full character sum.
            c = a * b
            c_conj = c**9
            t_data = []
            for t in targets:
                w = sum((ti * beta for ti, beta in zip(t, betas, strict=True)), zero)
                w_conj = w**9
                t_data.append((t, w * w_conj, c * w_conj + c_conj * w))
            for s in targets:
                points = 0
                for t, denominator, numerator in t_data:
                    ts = sum((ti * si for ti, si in zip(t, s, strict=True)), zero)
                    points += sum(
                        (denominator * (value + ts) + numerator).is_zero()
                        for value in as_values
                    )
                # At t=0 the cleared equation in this quadratic extension
                # accepts every y. All other denominators are nonzero.
                points -= q
                total = 2 * Q**2 * int(a.is_zero() and b.is_zero())
                total += Q * (points - (len(targets) - 1))
                assert total == len(targets) * literal[s]
                checks += 1
    print(
        f"F_81/F_9: {checks} partial-product character sums checked "
        "by direct physical-field pairs and cleared hypersurfaces."
    )
    # Two real conjugate-paired Fourier terms yield two distinct lines
    # of possible reciprocal first factors.  Compare each full signed
    # marginal against literal completions, including negative prices.
    terms = ((field(1), field(1)), (field(1) + eta, eta))
    example = None
    for target in subfield:
        strata = {}
        for u in elements:
            if u.is_zero():
                continue
            y = u.inverse()
            active = tuple(i for i, (_, b) in enumerate(terms) if b * y in subfield)
            literal_sum = sum(
                2 if (a * u + b * v).trace() == 0 else -1
                for v in elements
                if u * v + (u * v) ** 9 == target
                for a, b in terms
            )
            price = 0
            for i in active:
                a, b = terms[i]
                phase = a / y + (a / y) ** 9 + target * b * y
                price += 2 if (phase + phase**3).is_zero() else -1
            assert (Q // q) * price == literal_sum
            strata.setdefault(active, []).append(literal_sum)
        assert sorted(map(len, strata.values())) == [8, 8, 64]
        if target == eta**2:
            prices = strata[(0,)]
            example = sum(prices), sum(value > 0 for value in prices), len(prices)
            assert min(prices) < 0
    assert example == (36, 4, 8)
    print(
        "F_81/F_9: 720 first-factor prices checked; at target eta^2 "
        "one exceptional line has signed total 36 and 4/8 positive factors."
    )


def large_audit():
    n, p, omega = 64, 67073, 1266
    field, modulus, basis, _, normals = native_setup(n, p, omega)
    # Choose a nonzero product for which the first diagonal's point count
    # also descends to F_3, giving an independent extension-trace check.
    index = next(i for i, (a, b) in enumerate(normals) if not (a * b).is_zero())
    a, b = normals[index]
    h = (a * b).inverse()
    d = modulus.degree()
    q = 3**d
    constants = [h * c for c in normal_products(normals) if not c.is_zero()]
    sums = elliptic_sums(modulus, constants)
    # K_1=-1 over F_3, hence the Frobenius trace equals 1 there.
    s0, s1 = 2, 1
    for _ in range(2, d + 1):
        s0, s1 = s1, s1 - 3 * s0
    assert sums[field(1)] == -s1
    moments = priced_moments(h, q, normals, sums)
    assert moments[0] == q - 1
    diagonal = moments[n + 1 + index * (index + 1) // 2 + index]
    assert diagonal == 2 * (q - 1 + s1) // 3
    physical = physical_moments(moments, basis)
    energy = sum(physical[n + 1 + i * (i + 1) // 2 + i] for i in range(n))
    print(
        f"n={n}, p={p}, omega={omega}, Q=3^{d}={q}: "
        f"{len(moments)} moments from {len(sums)} elliptic traces, "
        f"count={moments[0]}, squared z[{index}] sum={diagonal}, physical energy sum={energy}."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--large", action="store_true", help="also run the F_(3^32) example"
    )
    args = parser.parse_args()
    small_audit()
    relative_trace_audit()
    if args.large:
        large_audit()
