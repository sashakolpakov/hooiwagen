"""Compare relative product-trace strata with literal GR(3^t,2) Fourier sums."""

from collections import Counter
from itertools import product

from unramified_kloosterman import elements, inverse, mul, ord3, reduce_terms

# Independent residue classes over F3. The first row alone gives a proper
# projection, while the two rows together determine uv.
BETAS = ((1, 1), (1, 2))


def literal_bins(t, a, b):
    """Tabulate both trace coordinates and the physical phase over all u,v."""
    modulus = 3**t
    ring = list(elements(2, modulus))
    counts = [[[0] * modulus for _ in range(modulus)] for _ in range(modulus)]
    right_rows = [(x, y, 2 * (b[0] * x - b[1] * y)) for x, y in ring]
    for ur, ui in ring:
        phase_left = 2 * (a[0] * ur - a[1] * ui)
        for vr, vi, phase_right in right_rows:
            real = ur * vr - ui * vi
            imag = ur * vi + ui * vr
            s1 = 2 * (real - imag) % modulus
            s2 = 2 * (real - 2 * imag) % modulus
            counts[s1][s2][(phase_left + phase_right) % modulus] += 1
    return counts


def primitive_rows(t, a, b, betas):
    """Precompute the part of each stratum independent of the target values."""
    rows = []
    for j in range(min(ord3(a, t), ord3(b, t), t - 1) + 1):
        power = 3**j
        small_modulus = 3 ** (t - j)
        ab = mul(
            tuple(x // power for x in a), tuple(x // power for x in b), small_modulus
        )
        for coords in product(range(small_modulus), repeat=len(betas)):
            if all(x % 3 == 0 for x in coords):
                continue
            cr, ci = (
                sum(v * beta[i] for v, beta in zip(coords, betas)) for i in range(2)
            )
            norm = cr * cr + ci * ci
            jtrace = 2 * (ab[0] * cr + ab[1] * ci)
            relative_trace = jtrace * pow(norm, -1, small_modulus) % small_modulus
            c_inverse = inverse((cr, ci), small_modulus)
            assert (
                relative_trace
                == 2 * mul(ab, c_inverse, small_modulus)[0] % small_modulus
            )
            rows.append(
                (tuple(x * power for x in coords), power * relative_trace, 9 ** (t + j))
            )
    return rows


def stratum_sum(t, a, b, target, rows):
    modulus = 3**t
    terms = Counter()
    if ord3(a, t) == ord3(b, t) == t:
        terms[0] = modulus**4
    for coords, trace, multiplicity in rows:
        exponent = -trace - sum(x * s for x, s in zip(coords, target))
        terms[exponent % modulus] += multiplicity
    # Orthogonality divides a cyclotomic integer. Its unreduced vector of
    # powers of the primitive root need not be divisible coefficientwise.
    reduced = reduce_terms(terms, t)
    denominator = modulus ** len(target)
    assert all(v % denominator == 0 for v in reduced)
    return tuple(v // denominator for v in reduced)


def check_precision(t):
    modulus = 3**t
    frequencies = [
        ((0, 0), (0, 0)),
        ((1, 2), (2, 1)),
        ((0, 0), (1, 3)),
        ((3, 6), (6, 3)),
        ((3, 0), (9, 0)),
    ]
    if t == 3:
        frequencies.append(((9, 0), (0, 9)))
    comparisons = 0
    for a, b in frequencies:
        literal = literal_bins(t, a, b)
        if a == b == (0, 0):
            zero_count = literal[0][0][0]
            assert zero_count == 9**t + t * 8 * 9 ** (t - 1)
        for ell in (1, 2):
            rows = primitive_rows(t, a, b, BETAS[:ell])
            for target in product(range(modulus), repeat=ell):
                block = literal[target[0]]
                raw = block[target[1]] if ell == 2 else map(sum, zip(*block))
                expected = reduce_terms(dict(enumerate(raw)), t)
                got = stratum_sum(t, a, b, target, rows)
                assert got == expected, (t, a, b, target, got, expected)
                comparisons += 1
    print(
        f"precision {t}: {comparisons} exact bin comparisons, "
        f"{modulus**4} literal word pairs per frequency, {zero_count} pairs at uv=0"
    )


if __name__ == "__main__":
    for precision in (2, 3):
        check_precision(precision)
