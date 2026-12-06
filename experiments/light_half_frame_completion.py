"""Exact replay of LIGHT_HALF_FRAME_COMPLETION.md. Requires python-flint."""

from fractions import Fraction
from math import gcd, isqrt

from flint import fmpz_mat

N, P, OMEGA = 8, 3217, 279
TRIAL = 3 * N // 2


def rotate(word):
    return (-word[-1],) + word[:-1]


def orbit(word):
    result = []
    for _ in word:
        result.append(word)
        result.append(tuple(-u for u in word))
        word = rotate(word)
    return result


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def norm(word):
    return dot(word, word)


def raw_population(alphabet_bound, cap):
    counts = [1] + [0] * cap
    for _ in range(N):
        updated = [0] * (cap + 1)
        for j, number in enumerate(counts):
            for z in range(-alphabet_bound, alphabet_bound + 1):
                if j + z * z <= cap:
                    updated[j + z * z] += number
        counts = updated
    return sum(counts)


def light_catalog(budget, alphabet_bound):
    counters = [0, 0]
    classes = []

    def visit(prefix, available):
        counters[0] += 1
        if len(prefix) == N // 2:
            counters[1] += 1
            if prefix == min(orbit(prefix)):
                classes.append((norm(prefix), prefix))
            return
        bound = min(isqrt(available), alphabet_bound)
        for digit in range(-bound, bound + 1):
            visit(prefix + (digit,), available - digit * digit)

    visit((), budget)
    return sorted(classes), counters


def reduced_even_kernel(char, index):
    pivot = pow(char[0], -1, index)
    rows = [[index] + [0] * (N // 2 - 1)]
    for j in range(1, N // 2):
        row = [0] * (N // 2)
        row[j] = 1
        row[0] = (-pivot * char[2 * j]) % index
        rows.append(row)
    basis = fmpz_mat(rows).lll(gram="exact")
    assert abs(basis.det()) == index
    reduced = [[int(t) for t in row] for row in basis.tolist()]
    orthogonal, squares = [], []
    for row in reduced:
        u = list(map(Fraction, row))
        for g, sq in zip(orthogonal, squares):
            t = dot(u, g) / sq
            u = [a - t * b for a, b in zip(u, g)]
        orthogonal.append(u)
        squares.append(norm(u))
    return pivot, reduced, orthogonal, squares


def run(name, numerator, denominator, upper, expected):
    rows = []
    v = numerator
    for _ in range(N):
        rows.append(list(v))
        v = rotate(v)
    frame = fmpz_mat(rows)
    eye = fmpz_mat([[int(i == j) for j in range(N)] for i in range(N)])
    surplus = upper.numerator * denominator**2 * eye - upper.denominator * (
        frame.transpose() * frame
    )
    if surplus != fmpz_mat(N, N):
        for k in range(1, N + 1):
            assert fmpz_mat([row[:k] for row in surplus.tolist()[:k]]).det() > 0

    # Physical rows are a basis of the original kernel, since their index is p.
    physical_rows = [[P] + [0] * (N - 1)]
    for j in range(1, N):
        row = [-pow(OMEGA, j, P)] + [0] * (N - 1)
        row[j] = 1
        physical_rows.append(row)
    image = (fmpz_mat(physical_rows) * frame.transpose()) / denominator
    index = abs(int(image.det()))
    inverse_hnf = image.hnf().inv()
    char = [int(index * inverse_hnf[j, N - 1]) % index for j in range(N)]
    assert char[-1] == 1 and gcd(char[0], index) == 1
    assert all(dot(char, row) % index == 0 for row in image.tolist())
    physical_inverse = denominator * frame.transpose().inv()

    pivot, basis, orthogonal, squares = reduced_even_kernel(char, index)
    bound = int(upper * TRIAL)
    assert min(squares) > 4 * bound
    alphabet_bound = isqrt(TRIAL * norm(numerator) // denominator**2)
    population = raw_population(alphabet_bound, bound)

    # One sorted catalog prices both the strict trial and the lower certificate.
    strict, lower = TRIAL - 1, TRIAL - 2
    strict_raw, lower_raw = int(upper * strict), int(upper * lower)
    classes, counts = light_catalog(strict_raw // 2, alphabet_bound)
    winners = []
    physical_candidates = 0
    lower_classes = 0
    for probe, (grade, b) in enumerate(classes, 1):
        lower_classes += int(grade <= lower_raw // 2)
        a = [(-pivot * dot(char[1::2], b)) % index] + [0] * (N // 2 - 1)
        for i in reversed(range(N // 2)):
            step = round(dot(a, orthogonal[i]) / squares[i])
            a = [u - step * v for u, v in zip(a, basis[i])]
        y = tuple(t for pair in zip(a, b) for t in pair)
        if not any(y) or norm(y) > strict_raw or max(map(abs, y)) > alphabet_bound:
            continue
        physical_candidates += 1
        lifted = (fmpz_mat([list(y)]) * physical_inverse).tolist()[0]
        assert all(t.denominator == 1 for t in lifted)
        x = tuple(map(int, lifted))
        assert sum(t * pow(OMEGA, i, P) for i, t in enumerate(x)) % P == 0
        assert norm(x) > lower
        if norm(x) <= strict:
            winners.append((probe, b, y, x))

    distinct = {word for _, _, _, x in winners for word in orbit(x)}
    first, half, raw, physical = winners[0]
    assert (
        index,
        population,
        first,
        lower_classes,
        len(classes),
        len(distinct),
    ) == expected
    print(
        f"{name}: index {index}, digit bound {alphabet_bound}, raw cap {bound}, raw words {population}"
    )
    print("  squared GS:", ", ".join(map(str, squares)))
    print(
        f"  first hit at {first}, odd {half}, raw {raw}, physical {physical}, cost {norm(physical)}"
    )
    print(
        f"  catalog through {strict}: {counts[0]} catalog prefixes, {counts[1]} literal halves, {len(classes)} classes"
    )
    print(f"  through {lower}: {lower_classes} classes, no hits")
    print(
        f"  through {strict}: {physical_candidates} nonzero raw completions, {len(winners)} winning classes, {len(distinct)} minima"
    )
    return distinct


def main():
    assert pow(OMEGA, N, P) == P - 1
    incumbent = (-2, 1, -1, -2, -1, 1, 0, 0)
    assert (
        norm(incumbent) == TRIAL
        and sum(t * pow(OMEGA, i, P) for i, t in enumerate(incumbent)) % P == 0
    )
    # Identity is selected directly from the physical coordinate presentation.
    identity = run(
        "identity", (1,) + (0,) * (N - 1), 1, Fraction(1), (3217, 101041, 5, 18, 18, 16)
    )
    # The second frame is explicitly specified by one multiplier and signed lifts.
    lifts = (1, 0, 1, 1, 1, -1, -1, 1)
    centered = tuple((131 * pow(OMEGA, i, P) + P // 2) % P - P // 2 for i in range(N))
    numerator = tuple(c + P * l for c, l in zip(centered, lifts))
    walked = run(
        "signed reading",
        numerator,
        P,
        Fraction(382235, 65536),
        (1946114, 94979777, 8, 527, 634, 16),
    )
    assert walked == identity


if __name__ == "__main__":
    main()
