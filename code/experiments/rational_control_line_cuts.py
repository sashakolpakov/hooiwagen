"""Check full-ring parameter pricing on two eight-dimensional native inputs."""

from fractions import Fraction
from math import isqrt

from flint import fmpz, fmpz_mat


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def energy(x):
    return dot(x, x)


def evaluate(x, omega, p):
    return sum(value * pow(omega, j, p) for j, value in enumerate(x)) % p


def shift(x, k):
    out = [0] * len(x)
    for j, value in enumerate(x):
        laps, target = divmod(j + k, len(x))
        out[target] = (-1) ** laps * value
    return tuple(out)


def times(a, b):
    m = len(a)
    out = [0] * m
    for j, coefficient in enumerate(a):
        for k, value in enumerate(b):
            laps, pos = divmod(j + k, m)
            out[pos] += (-1) ** laps * coefficient * value
    return tuple(out)


def wedge(x, y):
    left = times(x[::2], y[1::2])
    right = times(x[1::2], y[::2])
    return tuple(a - b for a, b in zip(left, right))


def basis(rows):
    return [tuple(map(int, row)) for row in rows.tolist()]


def standard(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def primes_above(bound):
    candidate = bound + 1
    while True:
        if fmpz(candidate).is_prime():
            yield candidate
        candidate += 1


def joint_lattice(arm, p, omega, ell):
    n = len(arm)
    m = n // 2
    graph = [(pow(omega, j, p), *wedge(arm, e)) for j, e in enumerate(standard(n))]
    mods = [p] + [ell] * m
    graph += [
        tuple(-mod if i == j else 0 for j in range(len(mods)))
        for i, mod in enumerate(mods)
    ]
    hnf, change = fmpz_mat(graph).hnf(transform=True)
    kernel = [r[:n] for r, h in zip(basis(change), basis(hnf)) if not any(h)]
    matrix = fmpz_mat(kernel)
    assert matrix.nrows() == n and abs(matrix.det()) == p * ell**m
    return basis(matrix.lll(delta=0.75, eta=0.51, gram="exact"))


def orthogonal_data(rows):
    orth, diagonal, mu = [], [], []
    for row in rows:
        v = list(row)
        coords = []
        for prev, sq in zip(orth, diagonal):
            coeff = Fraction(dot(row, prev), sq)
            v = [x - coeff * y for x, y in zip(v, prev)]
            coords.append(coeff)
        orth.append(v)
        diagonal.append(dot(v, v))
        mu.append(coords)
    return diagonal, mu


def exact_prefix_price(rows, cap):
    diagonal, mu = orthogonal_data(rows)
    keep = 1 + max((j for j, sq in enumerate(diagonal) if sq <= cap), default=-1)
    # An integer combination using a later last row costs at least its squared GS length.
    assert keep <= len(rows) // 2
    assert all(not any(wedge(rows[0], row)) for row in rows[:keep])
    answers, digits = set(), [0] * keep

    def visit(k, rem):
        if k < 0:
            if any(digits):
                word = tuple(
                    sum(a * rows[i][j] for i, a in enumerate(digits))
                    for j in range(len(rows))
                )
                assert energy(word) <= cap
                answers.add(word)
            return
        center = sum((digits[i] * mu[i][k] for i in range(k + 1, keep)), Fraction(0))
        sq = Fraction(rem * center.denominator**2, diagonal[k])
        lim = isqrt(sq.numerator // sq.denominator)
        lo = -((lim + center.numerator) // center.denominator)
        hi = (lim - center.numerator) // center.denominator
        for val in range(lo, hi + 1):
            digits[k] = val
            visit(k - 1, rem - diagonal[k] * (val + center) ** 2)

    visit(keep - 1, cap)
    return keep, answers


def rational_parameter(word, first, second):
    left = wedge(word, first)
    right = wedge(second, word)
    pivot = next((i for i, c in enumerate(right) if c), None)
    if pivot is None:
        return "infinity" if not any(wedge(word, second)) else None
    ratio = Fraction(left[pivot], right[pivot])
    return ratio if all(a == ratio * b for a, b in zip(left, right)) else None


def audit(n, p, omega, cap):
    bound = isqrt(cap)
    accepted = set()

    def extend(prefix, remaining):
        if len(prefix) == n:
            if any(prefix) and evaluate(prefix, omega, p) == 0:
                accepted.add(tuple(prefix))
            return
        for z in range(-min(bound, isqrt(remaining)), min(bound, isqrt(remaining)) + 1):
            extend([*prefix, z], remaining - z * z)

    extend([], cap)
    return accepted


def run(p, omega, shifts, orthogonal=False):
    n = 8
    m = n // 2
    native = [list(v) for v in standard(n)]
    inv = pow(pow(omega, n - 1, p), -1, p)
    for i in range(n - 1):
        native[i][-1] = -pow(omega, i, p) * inv % p
    native[-1][-1] = p
    rows = basis(fmpz_mat(native).lll(delta=0.75, eta=0.51, gram="exact"))
    cap = min(map(energy, rows))
    anchor = next(row for row in rows if energy(row) > cap)
    written_shift = 2**200 + 123
    verified, exact_words, finite_parameters = set(), set(), set()
    perturbed_exact = set()
    priced = retained = 0
    for k in shifts:
        if orthogonal:
            origin = tuple(x if j % 2 == 0 else 0 for j, x in enumerate(anchor))
            second = shift(tuple(x if j % 2 else 0 for j, x in enumerate(anchor)), k)
        else:
            origin, second = anchor, shift(anchor, k)
        first = tuple(a - written_shift * b for a, b in zip(origin, second))
        det = wedge(first, second)
        mult = fmpz_mat([shift(det, j) for j in range(m)])
        norm = abs(int(mult.det()))
        assert norm
        ell = next(q for q in primes_above(8 * cap) if (norm * p) % q)
        other_first = tuple(a + ell * yb for a, yb in zip(first, shift(second, 2)))
        assert all((a - b) % ell == 0 for a, b in zip(first, other_first))
        for r in [*range(ell), None]:
            arm = (
                second
                if r is None
                else tuple((a + r * b) % ell for a, b in zip(first, second))
            )
            keep, outputs = exact_prefix_price(joint_lattice(arm, p, omega, ell), cap)
            priced += 1
            retained += int(bool(keep))
            for word in outputs:
                assert evaluate(word, omega, p) == 0
                verified.add(word)
                if rational_parameter(word, other_first, second) is not None:
                    perturbed_exact.add(word)
                value = rational_parameter(word, first, second)
                if value is not None:
                    exact_words.add(word)
                    if value != "infinity":
                        finite_parameters.add(value)
    actual = audit(n, p, omega, cap)
    assert verified <= actual and exact_words <= verified
    mu = min(map(energy, actual))
    assert min(map(energy, exact_words)) == mu
    print(
        f"p={p} cap={cap} anchor={energy(anchor)} shifts={shifts} labels={priced} nonempty prefixes={retained}"
    )
    print(
        f"through cap: local {len(verified)}, exact {len(exact_words)}, all native {len(actual)}"
    )
    print(f"perturbed family with identical local labels: exact {len(perturbed_exact)}")
    assert not perturbed_exact
    print(
        f"mu={mu}; exact rational offsets from 2^200+123: {sorted(x - written_shift for x in finite_parameters)}"
    )
    return mu, len(verified), len(exact_words), len(actual)


if __name__ == "__main__":
    assert run(97, 8, (1,)) == (4, 8, 8, 16)
    print("Orthogonal axes of an actual moving Cayley pencil")
    assert run(113, 40, (0,), orthogonal=True) == (5, 8, 8, 32)
    assert run(337, 191, (1, 3, 5, 7)) == (6, 16, 16, 16)
