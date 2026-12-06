"""Local Hermitian factor and origin lifting on twelve constructed native records."""

from itertools import product

from flint import fmpq_poly, fmpz_mat, nmod_mat
from isometric_intersection_fold import line_basis, native_basis, shortest
from rational_control_line_cuts import (
    audit,
    basis,
    energy,
    evaluate,
    orthogonal_data,
    wedge,
)


def linear_solve(matrix, target, modulus):
    """Solve a rectangular system with full column rank modulo five."""
    rows = [[c % modulus for c in (*r, b)] for r, b in zip(matrix, target)]
    cols = len(matrix[0])
    for col in range(cols):
        pivot = next((j for j in range(col, len(rows)) if rows[j][col] % 5), None)
        if pivot is None:
            return None
        rows[col], rows[pivot] = rows[pivot], rows[col]
        scale = pow(rows[col][col], -1, modulus)
        rows[col] = [x * scale % modulus for x in rows[col]]
        for j, row in enumerate(rows):
            if j != col:
                rows[j] = [(a - row[col] * b) % modulus for a, b in zip(row, rows[col])]
    if any(row[-1] for row in rows[cols:]):
        return None
    return [row[-1] for row in rows[:cols]]


class Local:
    """Z/q[Y]/(Y²-i), with i chosen compatibly throughout the calculation."""

    def __init__(self, q, i):
        self.q, self.i = q, i % q

    def add(self, a, b):
        return (a[0] + b[0]) % self.q, (a[1] + b[1]) % self.q

    def mul(self, a, b):
        return (
            (a[0] * b[0] + self.i * a[1] * b[1]) % self.q,
            (a[0] * b[1] + a[1] * b[0]) % self.q,
        )

    def read(self, word):
        def value(coeffs):
            a = (0, 0)
            for c in reversed(coeffs):
                a = self.add((c, 0), self.mul(a, (0, 1)))
            return a

        return value(word[::2]), value(word[1::2])

    def features(self, v, degree):
        a, b = v
        terms = []
        for j in range(degree + 1):
            x = (1, 0)
            for h in range(degree):
                x = self.mul(x, a if h < j else b)
            terms.append(x)
        products = [[self.mul(x, (y[0], -y[1])) for y in terms] for x in terms]
        result = [products[j][j][0] for j in range(degree + 1)]
        for j in range(degree + 1):
            for k in range(j + 1, degree + 1):
                x, y = products[j][k]
                result.extend((2 * x % self.q, 2 * self.i * y % self.q))
        return result

    def multiply_forms(self, h, k):
        def matrix(v):
            return [[(v[0], 0), (v[2], v[3])], [(v[2], -v[3]), (v[1], 0)]]

        a, b = matrix(h), matrix(k)
        result = [[(0, 0) for _ in range(3)] for _ in range(3)]
        for x, y, z, w in product(range(2), repeat=4):
            c = self.mul(a[x][y], b[z][w])
            result[x + z][y + w] = self.add(result[x + z][y + w], c)
        coeffs = [result[j][j][0] for j in range(3)]
        for j in range(3):
            for column in range(j + 1, 3):
                coeffs.extend(result[j][column])
        return coeffs


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def native_records(precision):
    x = fmpq_poly([0, 1])
    out = []
    for branch, center in enumerate((2 - x, (2 - x) * (1 + x + x * x))):
        for k, multiplier in enumerate([1 + j * x for j in range(5)] + [x]):
            perturb = (
                257
                * precision
                * (
                    x ** ((2 * k + 1 + branch) % 8)
                    + (k + 1) * x ** ((3 * k + 2 + branch) % 8)
                )
            )
            p = (center * multiplier + perturb) % (x**8 + 1)
            out.append(tuple(int(p[j]) for j in range(8)))
    assert all(not evaluate(w, 2, 257) for w in out)
    return out


def learn(rows, ring):
    for fixed in range(9):
        columns = [j for j in range(9) if j != fixed]
        sol = linear_solve(
            [[r[j] for j in columns] for r in rows], [-r[fixed] for r in rows], ring.q
        )
        if sol is not None:
            sol.insert(fixed, 1)
            assert all(dot(r, sol) % ring.q == 0 for r in rows)
            return sol
    raise AssertionError("No normalized quadratic equation")


def factors(known, ring):
    unit = [[int(j == k) for j in range(4)] for k in range(4)]

    def columns(*cols):
        return list(zip(*cols))

    small = Local(5, ring.i)
    found = []
    attempts = 0
    for fixed in range(4):
        for tail in product(range(5), repeat=3 - fixed):
            h = [0] * fixed + [1, *tail]
            attempts += 1
            a = columns(*(small.multiply_forms(h, v) for v in unit))
            k = linear_solve(a, known, 5)
            if k is None:
                continue
            # Lift simple H with one coefficient staying 1; K carries overall scale.
            power = 5
            while power < ring.q:
                remaining = [
                    (x - y) % (5 * power)
                    for x, y in zip(known, ring.multiply_forms(h, k))
                ]
                assert all(v % power == 0 for v in remaining)
                updates = [j for j in range(4) if j != fixed]
                a = columns(
                    *(small.multiply_forms(unit[j], k) for j in updates),
                    *(small.multiply_forms(h, v) for v in unit),
                )
                delta = linear_solve(a, [v // power for v in remaining], 5)
                assert delta is not None
                for j, v in zip(updates, delta[:3]):
                    h[j] += power * v
                k = [v + power * j for v, j in zip(k, delta[3:])]
                power *= 5
            assert ring.multiply_forms(h, k) == known
            found.append(h)
    assert attempts == 156 and len(found) == 2
    return found


def lift_origins(form, full):
    def point(z, other):
        return ((1, 0), z) if other else (z, (1, 0))

    def matches(v, ring):
        a, b = v
        rv = ring.mul((0, 1), b), a
        return all(dot(form, ring.features(h, 1)) % ring.q == 0 for h in (v, rv))

    starts = [(v, False) for v in product(range(5), repeat=2)] + [((0, 0), True)]
    small = Local(5, full.i)
    accepted = [(v, mode) for v, mode in starts if matches(point(v, mode), small)]
    assert len(accepted) == 2
    power = 5
    while power < full.q:
        ring = Local(5 * power, full.i)
        after = []
        for (a, b), mode in accepted:
            choices = [
                (a + power * u, b + power * v) for u, v in product(range(5), repeat=2)
            ]
            good = [z for z in choices if matches(point(z, mode), ring)]
            assert len(good) == 1
            after.append((good[0], mode))
        accepted = after
        power *= 5
    return [point(z, mode) for z, mode in accepted]


def price(v, ring, cap):
    modulus = ring.q

    def read(w):
        a, b = ring.read(w)
        z, u = ring.mul(a, v[1]), ring.mul(b, v[0])
        return ((z[0] - u[0]) % modulus, (z[1] - u[1]) % modulus)

    rows = []
    for j in range(8):
        e = tuple(int(j == k) for k in range(8))
        rows.append((pow(2, j, 257), *read(e)))
    rows.extend(((-257, 0, 0), (0, -modulus, 0), (0, 0, -modulus)))
    hnf, transform = fmpz_mat(rows).hnf(transform=True)
    lattice = [r[:8] for z, r in zip(basis(hnf), basis(transform)) if not any(z)]
    lll = basis(fmpz_mat(lattice).lll(delta=0.99, eta=0.51, gram="exact"))
    lengths, _ = orthogonal_data(lll)
    last = max((j for j, v in enumerate(lengths) if v <= cap), default=-1)
    if last < 0:
        return 0, None
    # An affordable vector has all its later Gram--Schmidt coefficients zero.
    plane = lll[: last + 1]
    assert all(not any(wedge(plane[0], row)) for row in plane)
    w = shortest(plane)
    assert not evaluate(w, 2, 257) and read(w) == (0, 0)
    return len(plane), w if energy(w) <= cap else None


def run():
    precision = 125
    # This chosen embedding of i reduces to 2 modulo 5.
    i = next(j for j in range(2, precision, 5) if (j * j + 1) % precision == 0)
    ring = Local(precision, i)
    source = native_records(precision)
    rows = [ring.features(ring.read(w), 2) for w in source]
    ranks = [
        nmod_mat([ring.features(ring.read(w), d) for w in source], 5).rank()
        for d in (1, 2)
    ]
    assert ranks == [4, 8]
    # Independent split-prime rank lower bound in characteristic zero.
    z, prime = 16, 65537
    assert pow(z, 4, prime) == prime - 1
    splitring = Local(prime, z * z)
    global_rank = nmod_mat(
        [splitring.features(splitring.read(w), 2) for w in source], prime
    ).rank()
    assert global_rank == 9
    g = learn(rows, ring)
    hs = factors(g, ring)
    sources = [energy(shortest(line_basis(w, 257, 2))) for w in source]
    cap = min(map(energy, basis(fmpz_mat(native_basis(8, 257, 2)).lll())))
    answers = [price(v, ring, cap) for h in hs for v in lift_origins(h, ring)]
    witnesses = [w for _, w in answers if w is not None]
    truth = audit(8, 257, 2, cap)
    assert witnesses and all(w in truth for w in witnesses)
    print(
        f"source records={len(source)} local ranks={ranks} global quadratic rank={global_rank}"
    )
    print(f"modulus={precision} i={i} factor trials=156 lifted factors={hs}")
    print(f"input cap={cap} source line minimum={min(sources)} child results={answers}")
    print(f"ground shell size={len(truth)}")


if __name__ == "__main__":
    run()
