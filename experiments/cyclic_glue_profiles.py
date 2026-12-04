"""Exact cyclic-glue searches by one-child envelopes and by two angular coordinates."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from flint import fmpz, fmpz_mat
from folded_anchor_windows import energy, integer_rows, reduce_rows
from relative_carry_affine import affine_minimum


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def gaussian_int_div(value, divisor):
    re, im = value
    a, b = divisor
    norm = energy(divisor)
    return round(Fraction(re * a + im * b, norm)), round(
        Fraction(im * a - re * b, norm)
    )


def gaussian_remainder(value, divisor):
    a, b = divisor
    u, v = gaussian_int_div(value, divisor)
    return value[0] - u * a + v * b, value[1] - u * b - v * a


def gaussian_gcd(a, b):
    while b != (0, 0):
        a, b = b, gaussian_remainder(a, b)
    return a


def round_in_direction(t, direction):
    lower = t.numerator // t.denominator
    rem = t - lower
    return lower + int(rem > Fraction(1, 2) or (2 * rem == 1 and direction > 0))


def profile_nearest_points(period, nearest):
    """Find representatives of right-active lines with rational crossing queries."""
    queried = {}

    def at(t):
        if t not in queried:
            queried[t] = nearest(t)
        return queried[t]

    segments = [(at(Fraction(0)), at(Fraction(period)))]
    points = set()
    while segments:
        left, right = segments.pop()
        points.update((left, right))
        if left == right:
            continue
        crossing = Fraction(energy(right) - energy(left), 2 * (right[0] - left[0]))
        middle = at(crossing)
        if (
            energy(middle) - 2 * crossing * middle[0]
            < energy(left) - 2 * crossing * left[0]
        ):
            segments.extend(((left, middle), (middle, right)))
    return sorted(points), len(queried)


def native_replay():
    p, omega = 353, 283
    theta = omega**2 % p
    a, b = gaussian_gcd((p, 0), (-theta, 1))
    assert a * a + b * b == p and (a + b * theta) % p == 0

    def nearest(t):
        u = round_in_direction(t * a / p, a)
        v = round_in_direction(-t * b / p, -b)
        return a * u - b * v, b * u + a * v

    centers, queries = profile_nearest_points(p, nearest)
    right = gaussian_remainder((-pow(omega, -1, p) % p, 0), (a, b))
    basis = reduce_rows([[1, 0, *right], [0, 0, a, b], [0, 0, -b, a]], 0.99)
    best = (a, b, 0, 0)
    nodes = 0
    seen = set()
    for u, v in centers:
        key = u % p, v
        if key in seen:
            continue
        seen.add(key)
        offset = [0] * 4 if key == (0, 0) else [-u, -v, 0, 0]
        word, visited = affine_minimum(offset, basis)
        nodes += visited
        assert (
            word[0] + theta * word[1] + omega * (word[2] + theta * word[3])
        ) % p == 0
        if energy(word) < energy(best):
            best = tuple(word)
    # Independent all-label audit, outside target selection.
    priced = [p]
    for t in range(1, p):
        left_word = gaussian_remainder((t, 0), (a, b))
        right_word = gaussian_remainder((t * right[0], t * right[1]), (a, b))
        priced.append(energy(left_word) + energy(right_word))
    assert min(priced) == energy(best) == 19
    print(
        "native prime, input seed energy, envelope queries, pieces, affine prices, nodes, optimum",
        p,
        1 + energy(right),
        queries,
        len(centers),
        len(seen),
        nodes,
        energy(best),
    )


def acquire_angular_columns(values, p, bound):
    rows = list(product(range(-bound, bound + 1), repeat=2))
    probes = 0
    for i, j in combinations(range(len(values)), 2):
        for first, second in product(rows, repeat=2):
            det = first[0] * second[1] - first[1] * second[0]
            if det % p == 0:
                continue
            probes += 1
            inv = pow(det, -1, p)
            u = (values[i] * second[1] - first[1] * values[j]) * inv % p
            v = (first[0] * values[j] - values[i] * second[0]) * inv % p
            table = {(a * u + b * v) % p: (a, b) for a, b in rows}
            if all(x % p in table for x in values):
                return (u, v), [table[x % p] for x in values], probes
    raise AssertionError("rank-two angular fit failed")


def clip(vertices, normal, bound):
    if not vertices:
        return []
    output = []
    old = vertices[-1]
    previous = dot(normal, old) - bound
    for new in vertices:
        current = dot(normal, new) - bound
        if (previous > 0) != (current > 0):
            weight = previous / (previous - current)
            output.append(tuple(x + (y - x) * weight for x, y in zip(old, new)))
        if current <= 0:
            output.append(new)
        old, previous = new, current
    return output


def rounding_cells(rows):
    zero, one = Fraction(0), Fraction(1)
    cells = [((), [(zero, zero), (one, zero), (one, one), (zero, one)])]
    for row in rows:
        next_cells = []
        for prefix, polygon in cells:
            least, greatest = sum(min(x, 0) for x in row), sum(max(x, 0) for x in row)
            for digit in range(least, greatest + 1):
                part = clip(polygon, row, Fraction(2 * digit + 1, 2))
                part = clip(part, [-x for x in row], Fraction(1 - 2 * digit, 2))
                twice_area = sum(
                    part[i - 1][0] * y - x * part[i - 1][1]
                    for i, (x, y) in enumerate(part)
                )
                if twice_area > 0:
                    next_cells.append(((*prefix, digit), part))
        cells = next_cells
    return [key for key, _ in cells]


def gaussian_control_input(p):
    assert fmpz(p).is_prime() and p % 4 == 1
    lam = next(
        pow(i, (p - 1) // 4, p) for i in range(2, p) if pow(i, (p - 1) // 2, p) == p - 1
    )
    left = [1, -lam, 1 + lam, 1 - lam]
    # The right Gaussian lattice projects to the ideal of norm p.
    # Choose its unit orbit to map to a left phase near (1/3,1/3).
    a, b = gaussian_gcd((p, 0), (1, -lam))
    assert a * a + b * b == p and (b + lam * a) % p == 0
    u, v = round(Fraction(a + b, 3)), round(Fraction(a - b, 3))
    label = (u * a - v * b) % p
    multiplier = a * pow(label, -1, p) % p
    width = isqrt(p // 2) + 1
    g = [x % p for x in left] + [width * multiplier, width * (-lam * multiplier % p)]
    return g, width, label


def angular_replay(p):
    g, width, right_minimum_label = gaussian_control_input(p)
    left_dim, dim = 4, len(g)
    angles, rows, probes = acquire_angular_columns(g[:left_dim], p, 1)
    assert all((dot(row, angles) - entry) % p == 0 for row, entry in zip(rows, g))
    cells = rounding_cells(rows)
    nullspace, rank = fmpz_mat(rows).transpose().nullspace()
    annihilator = fmpz_mat(integer_rows(nullspace.transpose())[:rank])
    assert annihilator * fmpz_mat(rows) == fmpz_mat(rank, 2)
    pure_periods = [p] * left_dim + [width * p] * (dim - left_dim)
    pure = [[pure_periods[i] * int(i == j) for j in range(dim)] for i in range(dim)]
    basis = fmpz_mat(integer_rows(fmpz_mat([*pure, g]).hnf())[:dim])
    equations = fmpz_mat(
        [row + [0] * (dim - left_dim) for row in integer_rows(annihilator)]
    )
    physical_rows = basis * equations.transpose()
    hnf, transform = physical_rows.hnf(transform=True)
    assert hnf == transform * physical_rows and abs(transform.det()) == 1
    kernel = reduce_rows(integer_rows(transform * basis)[rank:], 0.99)
    assert len(kernel) == dim - rank
    classes = {}
    for c in cells:
        key = tuple(int(y) for y in (annihilator * fmpz_mat([c]).transpose()).entries())
        classes.setdefault(key, c)
    best = min(kernel, key=energy)
    zero_price = None
    nodes, calls = 0, 0
    dual_gram = (annihilator * annihilator.transpose()).inv()
    for key, c in classes.items():
        if any(key):
            k = fmpz_mat([key])
            real_minimum = (k * dual_gram * k.transpose())[0, 0] * p * p
            if real_minimum > energy(best):
                continue
        else:
            c = [0] * left_dim
        offset = [-p * t for t in c] + [0] * (dim - left_dim)
        word, visited = affine_minimum(offset, kernel)
        nodes += visited
        calls += 1
        if not any(key):
            zero_price = energy(word)
        if energy(word) < energy(best):
            best = word
    assert all(
        (x - best[0] * y) % period == 0 for x, y, period in zip(best, g, pure_periods)
    )
    # Independent optimum: only the four shortest right points can beat a pure
    # vector. Their unique nearest left partners are Gaussian rotations.
    centered = [(right_minimum_label * x + p // 2) % p - p // 2 for x in g[:left_dim]]
    expected = energy(centered) + width * width * p
    assert expected < p * p <= 2 * width * width * p
    assert zero_price is not None and zero_price > expected == energy(best)
    print(
        "modulus bits, angular pivot tests, cells, distinct flats, affine prices, nodes",
        p.bit_length(),
        probes,
        len(cells),
        len(classes),
        calls,
        nodes,
    )
    print("homogeneous minimum, verified affine minimum", zero_price, expected)


if __name__ == "__main__":
    native_replay()
    angular_replay(65537)
    angular_replay(2**255 - 19)
