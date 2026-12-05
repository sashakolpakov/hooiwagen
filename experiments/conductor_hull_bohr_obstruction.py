"""Certify false joins in independent centered conductor lane hulls."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod

from flint import fmpz_mat


def center(value, prime):
    return (value + prime // 2) % prime - prime // 2


def grade_words(size, grade):
    if not size:
        if not grade:
            yield ()
        return
    for digit in range(-isqrt(grade), isqrt(grade) + 1):
        for suffix in grade_words(size - 1, grade - digit * digit):
            yield (digit, *suffix)


def exact_hull(axes, multiplier, prime, grade, words):
    weights = [center(multiplier * axis, prime) for axis in axes]
    stride = gcd(*(2 * w for w in weights), *(w - weights[0] for w in weights))
    scores = [sum(x * w for x, w in zip(word, weights)) for word in words]
    extent = max(scores)
    assert extent == -min(scores)
    assert extent >= sum(sorted(map(abs, weights), reverse=True)[:grade])
    assert all(s % stride == 0 for s in scores)
    assert stride == gcd(*(s - scores[0] for s in scores))
    radius = extent // stride
    assert (4 * len(axes) * radius**2) ** len(axes) >= prime ** (2 * len(axes) - 2)
    frequency = multiplier * pow(stride, -1, prime) % prime
    return radius, min(frequency, prime - frequency)


def pick_bank(axes, prime, grade, words):
    size = len(axes)
    dual = [list(axes)] + [
        [prime * (i == j) for j in range(size)] for i in range(1, size)
    ]
    multiplier_pool = {
        int(row[0]) * axis % prime
        for row in fmpz_mat(dual).lll().tolist()
        for axis in axes
        if row[0] % prime
    }
    return sorted({exact_hull(axes, t, prime, grade, words) for t in multiplier_pool})


def coupled_cut(axes, root, prime, cap):
    """The exact GS certificate is independent of the lane-grade enumeration."""
    size = len(axes)
    a = list(axes) + [root * value % prime for value in axes]
    dimension = len(a)
    dual = [a] + [
        [prime * (i == j) for j in range(dimension)] for i in range(1, dimension)
    ]
    w = min(fmpz_mat(dual).lll().tolist(), key=lambda row: sum(x * x for x in row))
    norm_squared = sum(x * x for x in w)
    assert w[0] % prime and all(x % prime == w[0] * t % prime for x, t in zip(w, a))
    assert cap * norm_squared < prime * prime
    rows = []
    for _ in range(size):
        rows.append(w)
        w = [-w[size - 1], *w[: size - 1], -w[-1], *w[size:-1]]
    constraint = fmpz_mat(rows)
    assert constraint.rank() == size
    hermite, transform = constraint.transpose().hnf(transform=True)
    kernel = [v for h, v in zip(hermite.tolist(), transform.tolist()) if not any(h)]
    assert all(sum(x * t for x, t in zip(v, a)) % prime == 0 for v in kernel)
    reduced = fmpz_mat(kernel).lll()
    gram = (reduced * reduced.transpose()).tolist()
    determinant = 1
    squared_gs = []
    for j in range(1, size + 1):
        next_det = int(fmpz_mat([row[:j] for row in gram[:j]]).det())
        squared_gs.append(Fraction(next_det, determinant))
        determinant = next_det
    assert min(squared_gs) > cap
    print(
        f"Coupled rank cut {dimension}→{size}, min squared GS {min(squared_gs)} > cap {cap}"
    )
    if size == 8:
        norms = tuple(int(sum(x * x for x in rows[0][j : j + size])) for j in (0, size))
        grade_halfspaces(norms, prime, 4 * size, min(squared_gs))


def grade_halfspaces(norms, prime, cap, kernel_lower):
    profiles = [(a, b) for a in range(1, cap) for b in range(1, cap + 1 - a)]
    unweighted = {e for e in profiles if sum(e) * sum(norms) < prime**2}
    exact = set()
    for a, b in profiles:
        first, second = a * norms[0], b * norms[1]
        slack = prime**2 - first - second
        if slack > 0 and slack**2 > 4 * first * second:
            exact.add((a, b))

    halfspaces = []
    for profile in profiles:
        weights = [1 + isqrt(q // e) for q, e in zip(norms, profile)]
        threshold = Fraction(prime**2) / sum(
            Fraction(q, w) for q, w in zip(norms, weights)
        )
        halfspaces.append(
            {e for e in profiles if sum(x * w for x, w in zip(e, weights)) < threshold}
        )

    covered = set(unweighted)
    steps = []
    while covered != exact:
        next_cut = max(halfspaces, key=lambda region: len(region - covered)) - covered
        assert next_cut and next_cut <= exact
        steps.append(len(next_cut))
        covered.update(next_cut)
    assert len(profiles) == 496 and len(unweighted) == 55 and steps == [12, 6, 2]
    maximum = max(map(sum, covered))
    assert maximum == 17 and maximum < kernel_lower
    print(
        f"{len(profiles)} grade profiles, {len(unweighted)} unweighted exclusions, "
        f"{steps} more from three halfspaces, all covered by one kernel through {maximum}"
    )


def fixture(n, prime, root, size, grade):
    assert n % size == 0 and pow(root, n, prime) == prime - 1
    axes = tuple(pow(root, (n // size) * i, prime) for i in range(size))
    words = tuple(grade_words(size, grade))
    support = {sum(x * axis for x, axis in zip(word, axes)) % prime for word in words}
    true_pairs = support.intersection(-root * v % prime for v in support)
    assert not true_pairs
    bank = pick_bank(axes, prime, grade, words)
    right = pow(root, -1, prime)
    lo, hi = 0, prime
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**size <= prime:
            lo = mid
        else:
            hi = mid
    total_grade = 2 * grade
    cell_radius = lo // 3 - (1 + isqrt(total_grade - 1))
    assert cell_radius >= 0
    width = 1 + 2 * cell_radius
    print(
        f"n={n}, p={prime}, lane dimension={size}, grade={grade}, possible cell width={width}"
    )
    print(f"{len(words)} physical words in each lane, {len(true_pairs)} true pairs")
    for number in range(1, min(4, len(bank)) + 1):
        selected = bank[:number]
        comparison = selected + [(r, t * right % prime) for r, t in selected]
        buckets = prod((prime + r) // (r + 1) for r, _ in comparison)
        bound = (prime + buckets - 1) // buckets
        cover = (bound + width - 1) // width
        report = f"{number} gauges per lane, {bound} tentative joins certified, cover at least {cover}"
        if prime < 100_000:
            count = sum(
                all(abs(center(t * x, prime)) <= r for r, t in comparison)
                for x in range(prime)
            )
            assert count >= bound
            report += f", {count} tentative joins by enumeration"
        print(report)
    coupled_cut(axes, root, prime, total_grade)


def small_grade_gcd_controls():
    words = tuple(grade_words(4, 2))
    for weights in combinations(range(-4, 5), 4):
        scores = [sum(x * w for x, w in zip(word, weights)) for word in words]
        assert max(scores) == sum(sorted(map(abs, weights), reverse=True)[:2])
        assert gcd(*(s - scores[0] for s in scores)) == gcd(
            *(2 * w for w in weights), *(w - weights[0] for w in weights)
        )


def four_lane_control():
    p, root, lane_dim, lanes = 6394600193, 2277866849, 8, 16
    axes = tuple(pow(root, lanes * i, p) for i in range(lane_dim))
    words = tuple(grade_words(lane_dim, 2))
    r, _ = pick_bank(axes, p, 2, words)[0]
    buckets = ((p + r) // (r + 1)) ** 4
    tentative = (p**3 + buckets - 1) // buckets
    width = 5
    assert (3 * (1 + isqrt(8 - 1) + width // 2)) ** lane_dim <= p
    cover = (tentative + width * p**2 - 1) // (width * p**2)
    support = {sum(x * axis for x, axis in zip(word, axes)) % p for word in words}
    shadows = [{pow(root, j, p) * v % p for v in support} for j in range(4)]
    left = {(a + b) % p for a, b in product(*shadows[:2])}
    right = {(-a - b) % p for a, b in product(*shadows[2:])}
    assert not left.intersection(right)
    print(
        f"Four active lanes, tentative ≥{tentative:,}, cover ≥{cover:,}, 0 true joins"
    )


if __name__ == "__main__":
    small_grade_gcd_controls()
    fixture(64, 65537, 13987, 4, 2)
    fixture(128, 6394600193, 2277866849, 8, 4)
    four_lane_control()
