"""Exact child-shell joins for two rank-two conductor examples."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


def rotate(word):
    return (-word[-1], *word[:-1])


def mask(word):
    return sum((v % 2) << j for j, v in enumerate(word))


def binary_product(a, b, m):
    """Multiply in F_2[Y]/(Y^m+1), encoded by m coefficient bits."""
    modulus = (1 << m) - 1
    result = 0
    while b:
        if b & 1:
            result ^= a
        a = ((a << 1) & modulus) | (a >> (m - 1))
        b >>= 1
    return result


def trace_partner(residue, shear, m):
    u, v = residue
    eta_inverse = 1 << (m - 1)
    return (
        binary_product(shear, u, m) ^ binary_product(eta_inverse, v, m),
        u ^ binary_product(shear, v, m),
    )


def derivative(word, sign):
    return tuple(x + sign * y for x, y in zip(word, rotate(word)))


def integral_preimage(image, sign):
    """Solve (1 + sign*Y)x=image, including the signed wrap at the first site."""
    assert len(image) % 2 == 0
    offset = 0
    for y in image[1:]:
        offset = y - sign * offset
    twice_first = image[0] + sign * offset
    if twice_first % 2:
        return None
    word = [twice_first // 2]
    for y in image[1:]:
        word.append(y - sign * word[-1])
    return tuple(word)


def derivative_ball(m):
    """Every integral vector of squared norm at most four."""
    for weight in range(5):
        for sites in combinations(range(m), weight):
            for signs in product((-1, 1), repeat=weight):
                word = [0] * m
                for j, s in zip(sites, signs):
                    word[j] = s
                yield weight, tuple(word)
    for j, s in product(range(m), (-2, 2)):
        word = [0] * m
        word[j] = s
        yield 4, tuple(word)


def scalar_cloud(m, sign, scale, cap):
    assert cap < 5 * scale
    records = []
    for square, image in derivative_ball(m):
        preimage = integral_preimage(image, sign)
        if preimage is None:
            continue
        cost = scale * square + sum(x * x for x in preimage)
        if cost <= cap:
            assert derivative(preimage, sign) == image
            records.append((cost, mask(preimage)))
    return sorted(records)


def pair_search(m, signs, shear, cap):
    """Exhaust all local physical words through cap before joining their residues."""
    scale = m * m
    for j in range(m):
        for u, v in ((1 << j, 0), (0, 1 << j)):
            once = trace_partner((u, v), shear, m)
            twice = trace_partner(once, shear, m)
            assert twice == tuple(binary_product(x, 1 << (m - 1), m) for x in (u, v))
    first, second = [scalar_cloud(m, sign, scale, cap) for sign in signs]
    costs = {}
    grades = defaultdict(set)
    pure_cost = cap + 1
    for a, u in first:
        for b, v in second:
            cost = a + b
            if cost > cap:
                break
            if cost == 0:
                continue
            residue = (u, v)
            grades[cost].add(residue)
            if residue == (0, 0):
                pure_cost = min(pure_cost, cost)
            elif residue not in costs or cost < costs[residue]:
                costs[residue] = cost
    best = pure_cost
    winning_grades = set()
    for residue, cost in costs.items():
        target = trace_partner(residue, shear, m)
        if target not in costs:
            continue
        total = cost + costs[target]
        if total < best:
            best = total
            winning_grades.clear()
        if total == best:
            winning_grades.update((cost, costs[target]))
    assert best <= cap
    return best, winning_grades, grades


def delayed_grades(m, h, signs):
    assert 2 <= h <= m // 2 and h & (h - 1) == 0
    scale = m * m
    shear = 1
    for _ in range(m - h + 1):
        shear = binary_product(shear, 0b11, m)
    assert binary_product(shear, shear, m) == 0
    grade = 2 * scale + h
    best, winning, grades = pair_search(m, signs, shear, 2 * grade)
    assert best == 2 * grade and winning == {grade}
    local_grades = sorted(g for g in grades if g <= grade)
    assert local_grades == list(range(2 * scale + 1, grade + 1))
    for length in range(1, h + 1):
        interval = (1 << length) - 1
        annihilated = binary_product(shear, interval, m) == 0
        assert annihilated == (length == h)
    name = "combined" if signs == (-1, 1) else "delayed"
    bound = ""
    if name == "combined":
        # The shear changes only the diagonal entries of the prescribed map.
        assert trace_partner((1, 0), shear, m)[1] == 1
        assert trace_partner((0, 1), shear, m)[0] == 1 << (m - 1)
        bound = f" normalized_frobenius_squared_at_least={frobenius_bound(m)}"
    print(
        f"{name} m={m} h={h} child_grades={[4 * g for g in local_grades]} "
        f"first_winning_child_grade={4 * grade} parent_min={best}{bound}"
    )


def frobenius_bound(m):
    unit = (1, *([0] * (m - 1)))
    # Conjugating a lift through the two derivatives multiplies its off-diagonal
    # entries by (1+Y)/(1-Y) or its inverse. Their residues are fixed for all lifts.
    ratio = integral_preimage(derivative(unit, 1), -1)
    inverse = integral_preimage(derivative(unit, -1), 1)
    assert ratio is not None and inverse is not None
    assert derivative(ratio, -1) == derivative(unit, 1)
    assert derivative(inverse, 1) == derivative(unit, -1)
    assert binary_product(mask(ratio), mask(inverse), m) == 1
    other = binary_product(mask(inverse), 1 << (m - 1), m)
    assert mask(ratio).bit_count() == other.bit_count() == m - 1
    # Each derivative inverse is one half the sum of m signed rotations.
    # Its operator norm is at most m/2, giving the factor 4/5 for scale=m².
    frobenius_floor = Fraction(4, 5) * (mask(ratio).bit_count() + other.bit_count())
    assert frobenius_floor > 4
    return frobenius_floor


def opposite_signs(m):
    scale = m * m
    first_grade = 2 * scale + 1
    best, winning, grades = pair_search(m, (-1, 1), 0, 2 * first_grade)
    assert min(grades) == first_grade and best == 2 * first_grade
    assert winning == {first_grade}
    signed_orbit_residues = {(1 << j, 0) for j in range(m)} | {
        (0, 1 << j) for j in range(m)
    }
    assert grades[first_grade] == signed_orbit_residues
    for residue in signed_orbit_residues:
        partner = trace_partner(residue, 0, m)
        assert partner in signed_orbit_residues and bool(residue[0]) != bool(partner[0])

    unit = (1, *([0] * (m - 1)))
    lag_pairings = []
    for sign in (-1, 1):
        image = derivative(unit, sign)
        lag_pairings.append(scale * sum(x * y for x, y in zip(image, rotate(image))))
    assert lag_pairings == [-scale, scale]
    print(
        f"opposite m={m} child_min={4 * first_grade} parent_min={best} "
        f"track_lags={lag_pairings} normalized_frobenius_squared_at_least={frobenius_bound(m)}"
    )


if __name__ == "__main__":
    for degree in (4, 8, 16):
        delayed_grades(degree, degree // 2, (-1, -1))
        opposite_signs(degree)
        delayed_grades(degree, degree // 2, (-1, 1))
