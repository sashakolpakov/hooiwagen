"""Acquire exact native carry cuts across complete conductor grade profiles."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt

from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows
from flint import fmpq_mat, fmpz_mat


def grade_profiles(lanes, cap):
    if not lanes:
        yield ()
        return
    for grade in range(cap + 1):
        for rest in grade_profiles(lanes - 1, cap - grade):
            yield (grade, *rest)


def dual_rows(powers, prime, grades, lane_degree):
    inverse = pow(powers[0], -1, prime)
    row = tuple((inverse * coefficient) % prime for coefficient in powers)
    size = len(row)
    basis = fmpz_mat(
        [row, *[tuple(prime * (i == j) for i in range(size)) for j in range(1, size)]]
    )
    weights = [grade for grade in grades for _ in range(lane_degree)]
    weighted_basis = fmpz_mat(
        [
            [weight * int(value) for weight, value in zip(weights, entries)]
            for entries in basis.tolist()
        ]
    )
    gram = weighted_basis * basis.transpose()
    reduced, transform = gram.lll(rep="gram", gram="exact", delta=0.99, transform=True)
    assert transform * gram * transform.transpose() == reduced
    yield from (tuple(map(int, entries)) for entries in (transform * basis).tolist())


def score_hull(row, grade):
    """Exact extrema and gcd of attained score differences at one grade."""
    table = {0: (0, 0, 0)}
    for weight in row:
        next_table = {}
        for spent, (low, high, step) in table.items():
            limit = isqrt(grade - spent)
            for digit in range(-limit, limit + 1):
                new_grade = spent + digit**2
                new_low, new_high = low + digit * weight, high + digit * weight
                if new_grade in next_table:
                    old_low, old_high, old_step = next_table[new_grade]
                    new_values = (
                        min(new_low, old_low),
                        max(new_high, old_high),
                        gcd(step, old_step, new_low - old_low),
                    )
                else:
                    new_values = new_low, new_high, step
                next_table[new_grade] = new_values
        table = next_table
    return table.get(grade)


def native_carries(row, grades, prime, degree):
    lo = hi = step = 0
    for j, grade in enumerate(grades):
        hull = score_hull(row[j * degree : (j + 1) * degree], grade)
        if hull is None:
            return None
        low, high, stride = hull
        lo, hi, step = lo + low, hi + high, gcd(step, stride)
    if not step:
        return (lo // prime, hi // prime) if lo % prime == 0 else None
    common = gcd(step, prime)
    if lo % common:
        return None
    period = step // common
    residue = ((lo // common) * pow(prime // common, -1, period)) % period
    lower, upper = -((-lo) // prime), hi // prime
    first = lower + (residue - lower) % period
    last = upper - (upper - residue) % period
    return (first, last) if first <= last else None


def shift_rows(row, degree):
    for _ in range(degree):
        yield row
        row = tuple(
            value
            for i in range(0, len(row), degree)
            for value in (-row[i + degree - 1], *row[i : i + degree - 1])
        )


def rational_rows(constraints, size):
    echelon, rank = fmpq_mat(
        len(constraints), size, [w for row in constraints for w in row]
    ).rref()
    return [tuple(row) for row in echelon.tolist()[:rank]]


def signed_mask_bound(bank, grades, prime, degree, modulus, stats):
    for indices in product(*(range(i, degree, modulus) for i in range(modulus))):
        for columns in product(range(len(bank)), repeat=modulus):
            shifted = [bank[column][k] for column, k in zip(columns, indices)]
            for signs in product((-1, 1), repeat=modulus - 1):
                carrier = tuple(
                    sum(sign * value for sign, value in zip((1, *signs), column))
                    for column in zip(*shifted)
                )
                stats["signed_masks"] += 1
                allowed = native_carries(carrier, grades, prime, degree)
                if allowed is not None and allowed[1] >= modulus:
                    return False
    return True


def signed_coset(rows, constraints, grades, prime, degree, stats):
    """Certify a common zero coset for a bank of up to two nonzero multipliers."""
    size = len(rows[0])
    best = constraints
    best_choice = None
    shifts = [list(shift_rows(row, degree)) for row in rows if row[0] % prime]
    for modulus in (1 << depth for depth in range(1, degree.bit_length())):
        bank, active = [], constraints
        for shifted in shifts:
            section = rational_rows(active + shifted[::modulus], size)
            if len(section) == len(active):
                continue
            if not signed_mask_bound(
                bank + [shifted], grades, prime, degree, modulus, stats
            ):
                continue
            bank.append(shifted)
            active = section
            if len(bank) == 2:
                break
        if len(active) > len(best):
            best, best_choice = active, (modulus, len(bank))
    if best_choice is not None:
        modulus, count = best_choice
        stats[f"signed_modulus_{modulus}_rows_{count}"] += 1
    return best


def cut_profile(powers, prime, grades, degree, stats, signed=False):
    basis = list(dual_rows(powers, prime, grades, degree))
    stats["reductions"] += 1
    rows = list(basis)
    for a, b in combinations(basis[: min(4, len(basis))], 2):
        rows.extend(tuple(x + sign * y for x, y in zip(a, b)) for sign in (1, -1))
    constraints = []
    for row in rows:
        stats["scores"] += 1
        multiplier = row[0] * pow(powers[0], -1, prime) % prime
        assert all((w - multiplier * a) % prime == 0 for w, a in zip(row, powers))
        carries = native_carries(row, grades, prime, degree)
        if carries is None:
            return None
        if carries == (0, 0):
            stats["zero_rows"] += 1
            constraints.extend(shift_rows(row, degree))
    size = len(powers)
    section = rational_rows(constraints, size)
    rank = len(section)
    assert rank % degree == 0
    if rank:
        stats["rank_decreases"] += 1
    if signed and size - rank > 4:
        return signed_coset(rows, section, grades, prime, degree, stats)
    return section


def affordable_fiber(equations, grades, degree, powers, prime, stats):
    pivots = [
        next(j for j, coefficient in enumerate(row) if coefficient) for row in equations
    ]
    pivot_set = set(pivots)
    free = [j for j in range(len(powers)) if j not in pivot_set]
    free_counts = [
        sum(j // degree == lane for j in free) for lane in range(len(grades))
    ]
    stats["max_free_rank"] = max(stats["max_free_rank"], len(free))
    if not free:
        return
    if len(free) > 4:
        stats["exact_fallback_profiles"] += 1
        yield from exact_profile_fallback(
            equations, grades, degree, powers, prime, stats
        )
        return
    columns = [tuple(row[j] for j in free) for row in equations]
    choices = [
        [word for _, word in ball(count, cap)]
        for count, cap in zip(free_counts, grades)
    ]
    for partial in product(*choices):
        stats["pivots"] += 1
        parameters = tuple(value for block in partial for value in block)
        determined = [-dot(row, parameters) for row in columns]
        if any(value.denominator != 1 for value in determined):
            continue
        word = [0] * len(powers)
        for i, x in zip(free, parameters):
            word[i] = x
        for i, x in zip(pivots, determined):
            word[i] = int(x)
        if any(
            energy(word[j * degree : (j + 1) * degree]) != e
            for j, e in enumerate(grades)
        ):
            continue
        if dot(word, powers) % prime == 0:
            yield word


@cache
def lane_words(degree, grade):
    return tuple(
        word for energy_value, word in ball(degree, grade) if energy_value == grade
    )


def exact_profile_fallback(equations, grades, degree, powers, prime, stats):
    """Finite control for profiles where the low-rank interface does not suffice."""
    choices = [lane_words(degree, grade) for grade in grades]
    middle = len(choices) // 2
    pivot = middle * degree
    left_powers, right_powers = powers[:pivot], powers[pivot:]
    left = defaultdict(list)
    for tuple_of_lanes in product(*choices[:middle]):
        stats["fallback_pairs"] += 1
        word = tuple(x for lane in tuple_of_lanes for x in lane)
        left[dot(word, left_powers) % prime].append(word)
    for tuple_of_lanes in product(*choices[middle:]):
        stats["fallback_pairs"] += 1
        right = tuple(x for lane in tuple_of_lanes for x in lane)
        for word in left.get(-dot(right, right_powers) % prime, ()):
            combined = word + right
            if all(dot(row, combined) == 0 for row in equations):
                yield combined


def fixture(n, prime, root, lanes, strict, optimum, count, signed=False):
    weights = tuple(pow(root, i, prime) for i in range(n))
    cap = min(map(energy, native_rows(prime, weights))) - strict
    degree = n // lanes
    stats = Counter()
    found = set()
    winning = Counter()
    winning_profiles = set()
    for profile in grade_profiles(lanes, cap):
        active = tuple(j for j, grade in enumerate(profile) if grade)
        if not active:
            continue
        stats["profiles"] += 1
        sites = tuple(j + k * lanes for j in active for k in range(degree))
        powers = [weights[i] for i in sites]
        grades = [profile[j] for j in active]
        section = cut_profile(powers, prime, grades, degree, stats, signed)
        if section is None:
            stats["excluded"] += 1
            continue
        for local in affordable_fiber(section, grades, degree, powers, prime, stats):
            full = [0] * n
            for i, value in zip(sites, local):
                full[i] = value
            for _ in range(degree if signed else 1):
                found.add(tuple(full))
                full = [-z for z in full[-lanes:]] + full[:-lanes]
            winning[len(powers) - len(section)] += 1
            winning_profiles.add(profile)
    reference = {
        word for word in SplitBall(prime, weights, cap).fiber(0, cap) if any(word)
    }
    assert (
        found == reference
        and min(map(energy, found)) == optimum
        and len(found) == count
    )
    print(
        (n, prime, root, lanes, cap, signed),
        dict(stats),
        "winning free ranks",
        dict(winning),
        "winning profiles",
        len(winning_profiles),
    )


if __name__ == "__main__":
    fixture(8, 337, 191, 4, 0, 6, 16)
    fixture(16, 65537, 2, 4, 0, 5, 32)
    fixture(16, 47809, 21588, 4, 1, 8, 32)
    fixture(16, 47809, 21588, 4, 1, 8, 32, True)
