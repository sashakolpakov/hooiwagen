"""Count and verify a union of sparse displacements on zero-guide blocks."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt

from canonical_midpoint_pair_join import canonical_join
from congruence_dither_anchors import ball, dot, energy, native_rows
from midpoint_displacement_aperture import in_projection
from midpoint_rounding_concentration import signed_rotations
from projected_midpoint_preparation import candidate_count


def block_summary(size, limit, grade):
    """Count by raw energy and largest available reduction on a block."""
    largest_raw_digit = isqrt(grade) + int(limit > 0)
    alphabet = [
        (a * a, max(0, 2 * a - 1), 1 + int(a != 0))
        for a in range(largest_raw_digit + 1)
    ]
    thresholds = [0, *(saving for _, saving, _ in alphabet if saving and limit)]
    summary = Counter()
    tested = 0
    for t in thresholds:
        states = {(0, 0, 0, 0): 1}
        for _ in range(size):
            updated = defaultdict(int)
            opts = [
                (
                    dq,
                    max(0, gain - t) if limit else 0,
                    int(bool(limit) and gain > t),
                    int(t > 0 and gain >= t),
                    ways,
                )
                for dq, gain, ways in alphabet
            ]
            tested += len(states) * len(opts)
            for (q, saving, above, at_least), count in states.items():
                for dq, ds, da, dl, ways in opts:
                    if (
                        above + da < max(1, limit)
                        and q + dq - saving - ds <= grade + limit * t
                    ):
                        updated[
                            q + dq, saving + ds, above + da, min(limit, at_least + dl)
                        ] += count * ways
            states = updated
        for (q, saving, _, at_least), count in states.items():
            if t == 0 or at_least == limit:
                summary[q, saving + limit * t] += count
    return summary, tested


def aperture_count(guide, cap, grade, groups):
    zeros = {i for i, g in enumerate(guide) if g == 0}
    covered = [i for sites, _ in groups for i in sites]
    assert len(covered) == len(set(covered)) and set(covered) <= zeros
    states = {(0, 0): 1}
    operations = 0
    shapes = [(len(sites), limit) for sites, limit in groups]
    shapes.append((len(zeros) - len(covered), 0))
    for size, limit in shapes:
        summary, tested = block_summary(size, limit, grade)
        operations += tested + len(states) * len(summary)
        updated = defaultdict(int)
        for (q, best), count in states.items():
            for (local, saving), ways in summary.items():
                if q + local - max(best, saving) <= min(cap, grade):
                    updated[q + local, max(best, saving)] += count * ways
        states = updated
    energy_counts = Counter()
    for (q, best), count in states.items():
        energy_counts[q - best] += count
    active = tuple(g for g in guide if g)
    total = 0
    for e, ways in energy_counts.items():
        projected, _, updates, _ = candidate_count(
            active, cap, grade - e, exact=False, right=cap - e
        )
        operations += updates
        total += ways * projected
    return total, operations


def ternary_exact_count(guide, cap, grade, groups):
    zero_count = guide.count(0)
    covered = sum(len(sites) for sites, _ in groups)
    shapes = [(len(sites), limit) for sites, limit in groups] + [
        (zero_count - covered, 0)
    ]
    # Baseline energy after mandatory corrections, forced lane, optional ranges.
    states = {(0, False, 0, 0): 1}
    operations = 0
    for size, limit in shapes:
        summary = []
        for twos in range(min(size, limit) + 1):
            for ones in range(size - twos + 1):
                remaining = limit - twos
                energy_before_optional = twos + ones
                ways = (
                    comb(size, twos)
                    * comb(size - twos, ones)
                    * 2**energy_before_optional
                )
                summary.append(
                    (
                        energy_before_optional,
                        bool(twos),
                        min(ones, remaining),
                        min(size - twos - ones, remaining),
                        ways,
                    )
                )
        following = defaultdict(int)
        for (base, forced, down, up), count in states.items():
            for local, required, lower, upper, ways in summary:
                operations += 1
                if forced and required:
                    continue
                moved = (
                    (lower, upper)
                    if required
                    else ((down, up) if forced else (max(down, lower), max(up, upper)))
                )
                following[base + local, forced or required, *moved] += count * ways
        states = following

    by_energy = Counter()
    for (base, _, down, up), count in states.items():
        for e in range(base - down, min(cap, grade, base + up) + 1):
            operations += 1
            by_energy[e] += count
    active = tuple(g for g in guide if g)
    total = 0
    for e, count in by_energy.items():
        completions, _, updates, _ = candidate_count(
            active, cap, grade - e, right=cap - e
        )
        operations += updates
        total += count * completions
    return total, operations


def corrections(n, groups):
    result = {(0,) * n}
    for sites, limit in groups:
        for weight in range(1, limit + 1):
            for support in combinations(sites, weight):
                for signs in product((-1, 1), repeat=weight):
                    c = [0] * n
                    for i, sign in zip(support, signs):
                        c[i] = sign
                    result.add(tuple(c))
    return result


def control():
    guide, cap, grade = (-1, 0, 0, 0, 0, 1), 2, 4
    groups = [((1, 2), 1), ((3, 4), 2)]
    shifted = set()
    exact = set()
    pool = corrections(len(guide), groups)
    for value, f in ball(len(guide), grade):
        if in_projection(f, guide, cap, grade):
            lifted = {tuple(a + b for a, b in zip(f, c)) for c in pool}
            shifted.update(lifted)
            if value == grade and all(g or abs(a) <= 1 for a, g in zip(f, guide)):
                exact.update(lifted)
    assert aperture_count(guide, cap, grade, groups)[0] == len(shifted)
    assert ternary_exact_count(guide, cap, grade, groups)[0] == len(exact)
    print(
        f"Sparse/full lane control: {len(shifted)} sublevel and {len(exact)} exact-grade points"
    )


def collision_control():
    n, prime, root = 8, 17, 3
    weights = tuple(pow(root, i, prime) for i in range(n))
    assert pow(root, n, prime) == prime - 1
    images = defaultdict(list)
    for first in range(0, n, 2):
        pool = corrections(n, [((first, first + 1), 2)]) - {(0,) * n}
        labels = {dot(weights, c) % prime: c for c in pool}
        assert len(labels) == len(pool) and 0 not in labels
        for label, c in labels.items():
            images[label].append(c)
    bound = 4
    collisions = []
    for words in images.values():
        for c, d in combinations(words, 2):
            f = tuple(a - b for a, b in zip(c, d))
            assert 0 < energy(f) == energy(c) + energy(d) <= bound
            assert dot(weights, f) % prime == 0
            collisions.append(f)
    reference = min(
        value for value, f in ball(n, bound) if value and dot(weights, f) % prime == 0
    )
    assert min(map(energy, collisions)) == reference == 3
    print(
        f"Collision control: {sum(map(len, images.values()))} labels over {len(images)} nonzero residues, verified energy {reference}"
    )


def main():
    control()
    collision_control()
    n, prime, root = 16, 4166689, 3129791
    weights = tuple(pow(root, i, prime) for i in range(n))
    rows = native_rows(prime, weights)
    incumbent = min(map(energy, rows))
    cap, grade = incumbent // 2, incumbent - 1
    guides = sorted(
        {min(signed_rotations(g)) for g in rows if energy(g) <= incumbent + 1}
    )
    for index, guide in enumerate(guides, 1):
        zeros = tuple(i for i, g in enumerate(guide) if not g)
        size = len(zeros) // 2
        groups = [(zeros[:size], size), (zeros[size : 2 * size], size)]
        pool = corrections(n, groups)
        labels = {dot(weights, c) % prime for c in pool}
        assert len(labels) == len(pool) == 2 * 3**size - 1
        single_counts = [aperture_count(guide, cap, grade, [group]) for group in groups]
        assert single_counts[0] == single_counts[1]
        single, single_operations = single_counts[0]
        union, union_operations = aperture_count(guide, cap, grade, groups)
        gain = Fraction(single * len(labels), union * 3**size)
        assert gain > 1
        print(
            f"guide {index}: single {single}/{3**size}, union {union}/{len(labels)}, "
            f"relative gain={float(gain):.7f}, count work {2 * single_operations}/{union_operations}"
        )
        native, _, _, _ = canonical_join(guide, weights, prime, cap, grade)
        if native:
            assert index == 4 and len(native) == 1
            f = next(iter(native))
            assert all(abs(f[i]) <= 1 for i in zeros)
            exact_base, _ = ternary_exact_count(guide, cap, grade, [])
            exact_single, _ = ternary_exact_count(guide, cap, grade, groups[:1])
            exact_union, exact_work = ternary_exact_count(guide, cap, grade, groups)
            print(
                f"Exact grade, ternary zeros: uncorrected {exact_base}, "
                f"single {exact_single}/27, union {exact_union}/53, count work {exact_work}"
            )
            assert exact_base * len(labels) > exact_union
            print(
                f"Verified grade-{grade} probability gain from paying the union only once."
            )
            break
    else:
        raise AssertionError("No occupied chart")


if __name__ == "__main__":
    main()
