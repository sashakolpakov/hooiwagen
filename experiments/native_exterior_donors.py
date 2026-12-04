"""Acquire native exterior readings from longer rows and solve their affine fibers."""

from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
from flint import fmpz
from native_separate_half_readings import (
    CAP,
    ROOT,
    THETA,
    M,
    P,
    anchor_lanes,
    dense,
    orbit,
    original_shell,
    terms,
)


def multiply(left, right):
    product = np.convolve(left, right)
    product[: M - 1] -= product[M:]
    return product[:M]


def determinant(first, second):
    a, b = first
    c, d = second
    return multiply(a, d) - multiply(b, c)


def rotate_upper(row):
    a, b = row
    return np.r_[-b[-1], b[:-1]], a


def canonical(word):
    return min(orbit(word))


def acquire_areas(donors, cutoff):
    found = defaultdict(list)
    trials = Counter()

    def price(i, j, rotated):
        trials[rotated] += 1
        other = rotate_upper(donors[j]) if rotated else donors[j]
        area = determinant(donors[i], other)
        if 0 < area @ area <= cutoff:
            assert (
                sum(int(c) * pow(ROOT, 2 * k, P) for k, c in enumerate(area)) % P == 0
            )
            found[canonical(area)].append((i, j, rotated))

    for i, j in combinations(range(len(donors)), 2):
        price(i, j, False)
    # det(g_i,Xg_j)=c_i c_j - Y d_i d_j is symmetric in i,j.
    for i in range(len(donors)):
        for j in range(i, len(donors)):
            price(i, j, True)
    return found, trials


def split_transforms(small):
    """Small auxiliary primes where modular inversion recovers all affordable digits."""
    for q in range(193, 3000, 2 * M):
        if not fmpz(q).is_prime():
            continue
        root = next(v for v in range(2, q) if pow(v, M, q) == q - 1)
        sites = [pow(root, j, q) for j in range(1, 2 * M, 2)]
        forward = np.array([[pow(v, k, q) for v in sites] for k in range(M)])
        inverse = np.array(
            [[pow(v, -k, q) * pow(M, -1, q) % q for k in range(M)] for v in sites]
        )
        assert np.array_equal(forward @ inverse % q, np.eye(M, dtype=np.int64))
        yield q, forward, inverse, small @ forward % q


def price_areas(donors, nonzero, small, costs):
    """Enumerate either cheaper half. The linear equation gives the other half uniquely."""
    zero = (0,) * M
    keys = [zero, *sorted(nonzero)]
    hits = {key: set() for key in keys}
    source_rows = {key: set() for key in keys}
    primes = Counter()
    transforms = list(split_transforms(small))
    for row_index, (c, d) in enumerate(donors):
        for even_known in (True, False):
            # c*b-d*a=area. Fix a cheap a or a cheap b and divide in the field.
            divisor, numerator, sign = (c, d, 1) if even_known else (d, c, -1)
            for q, forward, inverse, evaluations in transforms:
                residues = divisor @ forward % q
                if np.all(residues):
                    break
            else:
                raise ValueError("No invertible auxiliary split reduction")
            primes[q] += 1
            reciprocals = np.array([pow(int(v), -1, q) for v in residues])
            ratio = (numerator @ forward % q) * reciprocals % q
            base = (evaluations * ratio % q) @ inverse % q
            for key in keys:
                area = np.array(key)
                offset = (((sign * area @ forward % q) * reciprocals % q) @ inverse) % q
                other = (base + offset) % q
                other[other > q // 2] -= q
                energy = costs + (other * other).sum(axis=1)
                feasible = (energy > 0) & (energy <= CAP)
                for index in np.flatnonzero(feasible):
                    a, b = (
                        (small[index], other[index])
                        if even_known
                        else (other[index], small[index])
                    )
                    if not np.array_equal(determinant((c, d), (a, b)), area):
                        continue
                    x = tuple(int(v) for pair in zip(a, b) for v in pair)
                    if sum(v * pow(ROOT, j, P) for j, v in enumerate(x)) % P:
                        continue
                    hits[key].add(x)
                    source_rows[key].add(row_index)
    return hits, source_rows, primes


def lower_first_shell():
    """A signed difference of two words through energy three covers every pattern through six."""
    half = np.array([dense(row, M) for e in range(4) for row in terms(range(M), e)])
    powers = np.array([pow(THETA[0], j, P) for j in range(M)])
    labels = half @ powers % P
    buckets = defaultdict(list)
    keys = set()
    visits = 0
    for word, residue in zip(half, labels):
        for earlier in buckets[int(residue)]:
            visits += 1
            delta = word - earlier
            if 0 < delta @ delta <= 6:
                keys.add(canonical(delta))
        buckets[int(residue)].append(word)
    best = min(sum(v * v for v in key) for key in keys)
    return (
        [key for key in keys if sum(v * v for v in key) == best],
        best,
        len(half),
        visits,
    )


def run():
    left, right, anchor_trials = anchor_lanes()
    donors = list(zip(np.array(left), np.array(right)))
    assert all(int(c @ c + d @ d) == 6 for c, d in donors)
    areas, trials = acquire_areas(donors, CAP + 1)
    print("anchor trials and energy-six native donors", anchor_trials, len(donors))
    print("unrotated and one-shift area trials", trials[False], trials[True])
    positives = sum(map(len, areas.values()))
    print("nonzero area records, signed lower orbits", positives, len(areas))
    assert {sum(v * v for v in key) for key in areas} == {6}
    cheap = np.array(
        [dense(row, M) for e in range(CAP // 2 + 1) for row in terms(range(M), e)],
        dtype=np.int64,
    )
    costs = (cheap * cheap).sum(axis=1)
    hits, source_rows, primes = price_areas(donors, areas, cheap, costs)
    zero = (0,) * M
    assert not hits[zero]
    print(
        "cheap halfwords, affine lines incl zero, halfword trials per line",
        len(cheap),
        len(hits) * len(donors),
        2 * len(cheap),
    )
    print("auxiliary primes by donor and half to divide", sorted(primes.items()))
    output = set()
    unrotated = set()
    for key in sorted(areas):
        sources = areas[key]
        words = hits[key]
        output.update(canonical(x) for x in words)
        if any(not rotated for _, _, rotated in sources):
            unrotated.update(canonical(x) for x in words)
        print(
            "area sources (i,j,X-shift), lifting donors, number of oriented solutions",
            sources,
            sorted(source_rows[key]),
            len(words),
        )
    assert len(output) == 4 and len(unrotated) == 3
    assert all(sum(v * v for v in f) == CAP for f in output)
    print(
        "zero-area orbit count, unrotated-pair orbit count, full orbit count",
        0,
        len(unrotated),
        len(output),
    )
    for f in sorted(output):
        print("affordable physical orbit", [(j, c) for j, c in enumerate(f) if c])
    # Widen the input source by computing the ordinary lower first shell.
    # Price its fresh area classes before consulting the physical ground shell.
    child, child_min, half_count, visits = lower_first_shell()
    assert child_min == 6 and len(child) == 23 and set(areas) <= set(child)
    fresh = set(child) - set(areas)
    extra, _, _ = price_areas(donors, fresh, cheap, costs)
    all_hits = {**hits, **extra}
    active = [key for key in child if all_hits[key]]
    lower_output = {canonical(x) for key in active for x in all_hits[key]}
    assert len(active) == 10 and len(lower_output) == 9
    print(
        "lower halfwords, same-residue pairs, lower minimum, signed orbits",
        half_count,
        visits,
        child_min,
        len(child),
    )
    print(
        "further exterior classes, priced lines incl repeated zero control, passing lower classes, upper orbits",
        len(fresh),
        len(extra) * len(donors),
        len(active),
        len(lower_output),
    )
    ground = original_shell()
    assert output <= lower_output <= set(ground)
    print(
        "area-only original orbit indices",
        [i for i, f in enumerate(ground) if f in output],
    )
    print("independent original first-shell orbit count", len(ground))


if __name__ == "__main__":
    run()
