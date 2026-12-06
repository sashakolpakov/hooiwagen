"""Exact E mod 3 and energy moments for two joint tower readings, n=8 p=337.

The production price convolves Fourier coefficients and uses the complete
quadratic Gauss sum. The optional audit separately enumerates the physical cube.
"""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations, product

import numpy as np
from affine_box_gauss import linear_solver
from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat
from folded_anchor_windows import native_basis, reduce_rows

N, P, OMEGA, CAP = 8, 337, 191, 6
BASE = np.array(reduce_rows(native_basis(N, P, OMEGA), 0.99), dtype=int)
GRAM = BASE @ BASE.T
# eta²=eta+1; the rows read Tr(a),Tr(eta*a),Tr(b),Tr(eta*b) for f=a+Xb.
H = np.array(
    [
        [2, 0, 1, 0, 0, 0, 1, 0],
        [1, 0, 0, 0, 1, 0, 1, 0],
        [0, 2, 0, 1, 0, 0, 0, 1],
        [0, 1, 0, 0, 0, 1, 0, 1],
    ]
)
PIN = np.array([[0, 0, 0, 1], [0, 1, -1, 0]])
TAGS = list(product(range(3), repeat=4))


def tag(x):
    return tuple(int(v) for v in (H @ x) % 3)


def orbit_classes():
    """Get the actions from small field representatives, without an energy test."""
    classes = set()
    for u in TAGS:
        x = np.array([*u, 0, 0, 0, 0], dtype=int)
        tags = []
        for _ in range(16):
            tags.append(tag(x))
            x = np.r_[-x[-1], x[:-1]]
        classes.add(tuple(sorted(tags)))
    assert {y for orbit in classes for y in orbit} == set(TAGS)
    return sorted(classes)


def energy_kernel():
    # For centered ternary z, i*sqrt(3)*z_i = chi_i(z)-chi_{-i}(z).
    # This is the exact integer Fourier coefficient list of 3 z^t G z.
    eye = np.eye(N, dtype=int)
    out = Counter()
    for i, a in enumerate(eye):
        for j, b in enumerate(eye):
            if GRAM[i, j]:
                for sa, sb in product((-1, 1), repeat=2):
                    out[tuple((sa * a + sb * b) % 3)] -= int(GRAM[i, j]) * sa * sb
    return {key: value for key, value in out.items() if value}


def shifted_indices(frequencies, shift, powers):
    return ((frequencies + shift) % 3) @ powers


@cache
def source_powers(order):
    frequencies = np.array(list(product(range(3), repeat=N)), dtype=int)
    place = 3 ** np.arange(N - 1, -1, -1)
    kernel = energy_kernel()
    # Dense storage suits this fixture; a dictionary can retain actual support.
    moves = [
        (w, shifted_indices(frequencies, -np.asarray(v), place))
        for v, w in kernel.items()
    ]
    gram3 = nmod_mat(GRAM.tolist(), 3)
    assert int(gram3.det()) == 1
    inv = np.asarray(gram3.inv().tolist(), dtype=int)
    dual_cost = ((frequencies @ inv) * frequencies).sum(axis=1) % 3
    gauss = np.array([27 * np.where((dual_cost + g) % 3 == 0, 2, -1) for g in range(3)])
    gauss[:, 0] += 3**7
    coefficients = np.zeros(3**N, dtype=object)
    coefficients[0] = 1
    levels = [coefficients]
    for _ in range(order):
        updated = np.zeros_like(coefficients)
        for weight, shift in moves:
            updated += weight * coefficients[shift]
        coefficients = updated
        levels.append(coefficients)
    return frequencies, place, gauss, levels, len(moves)


def moment_table(order, readouts):
    frequencies, place, gauss, levels, terms = source_powers(order)
    # All complete Gauss sums are real in this even rank and square determinant.
    lam = np.array(list(product(range(3), repeat=len(readouts))))
    mask_frequencies = (lam @ readouts @ H @ BASE.T) % 3
    masks = [
        gauss[:, shifted_indices(frequencies, a, place)].astype(object)
        for a in mask_frequencies
    ]
    inverse = np.where((lam @ lam.T) % 3 == 0, 2, -1).astype(object)
    result = np.empty((len(lam), 3, order + 1), dtype=object)
    for degree, coefficients in enumerate(levels):
        readings = np.array([w @ coefficients for w in masks], dtype=object)
        numer = inverse @ readings
        denom = 2 * len(lam) * 3**degree
        assert np.all(numer % denom == 0)
        result[:, :, degree] = numer // denom
    # Drop zero for nonzero SVP. It occurs only in this tag, residue and moment.
    result[0, 0, 0] -= 1
    return result, terms


def psd(values):
    rows = [list(map(fmpq, row)) for row in values]
    for i in range(len(rows)):
        pivot = rows[i][i]
        if pivot < 0:
            return False
        if not pivot:
            if any(rows[i][j] for j in range(i + 1, len(rows))):
                return False
            continue
        for j in range(i + 1, len(rows)):
            multiplier = rows[j][i] / pivot
            for k in range(i + 1, len(rows)):
                rows[j][k] -= multiplier * rows[i][k]
    return True


def passes(moments, e, degree, required):
    return psd(
        [
            [int(moments[i + j]) - required * e ** (i + j) for j in range(degree + 1)]
            for i in range(degree + 1)
        ]
    )


def aggregate(raw, source_tags, masks):
    bins = np.zeros((3 ** len(masks), *raw.shape[1:]), dtype=object)
    place = 3 ** np.arange(len(masks) - 1, -1, -1)
    for idx, tagword in enumerate(source_tags):
        dest = int(((masks @ tagword) % 3) @ place)
        bins[dest] += raw[idx]
    return bins


def survivors(raw, masks, degree, classes):
    place = 3 ** np.arange(len(masks) - 1, -1, -1)
    demands = [
        Counter(int(((masks @ t) % 3) @ place) for t in orbit) for orbit in classes
    ]
    answer = []
    for e in range(1, CAP + 1):
        kept = []
        decisions = {}
        for j, requirement in enumerate(demands):
            for idx, count in requirement.items():
                if (idx, count) not in decisions:
                    decisions[idx, count] = passes(raw[idx, e % 3], e, degree, count)
                if not decisions[idx, count]:
                    break
            else:
                kept.append(j)
        answer.append(kept)
    return answer


def pooled_plane(masks, cache):
    tags = list(product(range(3), repeat=2))
    total = None
    combined = None
    for c in ((1, 0), (0, 1), (1, 1), (1, 2)):
        row = (np.array(c) @ masks) % 3
        normalizer = next(int(v) for v in row if v)
        normalized = tuple((normalizer * row) % 3)
        if normalized not in cache:
            cache[normalized] = moment_table(10, np.array([normalized]))[0]
        single = cache[normalized]
        if total is None:
            total = single.sum(axis=0)
            combined = np.zeros((9, *single.shape[1:]), dtype=object) - total
        for i, t in enumerate(tags):
            combined[i] += single[(normalizer * (np.array(c) @ t)) % 3]
    assert np.all(combined % 3 == 0)
    return combined // 3


def choose_plane(classes):
    points = [v for v in TAGS if any(v) and next(a for a in v if a) == 1]
    seen = set()
    price_cache = {}
    for left, right in combinations(points, 2):
        masks = np.array([left, right])
        span = tuple(
            sorted(
                tuple((np.array(t) @ masks) % 3) for t in product(range(3), repeat=2)
            )
        )
        if span in seen:
            continue
        seen.add(span)
        data = pooled_plane(masks, price_cache)
        stages = survivors(data, masks, 5, classes)
        if not any(stages[:-1]) and len(stages[-1]) == 1:
            return len(seen), masks, stages, data, len(price_cache)
    raise AssertionError(f"no winning plane after {len(seen)} tests")


def price_one_key(key):
    """Solve the selected affine system, then price its 4-dimensional fiber."""
    rows = ((H @ BASE.T) % 3).tolist()
    kernel, solve = linear_solver(rows, N)
    anchor = solve(key)
    assert anchor is not None and len(kernel) == 4
    values = []
    for y in product(range(3), repeat=len(kernel)):
        z = (np.array(anchor) + np.array(y) @ np.array(kernel) + 1) % 3 - 1
        x = z @ BASE
        assert tag(x) == tuple(key)
        if np.any(x):
            values.append((int(x @ x), tuple(map(int, x))))
    return len(values), min(values)


def audit(table):
    direct = np.zeros_like(table)
    for z in product((-1, 0, 1), repeat=N):
        if not any(z):
            continue
        x = np.asarray(z) @ BASE
        e = int(x @ x)
        cur = 1
        i = TAGS.index(tag(x))
        for j in range(table.shape[2]):
            direct[i, e % 3, j] += cur
            cur *= e
    assert np.array_equal(direct, table)
    print(f"audit: {3**N - 1} nonzero cube words; {table.size} moments agreed")


def main():
    options = argparse.ArgumentParser()
    options.add_argument("--audit", action="store_true")
    args = options.parse_args()
    assert abs(int(fmpz_mat(BASE.tolist()).det())) == P
    assert not any((BASE @ [pow(OMEGA, j, P) for j in range(N)]) % P)
    inv = fmpq_mat(GRAM.tolist()).inv()
    assert CAP * max(inv[j, j] for j in range(N)) < 4
    assert min(GRAM.diagonal()) == CAP
    classes = orbit_classes()
    tried, chosen, joint, joint_raw, scalar_prices = choose_plane(classes)
    direct_joint, terms = moment_table(10, chosen)
    assert np.array_equal(joint_raw, direct_joint)
    assert np.array_equal(chosen % 3, PIN % 3)
    two_tags = list(product(range(3), repeat=2))
    single = []
    for i in range(2):
        one = aggregate(joint_raw, two_tags, np.eye(2, dtype=int)[i : i + 1])
        single.append(survivors(one, PIN[i : i + 1], 5, classes))
    separate = [sorted(set(a) & set(b)) for a, b in zip(*single)]
    full_raw, _ = moment_table(10, np.eye(4, dtype=int))
    assert np.array_equal(joint_raw, aggregate(full_raw, TAGS, PIN))
    full = survivors(full_raw, np.eye(4, dtype=int), 3, classes)
    assert joint == full and joint == [[], [], [], [], [], [4]]
    assert separate[-1] == [1, 2, 3, 4, 5]
    all_rows = [t for t in TAGS if any(t) and next(a for a in t if a) == 1]
    last_stage = []
    for t in all_rows:
        mask = np.array([t])
        bins = aggregate(full_raw, TAGS, mask)
        last_stage.append(tuple(survivors(bins, mask, 5, classes)[-1]))
    assert set.intersection(*map(set, last_stage)) == {1, 2, 3, 4, 5}
    assert len(all_rows) == 40
    # Actual full tag is selected from the surviving class BEFORE fiber pricing.
    key = min(classes[joint[-1][0]])
    count, (energy, x) = price_one_key(key)
    assert (
        count == 81
        and energy == CAP
        and sum(v * pow(OMEGA, i, P) for i, v in enumerate(x)) % P == 0
    )
    print(
        f"{terms} signed terms for 3E; {3**N} ternary Fourier modes; first winning plane "
        f"after {tried}/130 distinct planes, {scalar_prices} scalar histograms: {chosen.tolist()}"
    )
    print(f"separate degree-5 one-trit survivors through six: {separate}")
    print(
        f"all {len(all_rows)} one-trit tests together retain all five nonzero classes at six"
    )
    print(
        f"joint two-trit degree-5 survivors: {joint}; full four-trit degree-3 identical"
    )
    print(
        f"priced tag {key}: {count} compatible original words, minimum {energy}, witness {x}"
    )
    if args.audit:
        audit(full_raw)


if __name__ == "__main__":
    main()
