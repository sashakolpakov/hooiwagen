"""Recover first-shell native words from lower-field relative norm digits modulo eight.

The blind fixture reads norms of nonminimum native anchors and their rotated sums.
The separate degree-128 and degree-64 controls read the norm of a known minimum.
All native words reported are verified in the original coefficient metric.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
import json
from math import isqrt

from flint import fmpz_poly

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere


def relative_norm(word):
    m = len(word) // 2
    even = fmpz_poly(list(word[::2]))
    odd = fmpz_poly(list(word[1::2]))
    y = fmpz_poly([0, 1])
    result = (even * even - y * odd * odd) % (y ** m + 1)
    return tuple(int(result[j]) for j in range(m))


def bits(coefficients):
    return sum((v % 2) << j for j, v in enumerate(coefficients))


def reduce_bits(value, pivots):
    for pivot in sorted(pivots, reverse=True):
        if (value >> pivot) & 1:
            value ^= pivots[pivot]
    return value


def independent(columns):
    pivots, originals = {}, []
    for column in columns:
        residue = reduce_bits(column, pivots)
        if residue:
            pivots[residue.bit_length() - 1] = residue
            originals.append(column)
    return pivots, originals


def solve_binary(columns, target):
    """Return one binary coefficient vector plus a basis of the kernel."""
    outputs, preimages, kernel = {}, {}, []
    for j, value in enumerate(columns):
        preimage = 1 << j
        while value and value.bit_length() in outputs:
            pivot = value.bit_length()
            value ^= outputs[pivot]
            preimage ^= preimages[pivot]
        if value:
            pivot = value.bit_length()
            outputs[pivot], preimages[pivot] = value, preimage
        else:
            kernel.append(preimage)
    preimage = 0
    while target:
        pivot = target.bit_length()
        if pivot not in outputs:
            return None
        target ^= outputs[pivot]
        preimage ^= preimages[pivot]
    return preimage, kernel


def affine_words(offset, basis):
    for indices in range(1 << len(basis)):
        word = offset
        for j, v in enumerate(basis):
            if (indices >> j) & 1:
                word ^= v
        yield word


@lru_cache(maxsize=None)
def uniformizer_tests(m):
    """The row at j gives the coefficient sum of an integral y/(1-Y)^j, scaled by 2^j."""
    y = fmpz_poly([0, 1])
    modulus = y ** m + 1
    inverse_numerator = fmpz_poly([1] * m)
    coefficients = fmpz_poly([1])
    rows, increments = [], []
    n = 2 * m
    field_mask = (1 << n) - 1
    increment = 1
    for j in range(n):
        # Multiplication by Y^h negates precisely the h wrapped coefficients.
        total = sum(int(coefficients[k]) for k in range(m))
        row = [total]
        for h in range(1, m):
            row.append(row[-1] - 2 * int(coefficients[m - h]))
        rows.append(tuple(v % (1 << (j + 1)) for v in row))
        increments.append(increment)
        increment ^= ((increment << 1) & field_mask) | (increment >> (n - 1))
        product_poly = (coefficients * inverse_numerator) % modulus
        coefficients = fmpz_poly([int(product_poly[k]) % (1 << n) for k in range(m)])
    return rows, increments


@lru_cache(maxsize=4096)
def _parities_mod_four(reading):
    m, n = len(reading), 2 * len(reading)
    rows, increments = uniformizer_tests(m)

    def next_bit_ok(prefix, level):
        word = tuple((prefix >> k) & 1 for k in range(n))
        actual = relative_norm(word)
        numerator = sum(weight * (z - v) for weight, z, v in
                        zip(rows[level], reading, actual, strict=True))
        digit, rem = divmod(numerator, 1 << level)
        assert rem == 0
        return digit % 2 == 0

    prefix = 0
    for j in range(n - 1):
        if not next_bit_ok(prefix, j):
            prefix ^= increments[j]
    answer = []
    for leaf in (prefix, prefix ^ increments[n - 1]):
        if next_bit_ok(leaf, n - 1):
            answer.append(tuple((leaf >> k) & 1 for k in range(n)))
    return tuple(answer)


def parities(reading):
    """All physical parities of this original relative norm modulo four."""
    return _parities_mod_four(tuple(z % 4 for z in reading))


def magnitude_words(parity, bound):
    """Odd magnitudes are positive. Signs of exceptional nonzero even digits are fixed here."""
    excess = bound - sum(parity)
    if excess < 0:
        return
    limit = isqrt(bound)
    for count in range(min(len(parity), excess // 4) + 1):
        for sites in combinations(range(len(parity)), count):
            alphabets = []
            for j in sites:
                vals = range(3, limit + 1, 2) if parity[j] else range(2, limit + 1, 2)
                alphabets.append(list(vals) if parity[j] else [s*v for v in vals for s in (-1, 1)])
            for digits in product(*alphabets):
                if sum(x*x - parity[j] for j, x in zip(sites, digits)) <= excess:
                    word = list(parity)
                    for j, x in zip(sites, digits):
                        word[j] = x
                    yield word


def sign_lift(base, reading, allowed_pivots):
    """Eliminate affine high norm bits jointly with all signs in the support."""
    reference = relative_norm(base)
    if any((z - u) % 4 for z, u in zip(reading, reference, strict=True)):
        return None
    slots = [j for j, value in enumerate(base) if value % 2]
    columns = []
    for j in slots:
        word = base[:]
        word[j] = -word[j]
        col = relative_norm(word)
        assert all((v - u) % 4 == 0 for v, u in zip(col, reference, strict=True))
        column = bits([(v - u) // 4 for v, u in zip(col, reference, strict=True)])
        columns.append(reduce_bits(column, allowed_pivots))
    target = bits([(z - u) // 4 for z, u in zip(reading, reference, strict=True)])
    solved = solve_binary(columns, reduce_bits(target, allowed_pivots))
    return None if solved is None else (slots, *solved)


def decode(readings, p, omega, bound):
    """Use the binary affine hull within every common full parity profile.

    Every supplied reading is covered. All readings sharing the same residue mod
    four have exactly the same (at most two) candidate physical parity words.
    """
    groups = defaultdict(list)
    for reading in sorted(set(readings)):
        for parity in parities(reading):
            if sum(parity) <= bound:
                groups[(parity, tuple(z % 4 for z in reading))].append(reading)
    hits, nullities = set(), []
    sign_tests = 0
    for (parity, _), group in groups.items():
        first = group[0]
        high_bits = [bits([(v - u) // 4 for u, v in zip(first, other, strict=True)])
                     for other in group]
        pivots, _ = independent(high_bits)
        for base in magnitude_words(parity, bound):
            solved = sign_lift(base, first, pivots)
            if solved is None:
                continue
            slots, offset, ker = solved
            nullities.append(len(ker))
            for mask in affine_words(offset, ker):
                word = base[:]
                for i, j in enumerate(slots):
                    if (mask >> i) & 1:
                        word[j] = -word[j]
                sign_tests += 1
                assert energy(word) <= bound
                if any(word) and evaluate(word, omega, p) == 0:
                    actual = relative_norm(word)
                    assert all((v-u) % 4 == 0 for u,v in zip(first, actual, strict=True))
                    difference = bits([(v-u)//4 for u,v in zip(first, actual, strict=True)])
                    assert reduce_bits(difference, pivots) == 0
                    hits.add(tuple(word))
    return hits, {"parity_groups": len(groups), "sign_tests": sign_tests,
                  "sign_nullities": sorted(set(nullities))}


def blind_fixture():
    n, p, omega = 16, 673, 118
    rows = reduce_rows(native_basis(n, p, omega), .99)
    incumbent = min(map(energy, rows))
    seeds = [v for v in rows if energy(v) > incumbent]
    sources = set()
    for a, b in combinations(seeds, 2):
        for j in range(2*n):
            moved = rotate(b, j)
            for multiplier in (1, 2, 3):
                word = tuple(x + multiplier * y for x, y in zip(a, moved, strict=True))
                if energy(word) > incumbent:
                    sources.add(word)
    dictionary = defaultdict(list)
    for word in sources:
        assert evaluate(word, omega, p) == 0
        reading = tuple(x % 8 for x in relative_norm(word))
        dictionary[reading].append(word)
    hits, info = decode(dictionary, p, omega, incumbent)
    assert hits
    best = min(map(energy, hits))
    cheaper, nodes, aborted = sphere(rows, best-1, None)
    assert cheaper is None and not aborted
    # Report a source that succeeds even without taking any affine hull.
    def source_order(word):
        return energy(word), word
    direct = [(word, f) for f in hits if energy(f) == best
              for word in dictionary.get(tuple(x % 8 for x in relative_norm(f)), [])
              if relative_norm(f) != relative_norm(word)]
    assert direct
    source, winner = min(direct, key=lambda pair: source_order(pair[0]))
    solo, solo_info = decode([tuple(x % 8 for x in relative_norm(source))], p, omega, best)
    assert winner in solo
    return {"n": n, "p": p, "omega": omega, "lll_incumbent": incumbent,
            "strictly_longer_seed_count": len(seeds), "pair_sums": len(sources),
            "distinct_readings": len(dictionary), **info,
            "minimum": best, "verified_best_words": sum(energy(f)==best for f in hits),
            "strict_lower_nodes": nodes, "source": source, "source_energy": energy(source),
            "winner": winner, "single_reading_search": solo_info,
            "source_and_winner_exact_norms_equal": False}


def supplied_controls():
    out = []
    for n,p,omega,sites in [
        (128,6394600193,2277866849,((0,1),(1,1),(10,1),(14,1),(106,1))),
        (64,67073,1266,((0,-1),(18,-1),(41,-1),(44,1))),
    ]:
        f = [0]*n
        for j,value in sites:
            f[j] = value
        reading = tuple(x%8 for x in relative_norm(f))
        result, stats = decode([reading],p,omega,energy(f))
        assert tuple(f) in result and len(result)==2
        out.append({"n":n,"p":p,"omega":omega,"bound":energy(f),
                    "parity_weights":sorted(map(sum,parities(reading))),
                    "native_hits":len(result),**stats})
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplied-controls", action="store_true")
    options=parser.parse_args()
    report = supplied_controls() if options.supplied_controls else blind_fixture()
    print(json.dumps(report, indent=2))
