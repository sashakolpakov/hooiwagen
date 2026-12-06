"""Find short signed joins of rows from native pivot presentations at the original root.

Run with Python, python-flint and NumPy 2: python experiments/original_basis_join.py
The default fixture is degree 128. The default scans native pivot bases for a short word with a prime norm cofactor.
Use --method two-round for a separate join from the first and last pivots alone.
Global minimality is checked independently on this fixture.
"""
import argparse
from collections import Counter
import json
from time import perf_counter

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly
import numpy as np

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from reordered_prime_witness import certify_through_six


def rotate(word, power):
    if power == 0:
        return word
    return np.concatenate((-word[-power:], word[:-power]))


def orbit_key(word):
    """Move a maximal digit to zero, make it positive, and break ties by bytes."""
    maximum = int(np.abs(word).max())
    assert maximum > 0
    candidates = []
    for i in np.flatnonzero(np.abs(word) == maximum):
        aligned = rotate(word, int(-i) % len(word))
        candidates.append((aligned if aligned[0] > 0 else -aligned).tobytes())
    return min(candidates)


def pivot_rows(n, prime, root, pivot):
    rows = [[int(i == j) if j != pivot else
             (prime if i == pivot else -pow(root, i-pivot, prime) % prime)
             for j in range(n)] for i in range(n)]
    return reduce_rows(rows, .99)


def original_rows(n, prime, root):
    last = reduce_rows(native_basis(n, prime, root), .99)
    bases = [('last', last), ('first', pivot_rows(n, prime, root, 0))]
    minima = {name: min(map(energy, rows)) for name, rows in bases}
    for _, rows in bases:
        assert all(evaluate(row, root, prime) == 0 for row in rows)
    cap = min(minima.values()) - 1
    seed_cap = 3 * (cap + 1)
    words, tags, seen = [], [], set()
    for pivot, rows in bases:
        for index, row in enumerate(rows):
            cost = energy(row)
            if cost > seed_cap:
                continue
            if cost >= 2**60:
                raise ValueError('anchor energy exceeds the exact int64 replay range')
            word = np.asarray(row, dtype=np.int64)
            key = orbit_key(word)
            if key in seen:
                continue
            words.append(word)
            tags.append(dict(pivot=pivot, row=index, energy=cost))
            seen.add(key)
    return words, tags, minima, cap, seed_cap


def signed_join(words, tags, cap, seen):
    """Visit each unordered row pair and all relative shifts and signs.

    Parity Hamming distance is a lower bound for both squared distances.
    Evaluate surviving dot products with exact integer arithmetic.
    """
    n = len(words[0])
    exact_costs = [energy(word.tolist()) for word in words]
    max_cost = max(exact_costs)
    # Every partial sum of absolute coordinate products is <= max_cost.
    # A signed byte therefore suffices for exact dots on the default fixture.
    if max_cost >= 2**60:
        raise ValueError('energy exceeds the exact int64 dot and score range')
    costs = np.array(exact_costs, dtype=np.int64)
    dtype = next(t for t in (np.int8, np.int16, np.int32, np.int64)
                 if max_cost <= np.iinfo(t).max)
    table = np.empty((len(words), n, n), dtype=dtype)
    for j, word in enumerate(words):
        for s in range(n):
            table[j, s] = rotate(word, s)
    packed = np.packbits(table & 1, axis=2, bitorder='little')
    # Padding makes the last axis a complete sequence of 64-bit lanes.
    packed = np.pad(packed, ((0, 0), (0, 0), (0, (-packed.shape[2]) % 8)))
    parity = packed.view(np.uint64)
    output, labels = [], []
    counts = Counter()
    for i, a in enumerate(words):
        m = i + 1
        differing = np.bitwise_count(parity[:m] ^ parity[i, 0]).sum(axis=2)
        js, shifts = np.nonzero(differing <= cap)
        counts['relative_shifts'] += m * n
        counts['parity_survivors'] += len(js)
        if not len(js):
            continue
        products = (table[js, shifts] @ a.astype(dtype)).astype(np.int64)
        # Compute each signed squared distance from exact products.
        for sign in (-1, 1):
            distances = (costs[i] + costs[js]) + 2 * (sign * products)
            acceptable = np.flatnonzero((distances > 0) & (distances <= cap))
            counts['nonzero_signed_hits'] += len(acceptable)
            for z in acceptable:
                j, s = int(js[z]), int(shifts[z])
                word = a + sign * rotate(words[j], s)
                assert energy(word.tolist()) == int(distances[z])
                key = orbit_key(word)
                if key in seen:
                    continue
                seen.add(key)
                output.append(word)
                labels.append(dict(left=tags[i], right=tags[j], shift=s, sign=sign,
                                   energy=int(distances[z])))
    counts['distinct_new_orbits'] = len(output)
    counts['signed_tests_before_parity_filter'] = 2 * counts['relative_shifts']
    counts['rotations_and_parity_bytes'] = table.nbytes + parity.nbytes
    return output, labels, dict(counts)


def identify(word, prime, root, factor_all=True):
    coefficients = word.tolist()
    assert evaluate(coefficients, root, prime) == 0
    x = fmpz_poly([0, 1])
    norm = abs(int((x**len(word) + 1).resultant(fmpz_poly(coefficients))))
    assert norm % prime == 0
    factors = []
    cofactor = norm // prime
    simple = bool(fmpz(cofactor).is_prime())
    factorization = [(cofactor, 1)] if simple else []
    if factor_all and not simple:
        factorization = fmpz(cofactor).factor()
    for ell, exponent in factorization:
        ell = int(ell)
        field = fmpz_mod_poly_ctx(ell)
        gcd = (field.gen()**len(word) + 1).gcd(field(coefficients))
        roots = sorted(int(t) for t, _ in gcd.roots())
        assert all(evaluate(coefficients, t, ell) == 0 for t in roots)
        factors.append(dict(prime=ell, norm_exponent=int(exponent), roots=roots))
    return dict(energy=energy(coefficients), sparse=[(i, t) for i, t in enumerate(coefficients) if t],
                norm=norm, cofactor=cofactor, cofactor_is_prime=simple, foreign_factors=factors)


def two_round(n, prime, root):
    if n < 4 or n & (n-1) or not fmpz(prime).is_prime() or pow(root, n, prime) != prime-1:
        raise ValueError('expected a dyadic degree and a primitive order-2n root modulo an odd prime')
    start = perf_counter()
    seeds, sources, minima, cap, seed_cap = original_rows(n, prime, root)
    after_basis = perf_counter()
    result = dict(n=n, prime=prime, root=root, pivot_minima=minima, cap=cap,
                  seed_energy_cap=seed_cap, seed_orbits=len(seeds))
    seen = {orbit_key(word) for word in seeds}
    first, derivations, result['first_join'] = signed_join(seeds, sources, 2*cap, seen)
    after_first = perf_counter()
    hits, certificates, result['second_join'] = signed_join(
        seeds + first, sources + derivations, cap, set())
    # A first-level hit could fail to be a two-summand hit at the second level.
    hit_keys = {orbit_key(word) for word in hits}
    for word, label in zip(first, derivations):
        if energy(word.tolist()) <= cap and orbit_key(word) not in hit_keys:
            hits.append(word)
            certificates.append(label)
    after_second = perf_counter()
    result['outputs'] = [dict(**identify(word, prime, root), derivation=label)
                         for word, label in zip(hits, certificates)]
    if (n, prime, root) == (128, 5233184513, 3567123032):
        result['independent_lower_bound'] = certify_through_six(n, prime, root)
        assert minima == {'last': 8, 'first': 9}
        assert any(item['energy'] == 7 for item in result['outputs'])
    result['seconds'] = dict(bases=round(after_basis-start, 3),
                             first_join=round(after_first-after_basis, 3),
                             second_join=round(after_second-after_first, 3),
                             verification=round(perf_counter()-after_second, 3))
    return result



def rotated_parities(word):
    n = len(word)
    parity = word % 2  # Sign changes at wraparound leave these bits unchanged.
    cyclic = np.tile(parity, 2)
    slices = np.lib.stride_tricks.sliding_window_view(cyclic, n)[n:0:-1]
    packed = np.packbits(slices, axis=1, bitorder='little')
    return np.pad(packed, ((0, 0), (0, (-packed.shape[1]) % 8))).view(np.uint64)


def pivot_search(n, prime, root, schedule):
    if n < 4 or n & (n-1) or not fmpz(prime).is_prime() or pow(root, n, prime) != prime-1:
        raise ValueError('expected a dyadic degree and a primitive order-2n root modulo an odd prime')
    if schedule is None:
        schedule = [n-1, *range(n-1)]
    if any(not 0 <= j < n for j in schedule):
        raise ValueError('pivot outside the coefficient array')
    schedule = list(dict.fromkeys([n-1, *schedule]))
    start = perf_counter()
    words, tags, representatives, costs = [], [], set(), []
    seen_hits, hits, minima, skipped = set(), [], [], []
    counts = Counter()
    basis_seconds = 0.0
    parities = np.empty((0, n, (n+63)//64), dtype=np.uint64)
    cap = None
    success = False
    for pivot in schedule:
        basis_start = perf_counter()
        basis = pivot_rows(n, prime, root, pivot)
        energies = list(map(energy, basis))
        best = min(energies)
        minima.append((pivot, best))
        basis_seconds += perf_counter() - basis_start
        if cap is None:
            cap = best - 1
        if best <= cap:
            skipped.append(pivot)
            continue
        first_new, new_masks = len(words), []
        for row_index, (row, q) in enumerate(zip(basis, energies)):
            assert evaluate(row, root, prime) == 0
            if q >= 2**60:
                raise ValueError('anchor energy exceeds the exact int64 replay range')
            word = np.array(row, dtype=np.int64)
            key = orbit_key(word)
            if key in representatives:
                continue
            representatives.add(key)
            words.append(word)
            tags.append(dict(pivot=pivot, row=row_index, energy=q))
            costs.append(q)
            new_masks.append(rotated_parities(word))
        if new_masks:
            parities = np.concatenate((parities, new_masks))
        for i in range(first_new, len(words)):
            # Distinct source orbits; both signs and all relative shifts are tested.
            # Accumulate one 64-bit lane at a time to avoid a 3-D temporary.
            diff = np.zeros((i, n), dtype=np.min_scalar_type(n))
            for lane in range(parities.shape[2]):
                diff += np.bitwise_count(parities[:i, :, lane] ^ parities[i, 0, lane])
            js, shifts = np.nonzero(diff <= cap)
            counts['relative_shifts'] += i*n
            counts['parity_survivors'] += len(js)
            for j, shift in zip(js.tolist(), shifts.tolist()):
                b = rotate(words[j], shift)
                counts['exact_dot_products'] += 1
                dot = int(words[i] @ b)
                for sign in (-1, 1):
                    counts['signed_distances_evaluated'] += 1
                    cost = costs[i] + costs[j] + 2*sign*dot
                    if not 0 < cost <= cap:
                        continue
                    counts['signed_short_hits'] += 1
                    candidate = words[i] + sign*b
                    key = orbit_key(candidate)
                    if key in seen_hits:
                        continue
                    seen_hits.add(key)
                    assert energy(candidate.tolist()) == cost and evaluate(candidate.tolist(), root, prime) == 0
                    hit = identify(candidate, prime, root, factor_all=False)
                    hit.update(left=tags[i], right=tags[j], shift=shift, sign=sign)
                    hits.append(hit)
                    success = hit['cofactor_is_prime']
                    if success:
                        break
                if success:
                    break
            if success:
                break
        if success:
            break
    elapsed = perf_counter() - start
    result = dict(n=n, prime=prime, root=root, method='pivot-pairs', cap=cap,
                  visited_pivot_minima=minima, skipped_pivots=skipped, source_orbits=len(words),
                  counts=dict(counts), stored_parity_bytes=parities.nbytes,
                  stored_physical_bytes=sum(a.nbytes for a in words), outputs=hits,
                  prime_cofactor_found=success, seconds=dict(bases=round(basis_seconds, 3),
                  pairs_and_checks=round(elapsed-basis_seconds, 3)))
    if (n, prime, root) == (128, 5233184513, 3567123032) and hits:
        lower_start = perf_counter()
        result['independent_lower_bound'] = certify_through_six(n, prime, root)
        result['seconds']['lower_bound'] = round(perf_counter()-lower_start, 3)
        assert all(hit['energy'] == 7 for hit in hits)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, default=128)
    parser.add_argument('--p', type=int, default=5233184513)
    parser.add_argument('--root', type=int, default=3567123032)
    parser.add_argument('--method', choices=('pivot-pairs', 'two-round'), default='pivot-pairs')
    parser.add_argument('--pivots', type=int, nargs='+', help='limit the pivot scan; the last pivot sets the cap')
    args = parser.parse_args()
    if args.method == 'two-round' and args.pivots is not None:
        parser.error('--pivots applies to pivot-pairs only')
    record = (pivot_search(args.n, args.p, args.root, args.pivots) if args.method == 'pivot-pairs'
              else two_round(args.n, args.p, args.root))
    print(json.dumps(record, indent=2))
