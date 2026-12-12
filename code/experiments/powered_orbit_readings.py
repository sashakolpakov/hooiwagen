"""Input-priced scalar masks of (x/pi^w)^16 for the n=8, p=337 native ideal.

On this small fixture the mask oracle scans the complete certified basis box.
It retains projected energy moments at a single mask, never a full tag table.
The final primitive-tag inversion uses simple-root Hensel lifting.
"""

from collections import Counter
from itertools import product

import numpy as np
from flint import fmpq_mat, fmpz_mat

from absolute_affine_tower import Place, conjugate, multiply, norm, shell
from native_joint_trit_grams import BASE, CAP, GRAM, N, OMEGA, P, passes


F = N // 2
ONE = (1,) + (0,) * (F - 1)
MASKS = [
    b for b in product(range(3), repeat=F) if next((v for v in b if v), 0) == 1
]
DIGITS = list(product(range(3), repeat=F))


def native(x):
    return sum(c * pow(OMEGA, i, P) for i, c in enumerate(x)) % P == 0


def ring_mul(a, b, place):
    tmp = [0] * (2 * F - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            tmp[i+j] += u * v
    # Place uses Y^f = 1 - c Y^(f/2).
    for k in range(2 * F - 2, F - 1, -1):
        tmp[k-F] += tmp[k]
        tmp[k-F//2] -= place.c * tmp[k]
    return tuple(v % place.mod for v in tmp[:F])


def ring_power(a, n, place):
    val = ONE
    while n:
        if n & 1:
            val = ring_mul(a, val, place)
        a = ring_mul(a, a, place)
        n //= 2
    return val


def inspection_box(place, work):
    assert abs(int(fmpz_mat(BASE.tolist()).det())) == P
    assert all(native(row) for row in BASE.tolist())
    inv = fmpq_mat(GRAM.tolist()).inv()
    assert max(inv[i, i] for i in range(N)) * CAP < 4
    pi = Place(N, 1).pi_power
    pi_bar = conjugate(pi)
    # Each returned row holds energy, valuation, and coefficients of the
    # penultimate power. The last square is contracted with each separate mask.
    words = np.asarray(list(product((-1, 0, 1), repeat=N)), dtype=int) @ BASE
    records = []
    for row in words:
        x = tuple(map(int, row))
        energy = norm(x)
        work["basis-box records"] += 1
        if not energy:
            continue
        w = 0
        v = x
        while True:
            u = place.label(v)
            if any(y % 3 for y in u):
                break
            nums = multiply(v, pi_bar)
            assert all(y % 3 == 0 for y in nums)
            v = tuple(y // 3 for y in nums)
            w += 1
        if 3**w > CAP:
            work["valuation beyond affordable cap"] += 1
            continue
        assert 3**w * norm(v) == energy
        penultimate = ring_power(u, N, place)
        records.append((energy, w, penultimate))
    return records, pi


def acquire_masks(place, records, degree, work):
    powers = np.asarray([r[2] for r in records], dtype=int)
    energies = np.asarray([r[0] for r in records], dtype=int)
    valuations = np.asarray([r[1] for r in records], dtype=int)
    # This integral progression guard is shared by all projected targets.
    # Every word of grade e is in the E=e mod Q bin, at all orientations.
    arms = {(e, w): [] for e in range(1, CAP + 1)
            for w in range(2) if e % (3**w) == 0}
    count_only = {key: [] for key in arms}
    unmasked = {}
    for beta in MASKS:
        pairing = [sum(a*b for a, b in zip(beta, v)) % place.mod
                   for v in place.basis]
        form = np.asarray([[pairing[i+j] for j in range(F)] for i in range(F)])
        readings = np.einsum("ni,ij,nj->n", powers, form, powers) % place.mod
        work["projected scalar record evaluations"] += len(records)
        for (e, w), lists in arms.items():
            inside = (valuations == w) & (energies % place.mod == e)
            values = readings[inside]
            # In this fixture energies stay small enough for exact int64 sums.
            excess = (energies[inside] - e) // place.mod
            assert not len(excess) or (len(excess) * int(max(excess))**(2*degree)
                                       < 2**63)
            moments = np.zeros((place.mod, 2*degree + 1), dtype=np.int64)
            for j in range(2*degree + 1):
                np.add.at(moments[:, j], values, excess**j)
            good = set()
            sufficient_population = set()
            for symbol, row in enumerate(moments):
                work["scalar-bin mass tests"] += 1
                if row[0] < 2*N:
                    continue
                sufficient_population.add(symbol)
                work["exact moment PSD tests"] += 1
                if passes(row, 0, degree, 2*N):
                    good.add(symbol)
            lists.append(good)
            count_only[e, w].append(sufficient_population)
            if (e, w) not in unmasked:
                pooled = moments.sum(axis=0)
                unmasked[e, w] = (int(pooled[0]), passes(pooled, 0, degree, 2*N))
    return arms, count_only, unmasked


def projected(tag, beta, modulus):
    return sum(a*b for a, b in zip(tag, beta)) % modulus


def tag_candidates(mask_lists, places, base_roots, work):
    prefixes = [()]
    widths = []
    for place in places:
        previous = place.mod // 3
        allowed = [{s % place.mod for s in ls} for ls in mask_lists]
        if previous == 1:
            next_readings = iter(base_roots)
        else:
            next_readings = (tuple(a + previous*b for a, b in zip(u, delta))
                             for u in prefixes for delta in DIGITS)
        keep = []
        for u in next_readings:
            work["candidate tag prefixes"] += 1
            for beta, vals in zip(MASKS, allowed, strict=True):
                work["scalar prefix lookups"] += 1
                if projected(u, beta, place.mod) not in vals:
                    break
            else:
                keep.append(u)
        prefixes = keep
        widths.append(len(keep))
    return prefixes, widths


def hensel_roots(tag, places, base_roots, work):
    residue = tuple(v % 3 for v in tag)
    for seed in base_roots[residue]:
        root = seed
        deriv = tuple((2 * N * x) % 3 for x in ring_power(seed, 2*N-1, places[0]))
        inv = ring_power(deriv, 3**F - 2, places[0])
        assert ring_mul(deriv, inv, places[0]) == ONE
        for place in places[1:]:
            old = place.mod // 3
            val = ring_power(root, 2*N, place)
            assert all((a - b) % old == 0 for a, b in zip(tag, val))
            err = tuple(((a-b)//old) % 3 for a, b in zip(tag, val))
            delta = ring_mul(err, inv, places[0])
            root = tuple(a + old*b for a, b in zip(root, delta))
            assert ring_power(root, 2*N, place) == tuple(a % place.mod for a in tag)
            work["simple-root digit lifts"] += 1
        yield root


def main():
    t = 1
    while 3**t <= 4*CAP:
        t += 1
    places = [Place(N, j) for j in range(1, t+1)]
    place = places[-1]
    work = Counter()
    records, pi = inspection_box(place, work)
    base_roots = {}
    for root in DIGITS:
        if any(root):
            base_roots.setdefault(ring_power(root, 2*N, places[0]), []).append(root)
            work["nonzero base-field tests"] += 1
    assert all(len(v) == 2*N for v in base_roots.values())
    degree = 2
    masks, count_only, unmasked = acquire_masks(place, records, degree, work)
    all_tags = {}
    control_work = Counter()
    for (e, w), lists in masks.items():
        candidates, widths = tag_candidates(lists, places, base_roots, work)
        count_candidates, count_widths = tag_candidates(
            count_only[e, w], places, base_roots, control_work)
        assert set(candidates) <= set(count_candidates)
        print(f"grade={e} w={w} scalar-list range={min(map(len,lists))}..{max(map(len,lists))}"
              f" prefix widths={widths} count-only widths={count_widths}"
              f" unmasked population/pass={unmasked[e,w]}")
        all_tags[e, w] = candidates
    # Finish the entire input-priced catalogue before seeking a native root.
    hits = {e: set() for e in range(1, CAP+1)}
    for (e, w), tags in all_tags.items():
        for tag in tags:
            accepted = set()
            for r in hensel_roots(tag, places, base_roots, work):
                v = place.decode(r)
                work["orthogonal word decodes"] += 1
                if norm(v) * 3**w != e:
                    continue
                x = v if not w else multiply(v, pi)
                if native(x):
                    assert norm(x) == e
                    accepted.add(x)
            hits[e].update(accepted)
            print(f"full candidate at grade {e}, w={w}, tag={tag}, native roots={len(accepted)}")
    oracle = 0
    for e, words in hits.items():
        level = shell(N, e)
        oracle += len(level)
        assert {x for x in level if native(x)} == words
    print(f"Q={place.mod}, degree={degree}, {len(MASKS)} independent scalar-mask tables;"
          f" actual grade counts={[len(s) for s in hits.values()]}")
    print("count-only control shared the same scalar tables; extra work", dict(control_work))
    print("charges", dict(sorted(work.items())), "audit original words", oracle)


if __name__ == "__main__":
    main()
