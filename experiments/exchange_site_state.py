"""Four-dimensional site exchange on a dense original input. No minimum supplied."""

from collections import Counter
from itertools import product
from math import factorial, prod

from exchange_fiber_state import add_scaled, gauss_reduce, norm, translated_cvp


ZERO = (0, 0, 0, 0)


def scale(k, v):
    return tuple(k * x for x in v)


def delta(v):
    return add_scaled(v[2:], -1, v[:2])


def total(v):
    return add_scaled(v[2:], 1, v[:2])


def site_energy(v, p):
    return norm(delta(v)) + p * norm(total(v))


def nearest_residue(residue, modulus, numerator, denominator):
    # Choose z congruent to residue by minimizing |denominator*z-numerator|.
    lower = (numerator - denominator * residue) // (denominator * modulus)
    choices = [residue + modulus * k for k in (lower, lower + 1)]
    best = min(abs(denominator * z - numerator) for z in choices)
    return [z for z in choices if abs(denominator * z - numerator) == best]


def dictionary(p, base):
    u, v = base
    best = {}
    ties = {}
    for a, b in product(range(4), repeat=2):
        offset = add_scaled(scale(a, u), b, v)
        for d in translated_cvp(offset, scale(4, u), scale(4, v)):
            for x_parity in product(range(2), repeat=2):
                key = (a % 2, b % 2) + x_parity
                options = [nearest_residue(2 * e + z, 4, 0, 1)
                           for e, z in zip(x_parity, d)]
                for s in product(*options):
                    x = tuple((sj - dj) // 2 for sj, dj in zip(s, d))
                    word = x + add_scaled(x, 1, d)
                    value = site_energy(word, p)
                    if key not in best or value < best[key]:
                        best[key] = value
                        ties[key] = set()
                    if value == best[key]:
                        ties[key].add(word)
    assert len(ties) == 16
    return set.union(*ties.values())


def solve_site_pattern(offsets, base, shear):
    size = len(offsets)
    sum_delta = tuple(map(sum, zip(*(delta(v) for v in offsets))))
    sum_total = tuple(map(sum, zip(*(total(v) for v in offsets))))
    u, v = base
    for a, b in product(range(2), repeat=2):
        d_seed = add_scaled(scale(a, u), b, v)
        shifted = add_scaled(sum_delta, size, d_seed)
        best_delta = translated_cvp(shifted, scale(2 * size, u), scale(2 * size, v))
        choices = [nearest_residue(z, 2, -total_offset, size)
                   for z, total_offset in zip(d_seed, sum_total)]
        for opt, s in product(best_delta, product(*choices)):
            d = tuple((z - shift) // size for z, shift in zip(opt, sum_delta))
            # opt is the aggregate difference of all physical sites.
            x = tuple((sj - dj) // 2 - shear * z for sj, dj, z in zip(s, d, opt))
            constant = x + add_scaled(x, 1, d)
            yield tuple(add_scaled(w, 1, constant) for w in offsets)


def physical_price(words, p, root, shear):
    assert all((d[0] + root * d[1]) % p == 0 for d in map(delta, words))
    aggregate = tuple(map(sum, zip(*(delta(w) for w in words))))
    return sum(p * norm(add_scaled(total(w), 2 * shear, aggregate)) + norm(delta(w))
               for w in words)


def multinomial(counts):
    return factorial(sum(counts.values())) // prod(factorial(n) for n in counts.values())


def unrank_multiset(sorted_words, rank):
    counts = Counter(sorted_words)
    result = []
    for _ in sorted_words:
        for word in sorted(counts):
            if not counts[word]:
                continue
            counts[word] -= 1
            size = multinomial(counts)
            if rank < size:
                result.append(word)
                break
            rank -= size
            counts[word] += 1
        else:
            raise ValueError("multiset rank outside range")
    return tuple(result)


def rank_multiset(words):
    counts = Counter(words)
    rank = 0
    for word in words:
        for candidate in sorted(counts):
            if candidate >= word:
                break
            if counts[candidate]:
                counts[candidate] -= 1
                rank += multinomial(counts)
                counts[candidate] += 1
        counts[word] -= 1
    return rank


def run(size, p, root, shear):
    u, v, _ = gauss_reduce((p, 0), (-root, 1))
    differences = dictionary(p, (u, v))
    cap = 4 * p  # x=y=1 at one site.
    atoms = sorted(w for w in differences if w >= ZERO and site_energy(w, p) <= 2 * cap)
    least = min(site_energy(w, p) for w in differences if w != ZERO)
    assert size * least > cap
    best = cap
    winning = set()
    stats = Counter({"difference dictionary": len(differences), "allowed offsets": len(atoms)})

    def consider(words):
        nonlocal best
        value = physical_price(words, p, root, shear)
        if value < best:
            winning.clear()
            best = value
        if value == best:
            winning.add(tuple(sorted(words)))

    for w in differences:
        if site_energy(w, p) == least:
            consider((w, scale(-1, w)) + (ZERO,) * (size - 2))

    def visit(offsets, start, pairs):
        if len(offsets) == size:
            if offsets[-1] == ZERO:
                return  # The homogeneous nonzero price is size * least.
            stats["fixed-pattern prices"] += 1
            for words in solve_site_pattern(offsets, (u, v), shear):
                stats["physical prices"] += 1
                consider(words)
            return
        for i in range(start, len(atoms)):
            w = atoms[i]
            new_diffs = [add_scaled(w, -1, old) for old in offsets]
            if not all(d in differences for d in new_diffs):
                continue
            new_pairs = pairs + sum(site_energy(d, p) for d in new_diffs)
            if new_pairs <= size * best:
                visit(offsets + (w,), i, new_pairs)

    visit((ZERO,), 0, 0)
    state = set()
    for pattern in sorted(winning):
        for r in range(multinomial(Counter(pattern))):
            words = unrank_multiset(pattern, r)
            assert rank_multiset(words) == r and words not in state
            state.add(words)
    for words in state:
        assert all(w != ZERO for w in words)
        assert physical_price(words, p, root, shear) == best
    # Independent analytic audit via the integral inverse shear.
    assert best == 2 * p and len(state) == 8 * size
    for words in state:
        aggregate = tuple(map(sum, zip(*(delta(w) for w in words))))
        images = [add_scaled(w, shear, aggregate + aggregate) for w in words]
        assert sum(w != ZERO for w in images) == 1
        assert sum(site_energy(w, p) for w in images) == 2 * p
    print("Sites:", size, "prime bits:", p.bit_length(), "shear bits:", shear.bit_length())
    print("Minimum:", best, "physical states:", len(state), "occupied sites:", size)
    print("Exact search counts:", dict(stats))


if __name__ == "__main__":
    p = 2**255 - 19
    for size in (4, 8):
        run(size, p, pow(2, (p - 1) // 4, p), 2**80 + 1)
