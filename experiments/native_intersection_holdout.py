"""Fixed eight-prime holdout for the degree-64 native intersection fold."""

from collections import Counter, defaultdict
from itertools import product

from flint import fmpq_poly, fmpz, fmpz_mod_poly_ctx
from native_intersection_fold import energy, grade_four, inverse, residue


def shell_counts(powers, prime):
    """Count signed supports through five by joining strictly ordered site sets."""
    counts = [0] * 6
    singles = Counter()
    pairs = Counter()
    pair_even_sites = defaultdict(set)
    splits = set()
    signs = (-1, 1)
    for j, value in enumerate(powers):
        # All prefix entries end at a site strictly before j.
        if j:
            last = powers[j-1]
            for s in signs:
                singles[s*last % prime] += 1
            for i, earlier in enumerate(powers[:j-1]):
                for s, t in product(signs, repeat=2):
                    key = (s*earlier+t*last) % prime
                    pairs[key] += 1
                    pair_even_sites[key].add(int(i % 2 == 0) + int((j-1) % 2 == 0))
        tail = powers[j+1:]
        for s in signs:
            key = -s * value
            counts[1] += int(key % prime == 0)
            counts[2] += singles[key % prime]
            counts[3] += pairs[key % prime]
            for k, next_value in enumerate(tail):
                for t in signs:
                    partial = key - t*next_value
                    pair_key = partial % prime
                    counts[4] += pairs[pair_key]
                    if pair_key in pair_even_sites:
                        tail_even = int(j % 2 == 0) + int((j+1+k) % 2 == 0)
                        for prefix_even in pair_even_sites[pair_key]:
                            even_sites = tail_even + prefix_even
                            splits.add(min(even_sites, 4-even_sites))
                    for final in tail[k+1:]:
                        counts[5] += pairs[(partial-final) % prime]
                        counts[5] += pairs[(partial+final) % prime]
    # The remaining physical words have a single magnitude-two digit.
    for i, value in enumerate(powers):
        for double in (-2*value, 2*value):
            counts[4] += int(double % prime == 0)
            for j, other in enumerate(powers):
                if i != j:
                    counts[5] += int((double + other) % prime == 0)
                    counts[5] += int((double - other) % prime == 0)
    return counts[1:], tuple(sorted(splits))


def run_input(prime, omega):
    x = fmpq_poly([0, 1])
    y = x**2
    modulus = x**64 + 1
    powers = [pow(omega, i, prime) for i in range(64)]
    even = powers[::2]
    slots = {-omega * (1-even[d]) % prime: d for d in range(1, 17)}
    assert len(slots) == 16
    inverses = {d: inverse(1-y**d, modulus) for d in slots.values()}
    anchors = []
    examined = 0
    for sites, values in grade_four(32):
        examined += 1
        key = residue(sites, values, even, prime)
        if key in slots:
            d = slots[key]
            anchor = x * (1-y**d)
            for i, value in zip(sites, values):
                anchor[2*i] = value
            assert energy(anchor) == 6 and int(anchor(omega)) % prime == 0
            anchors.append((d, anchor))
    assert examined == 575424

    keys = defaultdict(list)
    for i, (_, anchor) in enumerate(anchors):
        norm = int(anchor.resultant(modulus))
        odd_norm = norm // (norm & -norm)
        q, remainder = divmod(odd_norm, prime)
        assert remainder == 0
        if q == prime or not fmpz(q).is_prime():
            continue
        ctx = fmpz_mod_poly_ctx(q)
        t = ctx([0, 1])
        factor = ctx([int(a) for a in anchor]).gcd(t**64+1)
        assert factor.degree() == 1
        keys[q, -int(factor[0]) % q].append(i)
    repeated = [indices for indices in keys.values() if len(indices) >= 2]
    gated = {i for indices in repeated for i in indices}

    hits = set()
    physical = set()
    for i, (d, anchor) in enumerate(anchors):
        f = anchor * inverses[d] % modulus
        if f.denom() == 1 and 0 < energy(f) <= 4 and int(f(omega)) % prime == 0:
            hits.add(i)
            physical.add(tuple(int(a) for a in f))
    counts, splits = shell_counts(powers, prime)
    assert counts[:3] == [0, 0, 0]
    minimum = next(e for e, count in enumerate(counts, 1) if count)
    return (prime, omega, len(anchors), len(repeated), len(gated), len(hits & gated),
            len(hits), len(physical), counts[3], minimum, splits)


def main():
    expected = [
        (68737, 1846, 123, 2, 6, 2, 2, 1, 128, 4, (1,)),
        (68993, 1133, 146, 2, 4, 0, 0, 0, 0, 5, ()),
        (69761, 2815, 120, 0, 0, 0, 0, 0, 0, 5, ()),
        (70529, 1003, 120, 2, 4, 0, 0, 0, 128, 4, (2,)),
        (70657, 315, 129, 0, 0, 0, 0, 0, 0, 5, ()),
        (70913, 376, 127, 1, 2, 0, 0, 0, 128, 4, (1,)),
        (71809, 357, 125, 2, 6, 0, 0, 0, 128, 4, (2,)),
        (72577, 53, 139, 3, 6, 0, 0, 0, 0, 5, ()),
    ]
    print("p omega anchors repeated_keys gated_anchors gated_hits all_hits distinct_words "
          "shell4 minimum smaller_sides_at_four")
    prime = 67073
    for row in expected:
        prime += 128
        while not fmpz(prime).is_prime():
            prime += 128
        omega = next(i for i in range(2, prime) if pow(i, 64, prime) == prime - 1)
        result = run_input(prime, omega)
        assert result == row
        print(*result)


if __name__ == "__main__":
    main()
