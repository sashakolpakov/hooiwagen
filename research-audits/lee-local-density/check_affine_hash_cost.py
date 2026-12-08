"""Count auxiliary competitors for the existing weight-four Lee coset."""

import json
from collections import defaultdict
from itertools import combinations


def binary_fiber():
    n, prime = 128, 257
    first = [pow(3, i, prime) for i in range(n)]
    third = [pow(3, 3 * i, prime) for i in range(n)]
    pairs = defaultdict(list)
    for i, j in combinations(range(n), 2):
        key = ((first[i] + first[j]) % prime, (third[i] + third[j]) % prime)
        pairs[key].append((i, j))
    family = set()
    for (a, b), left in pairs.items():
        right = pairs.get(((40 - a) % prime, (137 - b) % prime), ())
        for i, j in left:
            for k, ell in right:
                if j < k:
                    family.add(sum(1 << t for t in (i, j, k, ell)))
    assert len(family) == 169
    return sorted(family)


def evaluate(bits, powers):
    total = 0
    while bits:
        low = bits & -bits
        total += powers[low.bit_length() - 1]
        bits ^= low
    return total % 257


def difference_energy(x, y):
    pos, neg = x
    plus, minus = y
    product = ((pos & plus).bit_count() + (neg & minus).bit_count()
               - (pos & minus).bit_count() - (neg & plus).bit_count())
    return (pos | neg).bit_count() + (plus | minus).bit_count() - 2 * product


def main():
    family = binary_fiber()
    powers = [pow(3, 5 * i, 257) for i in range(128)]
    labels = {x: evaluate(x, powers) for x in family}
    difference_buckets = defaultdict(set)
    digit_bucket_sizes = defaultdict(int)
    for x in family:
        for y in family:
            difference_buckets[(labels[x] - labels[y]) % 257].add((x & ~y, y & ~x))
            digit_bucket_sizes[(2 * labels[x] + labels[y]) % 257] += 1
    largest = max(difference_buckets.values(), key=len)
    # Fixing one member makes its differences pairwise distinct. Zero is omitted.
    base = min(largest)
    energies = sorted(difference_energy(z, base) for z in largest if z != base)
    native_checks = [[pow(3, exponent * i, 257) for i in range(128)]
                     for exponent in (1, 3)]
    for pos, neg in largest:
        assert (evaluate(pos, powers) - evaluate(neg, powers)
                - evaluate(base[0], powers) + evaluate(base[1], powers)) % 257 == 0
        for native in native_checks:
            assert (evaluate(pos, native) - evaluate(neg, native)) % 257 == 0
    print(json.dumps({
        "family": len(family),
        "target_modulus": 257,
        "occupied_labels": len(set(labels.values())),
        "distinct_differences": sum(map(len, difference_buckets.values())),
        "largest_difference_bucket": len(largest),
        "distinct_nonzero_competitors_through_16": sum(e <= 16 for e in energies),
        "smallest_competitor_from_selected_base": min(energies),
        "largest_base_two_digit_bucket": max(digit_bucket_sizes.values()),
    }, indent=2))


if __name__ == "__main__":
    main()
