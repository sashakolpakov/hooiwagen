"""Check four-square padding and a combined ordinary scalar theta coefficient.

Run with python3 experiments/one_place_exact_shell.py (standard library).
The source has two Gaussian tracks and one check at (17, 4).
"""

from collections import Counter
from itertools import product
from math import isqrt


def squared_norm(word):
    return sum(a * a for a in word)


def checked_value(word, weights, root, prime):
    return sum(w * (word[2 * i] + root * word[2 * i + 1])
               for i, w in enumerate(weights)) % prime


def theta_product_coefficient(factors, grade):
    series = [1] + [0] * grade
    for factor in factors:
        series = [
            sum(series[k - j] * factor[j] for j in range(k + 1))
            for k in range(grade + 1)
        ]
    return series[grade]


def run(cap, prime, root):
    old_prime, old_root = 17, 4
    assert prime != old_prime and root * root % prime == prime - 1
    assert old_root * old_root % old_prime == old_prime - 1
    orbit = 4
    anchor_scale = isqrt(cap) + 1
    grade = anchor_scale**2 + cap
    radius = isqrt(grade)
    box = product(range(-radius, radius + 1), repeat=4)
    ambient = [(v, squared_norm(v)) for v in box if squared_norm(v) <= grade]
    x_words = [
        (v, k, checked_value(v, (1, 2), root, prime)) for v, k in ambient
        if checked_value(v, (1, 3), old_root, old_prime) == 0
    ]
    z_words = [(k, checked_value(v, (5, 7), root, prime)) for v, k in ambient]
    z_grades = Counter(z_words)

    # Enumerate the actual padded population directly, with x nonzero.
    population = Counter(
        (sx + sz) % prime for _, kx, sx in x_words if 0 < kx <= cap
        for kz, sz in z_words if kx + kz == cap
    )
    source_count = sum(0 < kx <= cap for _, kx, _ in x_words)
    assert bool(population) == bool(source_count)

    # Enumerate the semiprime shell on all ambient coordinates, including
    # tuples failing the old check, without using the prime-filtered lists.
    modulus = old_prime * prime
    def crt(v, w):
        return v + old_prime * ((w - v) * pow(old_prime, -1, prime) % prime)

    combined_root = crt(old_root, root)
    combined_weights = (crt(1, 1), crt(3, 2), crt(0, 5), crt(0, 7))
    assert pow(combined_root, 2, modulus) == modulus - 1
    all_affine, pad_affine = Counter(), Counter()
    shell_words = {j: [v for v, k in ambient if k == j] for j in range(cap + 1)}
    for kx in range(cap + 1):
        for x in shell_words[kx]:
            for z in shell_words[cap - kx]:
                value = checked_value(x + z, combined_weights, combined_root, modulus)
                if value == crt(0, value % prime):
                    all_affine[value % prime] += 1
                    if not kx:
                        pad_affine[value % prime] += 1
    assert all(all_affine[b] - pad_affine[b] == population[b] for b in range(prime))

    # Independently construct four energy histograms, including all
    # zero-source words and every anchor allowed through the final shell.
    full_grades = Counter()
    for _, kx, sx in x_words:
        for (kz, sz), count in z_grades.items():
            if kx + kz <= grade:
                full_grades[kx + kz, (sx + sz) % prime] += count
    anchors = [
        (anchor_scale**2 * squared_norm(u), checked_value(u, (1,), root, prime))
        for u in product((-1, 0, 1), repeat=2)
        if anchor_scale**2 * squared_norm(u) <= grade
    ]
    observed, mixed_targets, background_targets = [], 0, 0
    for b in range(prime):
        factors = []
        for grades in (full_grades, z_grades):
            anchored = [
                sum(grades[k - cost, b * su % prime] for cost, su in anchors if cost <= k)
                for k in range(grade + 1)
            ]
            kernel = [grades[k, 0] for k in range(grade + 1)]
            factors.extend((anchored, kernel))
        a_full, h_full, a_pad, h_pad = [factor[grade] for factor in factors]
        difference = a_full - h_full - a_pad + h_pad
        assert difference == orbit * population[b]
        background_targets += a_pad > h_pad
        combined = theta_product_coefficient(factors, grade)
        mixed = combined - (a_full + h_full + a_pad + h_pad)
        assert mixed >= 0 and mixed % orbit**2 == 0
        mixed_targets += mixed > 0
        assert combined % orbit == 0
        bit = combined // orbit % 2
        assert bit == population[b] % 2
        observed.append(bit)
    print(f"T={cap}, grade={grade}, p={prime}: {source_count} source words, "
          f"{population.total()} nonzero-source padded pairs, "
          f"{sum(c == 1 for c in population.values())} singleton buckets, "
          f"{sum(observed)} odd buckets, {background_targets} padding-only buckets, "
          f"{mixed_targets} right sides with mixed direct-sum words")


if __name__ == "__main__":
    for cap in (1, 3, 6):
        run(cap, 37, 6)
    run(6, 101, 10)
