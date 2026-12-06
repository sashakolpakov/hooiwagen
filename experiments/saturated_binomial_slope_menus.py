"""Audit full auxiliary slope menus on a certified original minimum shell."""

from collections import Counter
from itertools import product
from random import Random

import numpy as np
from congruence_dither_anchors import dot, energy, native_rows
from flint import fmpz
from native_support_sphere import sphere


def raw_bin_bound_controls():
    rng = Random(20481)
    for modulus in range(2, 15):
        for _ in range(15):
            weights = [rng.randrange(modulus) for _ in range(rng.randrange(9))]
            selected_support = {0}
            selected = 0
            for a in weights:
                extended = selected_support | {(r + a) % modulus for r in selected_support}
                if extended != selected_support:
                    selected += 1
                    selected_support = extended
            counts = Counter(dot(weights, x) % modulus for x in product((0, 1), repeat=len(weights)))
            assert set(counts) == selected_support and selected <= modulus - 1
            assert min(counts.values()) >= 1 << (len(weights) - selected)


def exact_cube(word, free):
    addresses = np.arange(1 << len(free), dtype=np.int64)[:, None]
    signs = ((addresses >> np.arange(len(free))) & 1) * 2 - 1
    fixed = np.array(word, dtype=np.int64)
    fixed[list(free)] = 0
    cube = np.tile(fixed, (len(signs), 1))
    cube[:, list(free)] = signs
    return cube


def raw_masks(cube, word, prime, omega, multipliers, moduli):
    n = len(word)
    result = {}
    for scale in multipliers:
        weights = [(scale * pow(omega, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)]
        target = dot(weights, word)
        assert target % prime == 0
        difference = cube @ np.array(weights, dtype=np.int64) - target
        for modulus in moduli:
            result[scale, modulus] = difference % modulus == 0
    return result


def slopes(cube, ell, alpha):
    powers = np.array([[pow(alpha, j * e, ell) for e in (1, 5, -3)] for j in range(cube.shape[1])])
    a, b, c = (cube @ powers).T % ell
    denom = b * c % ell
    inverse = np.array([0] + [pow(j, -1, ell) for j in range(1, ell)])
    # -1 represents a zero pair, and ell represents the point at infinity.
    return np.where(denom, a * a * inverse[denom] % ell, np.where(a, ell, -1))


def main():
    raw_bin_bound_controls()
    n, prime, omega = 16, 1339595329, 883076943
    assert fmpz(prime).is_prime() and pow(omega, n, prime) == prime - 1
    powers = [pow(omega, i, prime) for i in range(n)]
    word = (1, -1, -1, 1, 1, -1, -1, 1, -1, 1, 0, -1, -1, -1, -1, -1)
    cap = energy(word)
    assert cap == 15 and dot(powers, word) % prime == 0
    shorter, nodes, aborted = sphere(native_rows(prime, powers), cap - 1, 100_000)
    assert shorter is None and not aborted and nodes == 77

    free = tuple(i for i, digit in enumerate(word) if abs(digit) == 1 and i != 0)
    cube = exact_cube(word, free)
    assert len(cube) == 16384 and np.all(np.sum(cube * cube, axis=1) == cap)
    multipliers = (1, 2, 3, 5, 7)
    tested_moduli = {97: (2, 3, 5, 7, 11, 13, 17, 19), 193: (2, 3, 5, 7), 257: (2, 3, 5)}
    masks = raw_masks(cube, word, prime, omega, multipliers, tested_moduli[97])
    total = 0
    for ell, moduli in tested_moduli.items():
        alpha = next(a for a in range(2, ell) if pow(a, n, ell) == ell - 1)
        for j in range(n):
            values = slopes(cube, ell, pow(alpha, 2 * j + 1, ell))
            for key in product(multipliers, moduli):
                menu = set(np.unique(values[masks[key]])) - {-1}
                assert menu == set(range(ell + 1))
                total += 1
    assert total == 1200
    print(f"certified n={n} p={prime} omega={omega} minimum={cap} with {nodes} lower-grade nodes")
    print(f"{len(free)} free unit signs, {len(cube)} exact-grade words, {total} full projective menus")


if __name__ == "__main__":
    main()
