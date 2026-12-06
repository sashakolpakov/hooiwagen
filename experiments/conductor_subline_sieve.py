"""Sieve all pairs of conductor sublines supported on four distinct native anchors."""

import argparse
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np
from two_anchor_subline_renewal import anchor_pool, determinant


def evaluations(anchors, root, modulus):
    powers = [pow(root, k, modulus) for k in range(32)]
    return np.array(
        [
            [sum(int(c) * p for c, p in zip(arm, powers)) % modulus for arm in v]
            for v in anchors
        ],
        dtype=np.int64,
    )


def local_forms(anchors, first, second, modulus, root):
    left = evaluations(anchors, root, modulus)
    right = evaluations(anchors, -root, modulus)
    a, b = left[first].T
    c, d = left[second].T
    a_bar, b_bar = right[first].T
    c_bar, d_bar = right[second].T
    # H(z,w) = A*z*w + B*z + C*w + D with z=x1/x0, w=tau(z).
    return tuple(
        row % modulus
        for row in (
            a * c_bar - c * a_bar,
            c * b_bar - a * d_bar,
            d * a_bar - b * c_bar,
            b * d_bar - d * b_bar,
        )
    )


def keep_pairs(i, other, forms, squares, modulus):
    a, b, c, d = forms
    leading = (a[i] * b[other] - b[i] * a[other]) % modulus
    middle = (
        a[i] * d[other] + c[i] * b[other] - d[i] * a[other] - b[i] * c[other]
    ) % modulus
    constant = (c[i] * d[other] - d[i] * c[other]) % modulus
    discriminant = (middle * middle - 4 * leading * constant) % modulus
    return other[squares[discriminant]]


def survivors(anchors, moduli=(257, 641, 1153), report=print):
    all_pairs = list(combinations(range(len(anchors)), 2))
    pairs = [(i, j) for i, j in all_pairs if determinant(anchors[i], anchors[j])]
    first, second = np.array(pairs, dtype=np.int64).T
    tests = []
    for modulus in moduli:
        root = next(k for k in range(2, modulus) if pow(k, 32, modulus) == modulus - 1)
        squares = np.zeros(modulus, dtype=bool)
        for k in range(modulus):
            squares[k * k % modulus] = True
        for exponent in range(1, 32, 2):
            forms = local_forms(
                anchors, first, second, modulus, pow(root, exponent, modulus)
            )
            tests.append((forms, squares, modulus))

    ids = np.arange(len(pairs))
    counts = [0] * (len(tests) + 1)
    for i, (v, w) in enumerate(pairs):
        other = ids[i + 1 :]
        outside = (
            (first[other] != v)
            & (first[other] != w)
            & (second[other] != v)
            & (second[other] != w)
        )
        other = other[outside]
        counts[0] += len(other)
        for depth, (forms, squares, modulus) in enumerate(tests, 1):
            if not len(other):
                break
            other = keep_pairs(i, other, forms, squares, modulus)
            counts[depth] += len(other)
        for j in other:
            yield v, w, *pairs[j]
    report(
        f"anchors {len(anchors)}, independent sublines {len(pairs)}/{len(all_pairs)}, "
        f"raw disjoint pairings {3 * comb(len(anchors), 4)}, regular trials {counts[0]}"
    )
    report(f"survivors after each auxiliary prime: {counts[16::16]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shortlist", type=Path)
    args = parser.parse_args()
    prime = 70657
    omega = next(k for k in range(2, prime) if pow(k, 64, prime) == prime - 1)
    anchors, _ = anchor_pool(prime, omega)
    with args.shortlist.open("w") as output:
        for indices in survivors(anchors):
            print(*indices, file=output)


if __name__ == "__main__":
    main()
