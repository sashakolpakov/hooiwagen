"""Recover bounded nonuniform labels by Gram projections on a large shear."""
from itertools import combinations, product
from math import isqrt

import sympy as sp

from check import solve_labels, switching


def projected_labels(inverse, cap, wide, known, labels, limit):
    kjj = inverse[known, known]
    slope = inverse[wide, known] / kjj
    variance = inverse[wide, wide] - slope**2 * kjj
    if (2 * isqrt(int(cap * variance)) + 3) * len(labels) > limit:
        return None
    candidates = set()
    for t in labels:
        squared = (cap - t*t / kjj) * variance
        if squared < 0:
            continue
        center = slope * t
        radius = isqrt(int(squared)) + 1
        start = int(sp.floor(center))
        for x in range(start - radius, start + radius + 2):
            if (x - center)**2 <= squared:
                candidates.add(x)
    return sorted(candidates)


def solve(gram):
    cap = min(gram.diagonal())
    inverse = gram.inv()
    radii = [isqrt(int(cap * d)) for d in inverse.diagonal()]
    labels = {i: list(range(-r, r+1)) for i, r in enumerate(radii) if r <= 8}
    for i in range(gram.rows):
        if i not in labels:
            for j in list(labels):
                candidate = projected_labels(inverse, cap, i, j, labels[j], 256)
                if candidate is not None:
                    labels[i] = candidate
                    break
        assert i in labels
    for pins in combinations(range(gram.rows), 1):
        signs = switching(gram, pins)
        if signs is not None:
            break
    assert signs is not None
    free = {i: sorted(signs[i]*v for v in labels[i]) for i in signs}
    best = (int(cap), tuple([1] + [0] * (gram.rows - 1)))
    cuts = 0
    for pval in labels[pins[0]]:
        choices = [free] if pval else [
            {**free, i: [v for v in values if v*direction >= 1]}
            for i, values in free.items() for direction in (-1, 1)]
        for domain in choices:
            if all(domain.values()):
                best = min(best, solve_labels(gram, {pins[0]: pval}, signs, domain))
                cuts += 1
    print(f"incumbent {cap}, maximum numerical coordinate radius {max(radii)}")
    print(f"individual alphabet sizes {[len(labels[i]) for i in range(gram.rows)]}")
    print(f"pin {pins}, exact cuts {cuts}, cost {best[0]}, physical word {best[1]}")
    return best


def main():
    n, m = 4, 2**70 + 1
    identity = sp.eye(n)
    shift = sp.zeros(n)
    for j in range(n - 1):
        shift[j+1, j] = 1
    shift[0, n-1] = -1
    h = 3*identity - shift - shift.T
    linear = (3*identity).row_join(-(3*m+1)*identity)
    gram = linear.T * linear + sp.diag(sp.zeros(n), h)
    mark = sp.diag(shift, shift)
    assert mark.T*gram*mark == gram
    best, word = solve(gram)
    # For y != 0, b=x-My ranges over Z^n and is optimized by rounding y/3.
    # For y=0 require b!=0. The source bound h >= I implies |y_i|<=3.
    reference, ties = 9, 2*n
    for y in product(range(-3, 4), repeat=n):
        if not any(y):
            continue
        yvec = sp.Matrix(y)
        b = sp.Matrix([(t+1)//3 for t in y])
        cost = int((3*b - yvec).dot(3*b - yvec) + (yvec.T*h*yvec)[0])
        if cost < reference:
            reference, ties = cost, 0
        ties += int(cost == reference)
    assert best == reference == 4 and ties == 2*n and max(map(abs, word)) == m
    print(f"independent grade {reference}, signed ties {ties}, y assignments {7**n}")


if __name__ == "__main__":
    main()
