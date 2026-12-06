"""Exact opposite-child projection prices for the native priority-bucket replay.

Run python3 experiments/projected_priority_tower_seed.py (requires SymPy).
The source uses one LLL carrier and each prefix of its rotations. This small
replay tabulates all nonzero prime residues, then audits every hash and shift.
The independent full-ball search is used only to measure minimum probability.
"""

from itertools import product
from math import isqrt

from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

from native_full_lane_join import orbit_carrier
from priority_tower_seed import Child, exact_masses
from tower_seed import ball, energy, evaluate


def projected_prices(rows, prime, cap):
    """Minimum projected energy at each affordable residue, with integral image."""
    if not rows:
        return {r: 0 for r in range(1, prime)}, 0

    W = Matrix(rows)
    inverse_gram = (W * W.T).inv()
    image_inverse = hermite_normal_form(W).inv()
    bounds = [isqrt(cap * energy(row)) for row in rows]
    prices = {}
    wrap_tuples = 0
    for r in range(1, prime):
        ranges = []
        for row, bound in zip(rows, bounds):
            residue = row[0] * r % prime
            first = -bound + (residue + bound) % prime
            ranges.append(range(first, bound + 1, prime))
        for reading in product(*ranges):
            wrap_tuples += 1
            y = Matrix(reading)
            if any(not c.is_Integer for c in image_inverse * y):
                continue
            # This is the squared norm of the orthogonal projection of any
            # physical preimage. Each affordable projection obeys all bounds.
            value = (y.T * inverse_gram * y)[0]
            if value <= cap and (r not in prices or value < prices[r]):
                prices[r] = value
    return prices, wrap_tuples


def per_label_cost(child):
    costs = {}
    for value, r, _ in child.rows:
        costs[r] = min(costs.get(r, value), value)
    return costs


def priority_order(cost, own, opposite, complementary):
    scores = {}
    for r, value in cost.items():
        if r in opposite:
            scores[r] = (2 * value + opposite[r] - own[r]
                         if complementary else value + opposite[r])
    return sorted(scores, key=lambda r: (scores[r], r))


def main():
    n, prime, omega = 8, 337, 191
    cap = n
    half = n // 2
    half_root = omega**2 % prime
    right_scale = -omega % prime
    right_inverse = pow(right_scale, -1, prime)
    weights = tuple(pow(half_root, i, prime) for i in range(half))
    carrier = orbit_carrier(prime, weights)
    assert all(all((x - row[0] * w) % prime == 0 for x, w in zip(row, weights))
               for row in carrier)
    modulus = 1 << (4 * prime - 1).bit_length()
    left_cost = per_label_cost(Child(half, cap, prime, half_root, 1))
    right_cost = per_label_cost(Child(half, cap, prime, half_root, right_scale))

    # Construct every order before auditing the winning energy or labels.
    results = []
    print(f"native {(n, prime, omega)}, cap {cap}, carrier {carrier[0]}")
    for k in range(half + 1):
        left, tested = projected_prices(carrier[:k], prime, cap)
        right = {r: left[s] for r in range(1, prime) if (s := r * right_inverse % prime) in left}
        assert all(left[r] <= c for r, c in left_cost.items())
        assert all(right[r] <= c for r, c in right_cost.items())
        if k == half:
            assert left == left_cost and right == right_cost
        for complementary in (False, True):
            lo = priority_order(left_cost, left, right, complementary)
            ro = priority_order(right_cost, right, left, complementary)
            results.append((k, tested, complementary, lo, ro, exact_masses(lo, ro, modulus)))

    native = [x for x in ball(n, cap) if any(x) and evaluate(x, omega, prime) == 0]
    minimum = min(map(energy, native))
    words = [x for x in native if energy(x) == minimum]
    winning = {evaluate(x[::2], half_root, prime) for x in words}
    assert 0 not in winning and all(left_cost[r] + right_cost[r] == minimum for r in winning)
    print(f"physical audit: minimum {minimum}, {len(words)} words, {len(winning)} winning labels")
    for k, tested, complementary, lo, ro, masses in results:
        best_rank = min(max(lo.index(r), ro.index(r)) + 1 for r in winning)
        mass = sum(masses[r] for r in winning)
        mode = "complementary" if complementary else "opposite"
        print(f"k={k} {mode} wraps={tested} labels={len(lo)}/{len(ro)} "
              f"best_max_rank={best_rank} minimum_mass={mass} ({float(mass):.9f})")


if __name__ == "__main__":
    main()
