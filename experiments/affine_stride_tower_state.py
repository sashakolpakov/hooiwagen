"""Prepare the native root label set and price its fibers to integer leaves.

Every affine junction reuses rotation-closed projected child tables. The only
exact base case is one integer congruence. Optional parent-ball enumeration
audits the answer after the physical state and pure-branch price are fixed.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import isqrt

from joint_stride_window_state import (
    acquire_rows, centered, child_windows, energy, evaluate, integer_ball,
    interleave, is_odd_prime, kernel_incumbent, orbit_carrier, prefix_count, unrank,
)


def rotate(word, steps):
    for _ in range(steps):
        word = (-word[-1],) + word[:-1]
    return word


def choose(best, candidate):
    if candidate is None:
        return best
    if best is None or (energy(candidate), candidate) < (energy(best), best):
        return candidate
    return best


def run(n, p, omega, audit):
    if n < 4 or n & (n - 1) or not is_odd_prime(p) or pow(omega, n, p) != p - 1:
        raise ValueError("expected a dyadic degree and a primitive 2n-th root at an odd prime")
    weights = [pow(omega, j, p) for j in range(n)]
    cap = energy(kernel_incumbent(p, weights))
    table_work = Counter()
    calls = Counter()
    empty_calls = Counter()
    split_work = Counter()

    def root(d):
        return pow(omega, n // d, p)

    @lru_cache(None)
    def representative(d, residue):
        xi = root(d)
        images = [residue * pow(xi, k, p) % p for k in range(2 * d)]
        index = images.index(min(images))
        return images[index], -index % (2 * d)

    @lru_cache(None)
    def schedule(d):
        rows = orbit_carrier(p, [pow(root(d), j, p) for j in range(d)])
        inverse = pow(rows[0][0], -1, p)
        return inverse, [(row, row[0] * inverse % p) for row in rows]

    @lru_cache(None)
    def core(d, budget):
        table_work["child tables"] += 1
        if budget == 0:
            return {0}
        if d == 1:
            radius = isqrt(budget)
            table_work["scalar offsets"] += 2 * radius + 1
            return {x % p for x in range(-radius, radius + 1)}
        inverse, rows = schedule(d)
        raw = acquire_rows(rows, p, budget, table_work, bounded_sections=True)
        allowed = {0}
        for window in child_windows(raw, inverse, p, table_work):
            size = prefix_count(window.terms, window.last)
            table_work["child offsets unranked"] += size
            for rank in range(size):
                offset = unrank(window.terms, window.last, rank, table_work)
                allowed.add(window.label(offset, p))
        powers = {x: pow(x, 2 * d, p) for x in allowed if x}
        table_work["power labels computed"] += len(powers)
        sizes = Counter(powers.values())
        return {0} | {x for x, key in powers.items() if sizes[key] == 2 * d}

    def splits(d, target, budget, mixed_only):
        """Enumerate the smaller of the two explicit cores at each budget."""
        xi = root(d)
        inverse = pow(xi, -1, p)
        result = defaultdict(list)
        budgets = range(1, budget) if mixed_only else range(budget + 1)
        for e in budgets:
            left = core(d // 2, e)
            right = core(d // 2, budget - e)
            if len(left) <= len(right):
                split_work["shifted set lookups"] += len(left)
                matches = [x for x in left if (target - x) * inverse % p in right]
            else:
                split_work["shifted set lookups"] += len(right)
                shifted = ((target - xi * y) % p for y in right)
                matches = [x for x in shifted if x in left]
            for x in matches:
                if x or target:
                    result[x].append(e)
        return result

    def solve(d, target, budget, nonzero=False):
        rep, steps = representative(d, target)
        word = canonical_solve(d, rep, budget, nonzero)
        return rotate(word, steps) if word is not None else None

    def price_pair(d, target, x, budget, e):
        y = (target - x) * pow(root(d), -1, p) % p
        left = solve(d // 2, x, e)
        right = solve(d // 2, y, budget - e)
        split_work["budget pairs priced"] += 1
        if left is None or right is None:
            return None
        word = tuple(interleave(left, right))
        assert evaluate(word, root(d), p) == target and energy(word) <= budget
        return word

    @lru_cache(None)
    def canonical_solve(d, target, budget, nonzero):
        calls[d] += 1
        if not target and not nonzero:
            return (0,) * d
        if d == 1:
            value = centered(target, p) if target else p
            best = (value,) if value * value <= budget else None
        else:
            best = None
            if not target:
                pure = solve(d // 2, 0, budget, nonzero=True)
                if pure is not None:
                    best = tuple(interleave(pure, (0,) * (d // 2)))
            by_label = splits(d, target, budget, mixed_only=not target)
            seen = set()
            for x in sorted(by_label):
                y = (target - x) * pow(root(d), -1, p) % p
                pair = (representative(d // 2, x)[0], representative(d // 2, y)[0])
                for e in by_label[x]:
                    key = (*pair, e)
                    if key not in seen:
                        seen.add(key)
                        best = choose(best, price_pair(d, target, x, budget, e))
        if best is None:
            empty_calls[d] += 1
        return best

    # This state domain uses only projected windows and the input cap.
    root_splits = splits(n, 0, cap, mixed_only=True)
    labels = set(root_splits)
    orbits = defaultdict(list)
    for r in labels:
        # Multiplication by X sends the native even label to -omega*r.
        orbit = [r * pow(-omega, k, p) % p for k in range(2 * n)]
        orbits[min(orbit)].append(r)
    assert all(len(group) == 2 * n for group in orbits.values())
    print(f"input {(n, p, omega)}, cap {cap}, uniform mixed state on {len(labels)} "
          f"labels in {len(orbits)} orbits before exact child solves")

    energies = Counter()
    mixed_best = None
    for r in sorted(orbits):
        best = None
        for e in root_splits[r]:
            best = choose(best, price_pair(n, 0, r, cap, e))
        mixed_best = choose(mixed_best, best)
        if best is None:
            best = (centered(r, p), centered(-r * pow(omega, -1, p), p)) + (0,) * (n - 2)
            assert energy(best) > cap
        # The inverse of the physical map reads the even label from each word.
        for k in range(2 * n):
            word = rotate(best, k)
            assert evaluate(word, omega, p) == 0 and any(word)
            assert evaluate(word[::2], omega * omega, p) == r * pow(-omega, k, p) % p
            energies[energy(word)] += 1
    pure = solve(n // 2, 0, cap, nonzero=True)
    pure_word = None if pure is None else tuple(interleave(pure, (0,) * (n // 2)))
    winner = choose(pure_word, mixed_best)
    assert winner is not None and any(winner) and evaluate(winner, omega, p) == 0
    spectrum = [(q, Fraction(count, len(labels))) for q, count in sorted(energies.items())]
    print(f"certified minimum {energy(winner)}, witness {winner}, uniform mixed spectrum {spectrum}")
    print(f"exact child calls {dict(sorted(calls.items()))}, "
          f"empty calls {dict(sorted(empty_calls.items()))}, split work {dict(split_work)}")
    print(f"table work {dict(table_work)}")
    if audit:
        native = [energy(w) for w in integer_ball(n, cap)
                  if any(w) and evaluate(w, omega, p) == 0]
        assert min(native) == energy(winner)
        print(f"independent parent audit agrees, {native.count(min(native))} minima")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=int, nargs=3, metavar=("N", "P", "OMEGA"))
    parser.add_argument("--audit", action="store_true", help="cross-check by a separate parent-ball scan")
    options = parser.parse_args()
    fixtures = [options.input] if options.input else [(8, 3217, 279), (16, 1153, 194), (8, 337, 191)]
    for fixture in fixtures:
        run(*fixture, options.audit)
