"""Exact tiny replay of the normalized-lag-or-price window dichotomy.

Run: python3 experiments/window_lag_or_price.py

Only the standard library is used.  The replay replaces bounded integer
programming by exhaustive lag/cell enumeration.  Window acquisition uses
bounded exhaustive two-dimensional CVP, not a supplied shortest native word.
Chain laws are fully enumerated, rather than sampled.  These finite checks
do not prove cheap acquisition of windows on arbitrary inputs.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from math import ceil, isqrt, prod
from time import perf_counter


def norm(x):
    return sum(a * a for a in x)


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def centered(a, p):
    return (a + p // 2) % p - p // 2


def variance(words):
    count = len(words)
    mean = tuple(Fraction(sum(x[i] for x in words), count)
                 for i in range(len(words[0])))
    return Fraction(sum(map(norm, words)), count) - norm(mean)


def pair_variance(words):
    """Independent identity, with no use of the coordinate mean."""
    return sum(norm(sub(x, y)) for x in words for y in words) / Fraction(
        2 * len(words) ** 2)


class NativeWindows:
    """Two independently decoded Gaussian blocks of the degree-four ring."""

    def __init__(self, lengths):
        self.n, self.p, self.omega = 4, 17, 2
        assert pow(self.omega, self.n, self.p) == self.p - 1
        self.roots = tuple(pow(self.omega, i, self.p) for i in range(self.n))
        self.lengths, self.slopes = lengths, (1, -2)
        assert all(1 <= length <= self.p for length in lengths)
        self.points = tuple(product(*(range(length) for length in lengths)))
        self.blocks, self.words, self.decode_trials = {}, {}, 0
        for j, length in enumerate(lengths):
            for index in range(length):
                self.blocks[j, index] = self.local_decode((1 if j == 0 else -1) * index)
        for u in self.points:
            a, c = self.blocks[0, u[0]]
            b, d = self.blocks[1, u[1]]
            self.words[u] = (a, b, c, d)
            assert self.syndrome(self.words[u]) == self.label(u)
        assert len(set(self.words.values())) == len(self.points)

    def local_decode(self, residue):
        """Minimize a²+c² subject to a+4c=residue mod 17.

        The feasible pair (centered(residue),0) bounds both coordinates.
        For each possible c, the nearest a in its congruence class is exact.
        """
        bound = abs(centered(residue, self.p))
        candidates = []
        for c in range(-bound, bound + 1):
            self.decode_trials += 1
            a = centered(residue - self.roots[2] * c, self.p)
            candidates.append((a, c))
        result = min(candidates, key=lambda x: (norm(x), x))
        # A separate two-coordinate audit establishes the CVP claim.
        reference = [(a, c) for a in range(-bound, bound + 1)
                     for c in range(-bound, bound + 1)
                     if (a + self.roots[2] * c - residue) % self.p == 0]
        assert result == min(reference, key=lambda x: (norm(x), x))
        return result

    def label(self, u):
        return sum(g * a for g, a in zip(self.slopes, u)) % self.p

    def syndrome(self, x):
        return sum(a * b for a, b in zip(self.roots, x)) % self.p


def lag_search(window, theta):
    """Exhaustive substitute for the fixed-dimensional lag IP."""
    choices = []
    for d in product(*(range(1 - length, length) for length in window.lengths)):
        size = sum(Fraction(abs(a), length)
                   for a, length in zip(d, window.lengths))
        if any(d) and window.label(d) == 0 and size <= theta:
            choices.append((size, norm(d), d))
    return min(choices)[2] if choices else None


def in_box(u, lengths):
    return all(0 <= a < length for a, length in zip(u, lengths))


def chains_by_edges(points, lengths, lag):
    """Build maximal chains from directed edges and their initial vertices."""
    chains = {}
    for start in points:
        if in_box(sub(start, lag), lengths):
            continue
        chain, u = [], start
        while in_box(u, lengths):
            chain.append(u)
            u = tuple(a + d for a, d in zip(u, lag))
        chains[start] = tuple(chain)
    assert sum(map(len, chains.values())) == len(points)
    assert len(chains) == len(points) - prod(
        length - abs(d) for length, d in zip(lengths, lag))
    return chains


def integer_step(x, y, lag):
    """Independent membership test: x-y is an integral multiple of lag."""
    step = None
    for a, b, d in zip(x, y, lag):
        if not d:
            if a != b:
                return False
        elif (a - b) % d:
            return False
        elif step is None:
            step = (a - b) // d
        elif step != (a - b) // d:
            return False
    return True


def chain_audit(window, valid, lag, theta, delta, budget):
    chains = chains_by_edges(window.points, window.lengths, lag)
    size, volume = len(valid), len(window.points)
    alpha = Fraction(size, volume)
    occupied = {start: tuple(u for u in chain if u in valid)
                for start, chain in chains.items()}
    occupied = {start: members for start, members in occupied.items() if members}
    law = defaultdict(Fraction)
    conditional_proposals = Fraction()
    for start, members in occupied.items():
        count = len(members)
        conditional_proposals += Fraction(len(chains[start]), size)
        for u in members:
            for v in members:
                law[sub(window.words[u], window.words[v])] += Fraction(1, size * count)
    # Literal independent experiment; it does not use the chain partition.
    direct = defaultdict(Fraction)
    for u in valid:
        partners = [v for v in valid if integer_step(v, u, lag)]
        for v in partners:
            direct[sub(window.words[u], window.words[v])] += Fraction(
                1, size * len(partners))
    assert dict(law) == dict(direct) and sum(law.values()) == 1
    zero = (0,) * window.n
    pzero = law.get(zero, Fraction())
    assert pzero == Fraction(len(occupied), size) <= theta / alpha
    assert len(chains) <= theta * volume
    assert conditional_proposals <= 1 / alpha
    words = [window.words[u] for u in valid]
    actual_mean = sum(norm(x) * probability for x, probability in law.items())
    var = pair_variance(words)
    assert var == variance(words) and actual_mean <= 2 * var
    assert all(window.syndrome(x) == 0 for x in law)
    success = sum(probability for x, probability in law.items()
                  if 0 < norm(x) <= budget)
    assert success >= delta - pzero >= delta / 2
    proposal_cap = ceil(8 / (alpha * delta))
    total_expected_proposals = 1 / alpha + conditional_proposals
    assert total_expected_proposals / proposal_cap <= delta / 4
    capped_lower_bound = success - total_expected_proposals / proposal_cap
    assert capped_lower_bound >= delta / 4
    # Reporting only: the sampler itself need not return the smallest supported word.
    best = min((x for x in law if 0 < norm(x) <= budget),
               key=lambda x: (norm(x), x))
    energies = defaultdict(Fraction)
    for x, probability in law.items():
        energies[norm(x)] += probability
    return {
        "lag": lag, "chains": len(chains), "occupied_chains": len(occupied),
        "zero_probability": pzero, "mean_output_energy": actual_mean,
        "twice_variance": 2 * var, "success_probability": success,
        "first_draw_expected_proposals": 1 / alpha,
        "second_draw_expected_proposals": conditional_proposals,
        "proposal_cap": proposal_cap, "capped_success_lower_bound": capped_lower_bound,
        "witness": best, "witness_energy": norm(best),
        "energy_law": dict(sorted(energies.items())),
    }


def price_audit(window, valid, theta, budget):
    """Enumerate the geometric cells; brute force substitutes for each IP."""
    t, volume = len(window.lengths), len(window.points)
    divisions = ceil(t / theta)
    cells = defaultdict(list)
    for u in window.points:
        key = tuple(divisions * a // length
                    for a, length in zip(u, window.lengths))
        cells[key].append(u)
    for members in cells.values():
        by_label = defaultdict(list)
        for u in members:
            by_label[window.label(u)].append(u)
        assert all(len(fiber) == 1 for fiber in by_label.values())
        for u in members:
            for v in members:
                assert sum(Fraction(abs(a - b), length)
                           for a, b, length in zip(u, v, window.lengths)) <= theta

    def price(target, cap, nonzero):
        result = []
        for members in cells.values():
            feasible = [u for u in members if window.label(u) == target]
            assert len(feasible) <= 1
            if feasible:
                u = feasible[0]
                x = window.words[u]
                if u in valid and norm(x) <= cap and (not nonzero or any(x)):
                    result.append((u, x))
        return sorted(result)

    comparisons = 0
    for target, cap, nonzero in product(range(window.p), range(budget + 1), (False, True)):
        expected = sorted((u, window.words[u]) for u in valid
                          if window.label(u) == target
                          and norm(window.words[u]) <= cap
                          and (not nonzero or any(window.words[u])))
        assert price(target, cap, nonzero) == expected
        comparisons += 1
    output = price(0, budget, True)
    assert not price(0, 0, True) and volume == sum(map(len, cells.values()))
    best = min((x for _, x in output), key=lambda x: (norm(x), x)) if output else None
    return {
        "divisions_per_axis": divisions, "all_geometric_cells": divisions ** t,
        "nonempty_geometric_cells": len(cells),
        "max_indices_per_cell": max(map(len, cells.values())),
        "fiber_cap_flag_comparisons": comparisons,
        "native_affordable_indices": [u for u, _ in output],
        "witness": best, "witness_energy": None if best is None else norm(best),
    }


def native_minimum(n, p, omega, cap):
    """Independent coefficient cube, consulted only after selection stops."""
    radius = isqrt(cap)
    roots = [pow(omega, i, p) for i in range(n)]
    candidates = [x for x in product(range(-radius, radius + 1), repeat=n)
                  if 0 < norm(x) <= cap and sum(a * b for a, b in zip(roots, x)) % p == 0]
    return min(map(norm, candidates)) if candidates else None


def run_case(name, lengths, budget, predicate, expected_branch):
    window = NativeWindows(lengths)
    valid = {u for u in window.points if predicate(u)}
    alpha = Fraction(len(valid), len(window.points))
    words = [window.words[u] for u in valid]
    var = variance(words)
    assert pair_variance(words) == var
    # All fixtures have product holes. Independently check disjoint-block variance addition.
    coordinate_sets = [sorted({u[j] for u in valid}) for j in range(len(lengths))]
    assert valid == set(product(*coordinate_sets))
    block_variances = [variance([window.blocks[j, a] for a in indices])
                       for j, indices in enumerate(coordinate_sets)]
    assert sum(block_variances) == var
    delta = 1 - 2 * var / (budget + 1)
    assert 0 < delta < 1
    theta = alpha * delta / 2
    lag = lag_search(window, theta)
    branch = "lag" if lag is not None else "price"
    assert branch == expected_branch
    detail = (chain_audit(window, valid, lag, theta, delta, budget) if lag else
              price_audit(window, valid, theta, budget))
    # This independent ground truth is not used to choose windows, holes, or the cap.
    reference = native_minimum(window.n, window.p, window.omega, min(budget, window.n + 1))
    assert detail["witness_energy"] == reference == 5
    if budget == window.n + 1:
        assert detail["witness_energy"] == budget
    return {
        "name": name, "branch": branch, "n": window.n, "p": window.p,
        "omega": window.omega, "lengths": lengths, "slopes": window.slopes,
        "volume": len(window.points), "valid_indices": len(valid), "density": alpha,
        "budget": budget, "block_variances": block_variances, "variance": var,
        "delta": delta, "theta": theta, "decoder_trials": window.decode_trials,
        "independent_native_minimum": reference, **detail,
    }


def serializable(value):
    if isinstance(value, Fraction):
        return str(value)
    if isinstance(value, dict):
        return {str(k): serializable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [serializable(v) for v in value]
    return value


def main():
    started = perf_counter()
    results = [
        run_case("price_complete", (5, 5), 4 + 1, lambda u: True, "price"),
        run_case("price_product_holes", (5, 5), 4 + 1, lambda u: u[0] != 3, "price"),
        # Multiple indices now share a geometric cell; their syndromes must differ.
        run_case("price_coarse_cells", (17, 17), 4 ** 2, lambda u: True, "price"),
        run_case("lag_complete", (17, 17), 16 * 4, lambda u: True, "lag"),
        run_case("lag_product_holes", (17, 17), 16 * 4,
                 lambda u: u[0] % 4 != 3 and u[1] % 5 != 4, "lag"),
    ]
    print(json.dumps(serializable({
        "status": "PASS", "cases": results,
        "scope": "Tiny exact replay; lag and cell IPs are exhaustively enumerated. "
                 "No general window-acquisition or full-SVP complexity claim.",
        "elapsed_seconds": round(perf_counter() - started, 3),
    }), indent=2))


if __name__ == "__main__":
    main()
