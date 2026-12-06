"""Deterministic complete-run search, with exact finite native controls.

Run: python3 experiments/complete_exchange_runs.py
This executes COMPLETE_EXCHANGE_RUNS.md. A small-span result bounds only the
supplied run; it is not a NO decision for the whole native lattice.
"""
from collections import Counter
from dataclasses import dataclass
from math import isqrt
from time import perf_counter

from endpoint_unit_exchange import ball, dot, norm
from overflow_word_exchange import add, negative
from window_tail_layers import actual_chains, check_moves, invert_tail


@dataclass
class Result:
    status: str
    witness: tuple | None
    length: int
    work: Counter


def residue_dp(roots, p, bound, work):
    """Original coefficient ball, including the actual nonzero-coordinate flag."""
    states = {(0, 0, False): ()}
    for root in roots:
        following = {}
        for (energy, residue, nonzero), prefix in states.items():
            radius = isqrt(bound-energy)
            for digit in range(-radius, radius+1):
                key = energy+digit*digit, (residue+root*digit) % p, nonzero or digit != 0
                following.setdefault(key, prefix+(digit,))
                work["dp_transitions"] += 1
        states = following
        work["dp_states"] += len(states)
    return next((states[e, 0, True] for e in range(1, bound+1)
                 if (e, 0, True) in states), None)


def complete_run(values, moves, roots, p, bound, scale=1):
    """Return an equal-lag witness, an affordable full run, or exact p-DP output.

    Input is a complete positive-step run with the conformal width certificate
    ||sum |move|||^2 <= 4B. No witness or native minimum is supplied.
    All numeric H, pair and fallback-DP work is explicitly counted.
    """
    assert p >= 3 and bound >= 1 and moves and len(values) == len(moves)
    assert 0 < scale < p and len(roots) == len(moves[0])
    total = 0
    for value, move in zip(values, moves):
        assert 1 <= value <= total+1
        assert scale*dot(roots, move) % p == value % p
        total += value
    width = tuple(sum(abs(move[i]) for move in moves) for i in range(len(roots)))
    assert norm(width) <= 4*bound
    charges = [sum(abs(a)*b for a, b in zip(move, width)) for move in moves]
    assert sum(charges) == norm(width)
    groups, start, charge = [], 0, 0
    for j, weight in enumerate(charges):
        if 4*weight > bound:
            if start < j:
                groups.append((start, j, False))
            groups.append((j, j+1, True))
            start, charge = j+1, 0
        else:
            if 4*(charge+weight) > bound:
                groups.append((start, j, False))
                start, charge = j, 0
            charge += weight
    if start < len(moves):
        groups.append((start, len(moves), False))
    assert len(groups) <= 65 and sum(heavy for _, _, heavy in groups) < 16
    work, S = Counter(groups=len(groups)), 0

    def finish(status, witness=None):
        if witness is not None:
            assert any(witness) and norm(witness) <= bound and dot(roots, witness) % p == 0
        return Result(status, witness, total+1, work)

    def fallback():
        work["p_clips"] += 1
        witness = residue_dp(roots, p, bound, work)
        return finish("p-dp-hit" if witness else "p-dp-no", witness)

    for start, end, heavy in groups:
        through = sum(values[:end])
        if heavy:
            work["heavy_groups"] += 1
            assert through+1 <= 2*(S+1)
            S = through
            if S+1 >= p:
                return fallback()
            continue
        work["light_groups"] += 1
        group_width = tuple(sum(abs(move[i]) for move in moves[start:end])
                            for i in range(len(roots)))
        assert 4*norm(group_width) <= bound
        H, cap = 1, min(p, through+1)
        while True:
            points = {}
            work["stages"] += 1
            work["max_H"] = max(work["max_H"], H)
            for k in range(H):
                answer, attempts = invert_tail(values[:end], start, H, k, False)
                work["key_tests"] += 1
                work["greedy_decodes"] += attempts
                work["greedy_coin_visits"] += attempts*end
                if answer:
                    _, chosen = answer
                    z = tuple(sum(moves[j][i] for j in range(start, end) if chosen[j])
                              for i in range(len(roots)))
                    assert scale*dot(roots, z) % p == k
                    points[k] = z
            assert (S+1)*len(points) >= H
            work["physical_representatives"] += len(points)
            differences = {}
            for k, z in points.items():
                for ell, other in points.items():
                    lag, difference = k-ell, add(z, negative(other))
                    work["pair_records"] += 1
                    previous = differences.setdefault(lag, difference)
                    if previous != difference:
                        witness = add(difference, negative(previous))
                        work["lag_collisions"] += 1
                        return finish("equal-lag-hit", witness)
            if H == cap:
                break
            H = min(2*H, cap)
        S = through
        if cap == p:
            return fallback()
    return finish("small-span")


def toy_run(n, p, omega, endpoint, bound):
    """Input-defined endpoints; sorting/orientation does not inspect native words."""
    roots = tuple(pow(omega, i, p) for i in range(n))
    assert pow(omega, n, p) == p-1
    moves, _ = check_moves((0,)*n, endpoint, bound)
    available = []
    for move in moves:
        value = dot(roots, move) % p
        if value > p//2:
            move, value = negative(move), p-value
        assert value
        available.append((value, move))
    available.sort()
    result = complete_run(tuple(v for v, _ in available),
                          tuple(m for _, m in available), roots, p, bound)
    check_moves((0,)*n, endpoint, bound, exhaustive=True)  # Audit after selection.
    return result, roots


def main():
    started = perf_counter()
    controls = ((2, 5, 2, (1, 0), 1, "small-span"),  # heavy singleton
                (2, 5, 2, (1, 0), 4, "small-span"),  # light, full length two
                (4, 17, 2, (1, 1, 1, 1), 16, "equal-lag-hit"),
                (2, 5, 2, (2, 1), 8, "p-dp-hit"),
                (1, 3, 2, (2,), 8, "p-dp-no"))
    for n, p, omega, endpoint, bound, expected in controls:
        result, roots = toy_run(n, p, omega, endpoint, bound)
        assert result.status == expected
        # Ground truth is acquired only after the actual search has returned.
        reference_cap = norm(result.witness) if result.witness else bound
        reference = [norm(x) for x in ball(n, reference_cap)
                     if any(x) and dot(roots, x) % p == 0]
        minimum = min(reference) if reference else None
        if result.witness:
            assert norm(result.witness) == minimum  # finite control, not a theorem about toys
        if result.status == "p-dp-no":
            assert minimum is None
        print(f"PASS toy n={n}, p={p}, B={bound}: {result.status}, "
              f"length={result.length}, witness={result.witness}, "
              f"independent minimum through {reference_cap}={minimum}, work={dict(result.work)}")
    acquisition, totals, seen = Counter(), Counter(), set()
    for values, p, (_, chain, scale, roots, bound) in actual_chains(acquisition):
        moves = tuple(move for _, move, _ in chain)
        key = values, moves, scale, bound
        if key in seen:
            continue
        seen.add(key)
        result = complete_run(values, moves, roots, p, bound, scale)
        totals[result.status] += 1
        totals.update(result.work)
        if result.witness:
            assert dot(roots, result.witness) % p == 0 and 0 < norm(result.witness) <= bound
    assert seen and totals["small-span"]
    print(f"PASS actual capped overflow runs: {len(seen)}, work={dict(totals)}")
    print(f"  acquisition={dict(acquisition)}; runtime {perf_counter()-started:.3f}s")


if __name__ == "__main__":
    main()
