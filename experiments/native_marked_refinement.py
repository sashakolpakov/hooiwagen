"""Exact nonzero-mark selection at one modular target by dyadic refinement.

A written matrix is attached to each site/digit. The mark is start * product *
terminal over a prime field. All matrices and the physical target are fixed
before choosing the nonzero syndrome multiplier. Requires native_coarse_interval.py.
"""
from functools import cache
from math import isqrt
from random import Random

from native_coarse_interval import StateCap, brute_words, digit_steps, interval_basis
from native_coarse_interval import live_pass, successors


def pairing(a, b, field):
    return sum(x*y for x, y in zip(a, b)) % field


class Basis:
    def __init__(self, field):
        self.field = field
        self.pivots = {}
        self.reps = []

    def insert(self, vector, code=0):
        row = list(vector)
        for j in sorted(self.pivots):
            if row[j]:
                factor = row[j]
                row = [(a-factor*b) % self.field for a, b in zip(row, self.pivots[j])]
        j = next((i for i, a in enumerate(row) if a), None)
        if j is not None:
            unit = pow(row[j], -1, self.field)
            self.pivots[j] = tuple(a*unit % self.field for a in row)
            self.reps.append((vector, code))


def marked_witness(weights, p, target, multiplier, budget, matrices, start, terminal,
                   field, generated_cap=None, live_cap=None):
    """Return one physical witness or exact marked NO; StateCap means undecided."""
    n = len(weights)
    if budget < 0 or multiplier % p == 0 or len(matrices) != n:
        raise ValueError("invalid budget, multiplier or transition count")
    start = tuple(a % field for a in start)
    terminal = tuple(a % field for a in terminal)
    radius = isqrt(budget)
    radix = 2*radius + 1
    rotated = [(multiplier*w) % p for w in weights]
    observed_target = multiplier*target % p
    stats = dict(passes=0, peak_generated=0, peak_unmarked_on_guard=0, peak_marked=0,
                 removed_with_nonzero_prefix=0, final_scale=0)

    @cache
    def advance(i, a, vector):
        return tuple(pairing(vector, col, field) for col in zip(*matrices[i][a]))

    @cache
    def pull(i, a, func):
        return tuple(pairing(row, func, field) for row in matrices[i][a])

    old = None
    scale = 1
    while True:
        final = scale >= 4*min(n, budget)*p
        steps = digit_steps(rotated, p, budget, scale)
        geometric, peak = live_pass(steps, p, observed_target, 1, budget,
                                    scale, old, True, generated_cap, None)
        stats["passes"] += 1
        stats["final_scale"] = scale
        stats["peak_generated"] = max(stats["peak_generated"], peak)
        stats["peak_unmarked_on_guard"] = max(stats["peak_unmarked_on_guard"],
                                             max(map(len, geometric)))
        if not geometric[0] or not any(start) or not any(terminal):
            return None, stats

        # Spans use actual representatives. Only the last scale needs physical addresses.
        initial = Basis(field)
        initial.insert(start)
        prefixes = [{(0, 0): initial}]
        for i, row in enumerate(steps):
            nxt = {}
            for key, source_basis in prefixes[i].items():
                for a, _, dest in successors(key, row, budget, scale):
                    if dest not in geometric[i+1]:
                        continue
                    for vector, code in source_basis.reps:
                        extended = advance(i, a, vector)
                        if any(extended):
                            if dest not in nxt:
                                nxt[dest] = Basis(field)
                            nxt[dest].insert(extended, code*radix+a+radius if final else 0)
            prefixes.append(nxt)

        old = [set() for _ in geometric]
        end = Basis(field)
        end.insert(terminal)
        back = {key: end for key in geometric[-1]}
        witness_code = None
        for i in range(n, -1, -1):
            for key, source_basis in prefixes[i].items():
                # Both stored spans here represent all paths through the geometric DAG.
                if key not in back:
                    continue
                hit = next((code for v, code in source_basis.reps
                            if any(pairing(v, f, field) for f, _ in back[key].reps)), None)
                if hit is not None:
                    old[i].add(key)
                    if live_cap is not None and len(old[i]) > live_cap:
                        raise StateCap("marked-live", scale, i, len(old[i]))
                    if final and i == n:
                        witness_code = hit
            stats["removed_with_nonzero_prefix"] += len(prefixes[i])-len(old[i])
            if i == 0:
                break
            row = steps[i-1]
            prev = {}
            for key in geometric[i-1]:
                for a, _, dest in successors(key, row, budget, scale):
                    if dest not in back:
                        continue
                    for f, _ in back[dest].reps:
                        reading = pull(i-1, a, f)
                        if any(reading):
                            if key not in prev:
                                prev[key] = Basis(field)
                            prev[key].insert(reading)
            back = prev
        stats["peak_marked"] = max(stats["peak_marked"], max(map(len, old)))
        if not old[0]:
            return None, stats
        if final:
            # Each eligible terminal cell now contains just the specified integer residue.
            assert witness_code is not None
            digits = []
            for _ in range(n):
                witness_code, a = divmod(witness_code, radix)
                digits.append(a-radius)
            word = tuple(reversed(digits))
            assert sum(x*x for x in word) == budget
            assert sum(x*w for x, w in zip(word, weights)) % p == target % p
            assert mark_value(word, matrices, start, terminal, field)
            return word, stats
        scale *= 2


def mark_value(word, matrices, row, terminal, field):
    # Independent direct contraction of the original word's matrices.
    for i, a in enumerate(word):
        matrix = matrices[i][a]
        row = [sum(row[j]*matrix[j][k] for j in range(len(row))) % field
               for k in range(len(matrix[0]))]
    return sum(x*y for x, y in zip(row, terminal)) % field


def audit_random():
    rng = Random(729745)
    for test in range(96):
        n = rng.randrange(1, 7)
        p, field = rng.choice((7, 17, 97)), rng.choice((2, 3, 5))
        budget, dim = rng.randrange(7), rng.randrange(1, 4)
        weights = [rng.randrange(-p, p+1) for _ in range(n)]
        values = range(-isqrt(budget), isqrt(budget)+1)
        matrices = [{a: tuple(tuple(rng.randrange(field) for _ in range(dim))
                              for _ in range(dim)) for a in values} for _ in range(n)]
        start = tuple(rng.randrange(field) for _ in range(dim))
        last = tuple(rng.randrange(field) for _ in range(dim))
        target = rng.randrange(p)
        words = [word for word in brute_words(n, budget, True)
                 if sum(x*w for x, w in zip(word, weights)) % p == target
                 and mark_value(word, matrices, start, last, field)]
        for mult in (1, rng.randrange(1, p)):
            result, _ = marked_witness(weights, p, target, mult, budget, matrices,
                                       start, last, field)
            assert (result in words) if words else (result is None)
    print("96 random matrix/target/shell cases each checked at two gauges", flush=True)


def last_digit_case(n, p, omega, end_energy, multiplier):
    # Every nonzero native word has a negacyclic rotation marked by this test.
    weights = [pow(omega, i, p) for i in range(n)]
    assert pow(omega, n, p) == p-1
    for budget in range(1, end_energy+1):
        values = range(-isqrt(budget), isqrt(budget)+1)
        matrices = [{a: ((int(i != n-1 or a != 0),),) for a in values} for i in range(n)]
        result, info = marked_witness(weights, p, 0, multiplier, budget, matrices,
                                      (1,), (1,), 2, generated_cap=12000, live_cap=1000)
        _, baseline = interval_basis([(multiplier*w) % p for w in weights], p, 0, 1,
                                     budget, lambda word: (1,), 2)
        if n == 8:
            true = [w for w in brute_words(n, budget, True)
                    if w[-1] and sum(a*b for a, b in zip(w, weights)) % p == 0]
            assert (result in true) if true else (result is None)
        assert (result is not None) == (budget == end_energy)
        support = [(i, a) for i, a in enumerate(result) if a] if result else None
        print(f"n={n} p={p} B={budget} {'YES' if result else 'NO'}",
              f"unmarked_peak={baseline['max_live']} marked_peak={info['peak_marked']}",
              f"generated={info['peak_generated']} passes={info['passes']}",
              f"nonzero_prefix_states_removed={info['removed_with_nonzero_prefix']}",
              f"word={support}", flush=True)
        if n == 64 and budget == end_energy:
            assert baseline['max_live'] > 1000 and info['peak_marked'] < 1000


def endpoint_parity_case(n, p, omega, budget):
    # Right multiplication accumulates x_0 + x_last in characteristic two.
    # All forward rows and all suffix functionals are nonzero on every path.
    weights = [pow(omega, i, p) for i in range(n)]
    matrices = [{a: ((1, (a & 1) if i in (0, n-1) else 0), (0, 1))
                 for a in range(-isqrt(budget), isqrt(budget)+1)} for i in range(n)]
    word, stats = marked_witness(weights, p, 0, 1, budget, matrices,
                                 (1, 0), (0, 1), 2, generated_cap=12000, live_cap=2000)
    assert word is not None and (word[0] + word[-1]) % 2 == 1
    assert stats['removed_with_nonzero_prefix'] > 0
    print(f"two-site parity n={n} p={p} B={budget} stats={stats}",
          f"word={[(i,a) for i,a in enumerate(word) if a]}", flush=True)


if __name__ == "__main__":
    audit_random()
    last_digit_case(8, 337, 191, 6, 1)
    last_digit_case(64, 67073, 1266, 4, 1)
    endpoint_parity_case(64, 67073, 1266, 4)
