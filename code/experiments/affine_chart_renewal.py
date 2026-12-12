"""Iterate native quartic affine slices from the input LLL basis.

Each direction b is saturated in the original lattice before pricing a+b Q(zeta_8).
The default ceiling is ceil(1.15 times the shortest input row energy). The
multiplier and fixture were selected after exploratory runs. The solver never
uses an expected optimum or an intermediate word. --audit independently checks
the entire original lattice below the best returned energy. On the default
input, --ceiling 221 --signed-closure also separates affine renewal from
iterated signed edits at the identical ceiling. The integer 221 was found
by testing ceilings after the first successful replay at 230.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import json
from math import isqrt

import numpy as np
from flint import fmpz, fmpz_mat

from folded_anchor_windows import energy, evaluate, native_basis, native_span, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere


DEFAULT_P = 79228162514264337593544297601
DEFAULT_OMEGA = 10036722331269305444635444603


@lru_cache(maxsize=65536)
def orbit_key(word):
    return min(rotate(word, j) for j in range(2 * len(word)))


@dataclass
class Entry:
    word: tuple
    origin: int = -1
    direction: int = -1
    shift: int = 0
    coefficients: tuple = ()
    seed_row: int = -1


def direction_lattice(word, p, omega):
    n = len(word)
    basis = native_span([list(word), list(rotate(word, n // 4))], p, omega)
    assert len(basis) == 4
    matrix = fmpz_mat(basis)
    gram = matrix * matrix.transpose()
    determinant = int(gram.det())
    inverse = gram.inv()
    adjugate = [[int(inverse[i, j] * determinant) for j in range(4)] for i in range(4)]
    # Object arrays keep all dot products in arbitrary-precision Python integers.
    return np.array(basis, dtype=object), determinant, np.array(adjugate, dtype=object)


def price_new_pairs(entries, old_count, ceiling, p, omega, directions):
    n = len(entries[0].word)
    size = len(entries)
    rotated = [rotate(entry.word, -u) for u in range(n // 4) for entry in entries]
    origins = np.array(rotated, dtype=object)
    energies = np.array([energy(row) for row in rotated], dtype=object)
    counts = Counter()
    found = {}
    for j, entry in enumerate(entries):
        if j >= len(directions):
            directions.append(direction_lattice(entry.word, p, omega))
            counts["direction_hnfs"] += 1
        basis, determinant, adjugate = directions[j]
        # Previously priced ordered pairs stay covered when the ceiling decreases.
        indices = [pos for pos in range(len(origins))
                   if j >= old_count or pos % size >= old_count]
        if not indices:
            continue
        centers = origins[indices]
        pairings = centers @ basis.T
        numerators = -pairings @ adjugate
        # The real closest point has coefficient vector numerators/determinant.
        remaining = ((ceiling - energies[indices]) * determinant
                     - (numerators * pairings).sum(axis=1))
        counts["charts"] += len(indices)
        for row in np.flatnonzero(remaining >= 0):
            counts["real_feasible"] += 1
            intervals = []
            for i in range(4):
                radius = isqrt(remaining[row] * adjugate[i, i])
                center = numerators[row, i]
                intervals.append(range(-((radius - center) // determinant),
                                       (center + radius) // determinant + 1))
            if not all(intervals):
                continue
            counts["nonempty_boxes"] += 1
            shift, left = divmod(indices[row], size)
            for coeff in product(*intervals):
                counts["coefficient_tuples"] += 1
                local = tuple(centers[row] + np.array(coeff, dtype=object) @ basis)
                if not 0 < energy(local) <= ceiling:
                    continue
                word = rotate(local, shift)
                assert evaluate(word, omega, p) == 0
                counts["verified_raw"] += 1
                key = orbit_key(word)
                if key not in found:
                    found[key] = Entry(word, left, j, shift, coeff)
    assert counts["charts"] == (n // 4) * (size * size - old_count * old_count)
    return found, counts


def winning_path(entries, winner):
    """Recover the actual quartic scalar in the power basis for each edge."""
    result = []
    visited = set()

    def visit(index):
        if index in visited:
            return
        visited.add(index)
        entry = entries[index]
        record = {"id": index, "energy": energy(entry.word)}
        if entry.seed_row >= 0:
            record["input_row"] = entry.seed_row
        else:
            visit(entry.origin)
            visit(entry.direction)
            base = entries[entry.direction].word
            origin = entries[entry.origin].word
            n = len(base)
            delta = rotate(tuple(x - y for x, y in zip(entry.word, origin)), -entry.shift)
            powers = fmpz_mat([rotate(base, k * (n // 4)) for k in range(4)])
            coordinates = fmpz_mat([delta]) * powers.transpose() * (powers * powers.transpose()).inv()
            assert coordinates * powers == fmpz_mat([delta])
            record.update(origin=entry.origin, direction=entry.direction, shift=entry.shift,
                          quartic_coordinates=[str(c) for c in coordinates.tolist()[0]],
                          saturated_basis_coordinates=entry.coefficients)
        result.append(record)

    visit(winner)
    return result


def renewal(seed, ceiling, p, omega, chart_limit, strict=False):
    entries = seed[:]
    known = {orbit_key(entry.word) for entry in seed}
    directions = []
    old_count = 0
    stages = []
    totals = Counter()
    n = len(entries[0].word)
    current_cap = ceiling
    while True:
        size = len(entries)
        required = (n // 4) * (size * size - old_count * old_count)
        if totals["charts"] + required > chart_limit:
            status = "chart budget reached"
            break
        found, counts = price_new_pairs(entries, old_count, current_cap, p, omega, directions)
        totals.update(counts)
        fresh = [(key, entry) for key, entry in found.items() if key not in known]
        stages.append({"pool_size": size, "ceiling": current_cap, "cost": dict(counts),
                       "new_energies": dict(sorted(Counter(energy(e.word) for _, e in fresh).items()))})
        if not fresh:
            status = "closed"
            break
        old_count = size
        for key, entry in sorted(fresh):
            known.add(key)
            entries.append(entry)
        if strict:
            current_cap = min(energy(entry.word) for _, entry in fresh) - 1

    best = min(range(len(entries)), key=lambda i: energy(entries[i].word))
    return {"status": status, "ceiling": ceiling, "pool_orbits": len(entries),
            "best": energy(entries[best].word), "witness": entries[best].word,
            "winning_path": winning_path(entries, best), "cost": dict(totals), "rounds": stages}


def signed_control(seed, ceiling, chart_limit, repeat):
    """All ordered pairs, rotations and signs, optionally closed at the same cap."""
    pool = [entry.word for entry in seed]
    n = len(pool[0])
    known = set(map(orbit_key, pool))
    best_edit = None
    tests = 0
    stages = []
    old_count = 0
    while True:
        size = len(pool)
        required = 2 * n * (size * size - old_count * old_count)
        if tests + required > chart_limit:
            status = "budget reached"
            break
        words = np.array(pool, dtype=object)
        norms = np.array([energy(row) for row in pool], dtype=object)
        fresh = {}
        stage_best = None
        for j, right in enumerate(pool):
            start = old_count if j < old_count else 0
            if start == size:
                continue
            shifted = np.array([rotate(right, k) for k in range(2 * n)], dtype=object)
            costs = norms[start:, None] + energy(right) + 2 * (words[start:] @ shifted.T)
            positive = costs[costs > 0]
            if len(positive):
                low = min(positive)
                stage_best = low if stage_best is None else min(stage_best, low)
            if repeat:
                for i, k in zip(*np.where((costs > 0) & (costs <= ceiling))):
                    word = tuple(words[start + i] + shifted[k])
                    key = orbit_key(word)
                    if key not in known:
                        fresh.setdefault(key, word)
        if stage_best is not None:
            best_edit = stage_best if best_edit is None else min(best_edit, stage_best)
        tests += required
        stages.append({"pool_size": size, "tested_edits": required,
                       "best_edit": stage_best, "new_orbits": len(fresh)})
        if not fresh:
            status = "closed" if repeat else "one round"
            break
        old_count = size
        known.update(fresh)
        pool.extend(fresh[key] for key in sorted(fresh))
    return {"status": status, "pool_orbits": len(pool), "best_edit": best_edit,
            "tested_edits": tests, "rounds": stages}


def run(n, p, omega, ceiling=None, chart_limit=1_000_000, signed_closure=False, audit=False):
    if n < 4 or n & (n - 1) or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1 or p == 2:
        raise ValueError("Require dyadic degree at least 4, an odd prime, and a primitive 2n-th root.")
    if chart_limit <= 0 or (ceiling is not None and ceiling < 0):
        raise ValueError("Require positive chart budget and nonnegative ceiling.")
    rows = reduce_rows(native_basis(n, p, omega), .99)
    distinct = {}
    for i, row in enumerate(rows):
        word = tuple(row)
        assert evaluate(word, omega, p) == 0
        distinct.setdefault(orbit_key(word), Entry(word, seed_row=i))
    seed = list(distinct.values())
    baseline = min(energy(entry.word) for entry in seed)
    if ceiling is None:
        ceiling = (23 * baseline + 19) // 20
    signed = signed_control(seed, ceiling, 8 * chart_limit, signed_closure)
    strict = renewal(seed, baseline - 1, p, omega, chart_limit, strict=True)
    wider = renewal(seed, ceiling, p, omega, chart_limit)
    result = {"n": n, "p": p, "omega": omega, "lll_minimum": baseline,
              "lll_basis_rows": n, "lll_orbits": len(seed), "signed_edits": signed,
              "strict_renewal": strict, "bounded_renewal": wider}
    if audit:
        winner = min((strict, wider), key=lambda answer: answer["best"])
        bound = winner["best"] - 1
        shorter, nodes, capped = sphere(rows, bound, None)
        assert not capped
        if shorter is not None:
            assert evaluate(shorter, omega, p) == 0 and 0 < energy(shorter) <= bound
        result["lower_ball"] = {"ceiling": bound, "nodes": nodes, "shorter_word": shorter}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=32)
    parser.add_argument("--p", type=int, default=DEFAULT_P)
    parser.add_argument("--omega", type=int, default=DEFAULT_OMEGA)
    parser.add_argument("--ceiling", type=int)
    parser.add_argument("--chart-limit", type=int, default=1_000_000)
    parser.add_argument("--signed-closure", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.ceiling, args.chart_limit,
                         args.signed_closure, args.audit), indent=2))
