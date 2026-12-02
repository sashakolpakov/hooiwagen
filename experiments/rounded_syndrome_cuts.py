"""Adaptive rounded-strip search for one native prime congruence.

Run python3 experiments/rounded_syndrome_cuts.py for the small native replays.
Use --mode ball for nonzero q<=B queries, or --bound B for one such query.
All arithmetic and the independent exhaustive check use the standard library.

Rounding each scaled true-dual coefficient changes its inner product with an
integer word of energy <=B by at most ||x||_1/2 <= B/2. A nonzero prime
syndrome has centered distance >=1/p on the unit circle. Doubling first
brings this to >=1/4 within ceil(log2 p) multipliers. With M>=8B the
corresponding rounded residue still exceeds B/2 in centered magnitude.
Each failed trial therefore adds a previously unused strip.
"""

import argparse
import json
from math import comb, isqrt


CASES = ((4, 41, 3), (8, 17, 3), (32, 641, 2))


def centered(value, modulus):
    residue = value % modulus
    return residue - modulus if 2 * residue > modulus else residue


def rounded_rows(powers, prime, modulus):
    rows = []
    for j in range((prime - 1).bit_length()):
        numerators = [modulus * centered((1 << j) * power, prime) for power in powers]
        row = tuple((2 * t + prime) // (2 * prime) for t in numerators)
        assert all(2 * abs(v * prime - t) <= prime for v, t in zip(row, numerators))
        rows.append(row)
    return rows


def select_word(degree, bound, modulus, rows, exact):
    """One representative per reachable (energy, residue tuple) in the current layer."""
    digit_zero = isqrt(bound)
    base = 2 * digit_zero + 1
    mask = modulus - 1
    choices = [range(-isqrt(bound - e), isqrt(bound - e) + 1) for e in range(bound + 1)]
    states = {(0, (0,) * len(rows)): 0}
    peak = 1
    for i in range(degree):
        shifts = {c: tuple((row[i] * c) & mask for row in rows)
                  for c in choices[0]}
        following = {}
        for (energy, residues), word in states.items():
            prefix = word * base + digit_zero
            for c in choices[energy]:
                updated = tuple((a + b) & mask for a, b in zip(residues, shifts[c]))
                key = (energy + c * c, updated)
                if key not in following:
                    following[key] = prefix + c
        states = following
        peak = max(peak, len(states))
    for (energy, residues), packed in states.items():
        if energy == 0 or (exact and energy != bound):
            continue
        if any(2 * abs(centered(v, modulus)) > bound for v in residues):
            continue
        word = []
        for _ in range(degree):
            packed, digit = divmod(packed, base)
            word.append(digit - digit_zero)
        word.reverse()
        assert sum(c * c for c in word) == energy
        return word, peak
    return None, peak


def sparse(word):
    return [(i, c) for i, c in enumerate(word) if c]


def query(powers, prime, bound, exact):
    """Decide a shell or nonzero ball, regenerating the selector after every new strip."""
    modulus = 1 << (8 * bound - 1).bit_length()
    rows = rounded_rows(powers, prime, modulus)
    selected = []
    rounds = []
    result = {"bound": bound, "modulus": modulus, "rounds": rounds}
    while True:
        word, peak = select_word(len(powers), bound, modulus, [rows[j] for j in selected], exact)
        record = {"peak_states": peak}
        rounds.append(record)
        if word is None:
            result["status"] = "NO"
            degree = len(powers)
            if not exact and bound <= degree:
                # Binary words on B positions must have distinct residue tuples:
                # a collision would give a nonzero passing difference of energy <=B.
                result["no_state_lower_bound"] = 1 << bound
            elif exact and 2 <= bound <= degree and bound & (bound - 1) == 0:
                # For E=2q, q dyadic, take (E-1)-subsets of [n-1]. One residue
                # class forbids intersection q-1. Over F2, the (q-1)-subset
                # incidence rows of that class are independent, since their
                # pairwise inner products are binom(|A intersect B|,q-1) mod 2:
                # one on the diagonal, zero off it. Append a common final 1
                # to obtain states of exact energy E with the same distinctions.
                numerator = comb(degree - 1, bound - 1)
                denominator = comb(degree - 1, bound // 2 - 1)
                result["no_state_lower_bound"] = (numerator + denominator - 1) // denominator
            assert peak >= result.get("no_state_lower_bound", 0)
            break
        record["word"] = sparse(word)
        syndrome = sum(c * a for c, a in zip(word, powers)) % prime
        record["syndrome"] = syndrome
        if syndrome == 0:
            result["status"] = "YES"
            break
        # Pick the most strongly violated available row, breaking ties by index.
        distances = [abs(centered(sum(a * c for a, c in zip(row, word)), modulus))
                     for row in rows]
        j = max(range(len(rows)), key=distances.__getitem__)
        assert j not in selected and 2 * distances[j] > bound
        selected.append(j)
        record.update({"added_j": j, "centered_magnitude": distances[j]})
    result["selected"] = selected
    result["peak_states"] = max(step["peak_states"] for step in rounds)
    return result


def exhaustive_counts(powers, prime, cap):
    """Independent integer-ball traversal carrying only exact energy and the true syndrome."""
    counts = [0] * (cap + 1)

    def visit(i, energy, residue):
        if i == len(powers):
            if energy and residue % prime == 0:
                counts[energy] += 1
            return
        limit = isqrt(cap - energy)
        for c in range(-limit, limit + 1):
            visit(i + 1, energy + c * c, residue + c * powers[i])

    visit(0, 0, 0)
    return counts


def run_case(degree, prime, root, mode, single_bound):
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    assert pow(root, degree, prime) == prime - 1 and degree & (degree - 1) == 0
    powers = [pow(root, i, prime) for i in range(degree)]
    exact = mode == "shell" and single_bound is None
    if single_bound is not None:
        bounds = (single_bound,)
    else:
        # The input gives the nonzero kernel word X-root and this finite upper bound.
        bounds = range(1, 2 + centered(root, prime) ** 2)
    decisions = []
    for bound in bounds:
        decision = query(powers, prime, bound, exact)
        decisions.append(decision)
        if decision["status"] == "YES":
            break
    cap = decisions[-1]["bound"]
    counts = exhaustive_counts(powers, prime, cap)
    for decision in decisions:
        bound = decision["bound"]
        exists = counts[bound] if exact else sum(counts[1 : bound + 1])
        assert (decision["status"] == "YES") == bool(exists)
    if single_bound is None:
        assert decisions[-1]["status"] == "YES" and not any(counts[1:cap])
    return {"degree": degree, "prime": prime, "root": root,
            "mode": "shell" if exact else "nonzero_ball",
            "minimum": cap if single_bound is None else None,
            "independent_exact_shell_counts": counts[1:], "decisions": decisions}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("shell", "ball", "both"), default="both")
    parser.add_argument("--bound", type=int, help="decide this one nonzero ball")
    parser.add_argument("--degree", type=int, choices=[case[0] for case in CASES])
    args = parser.parse_args()
    if args.bound is not None and args.bound < 1:
        parser.error("--bound must be positive")
    modes = ("ball",) if args.bound is not None else (
        ("shell", "ball") if args.mode == "both" else (args.mode,))
    for case in CASES:
        if args.degree is None or args.degree == case[0]:
            for mode in modes:
                print(json.dumps(run_case(*case, mode, args.bound)))


if __name__ == "__main__":
    main()
