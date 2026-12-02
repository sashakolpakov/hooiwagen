#!/usr/bin/env python3
"""Exact native suffix potentials and optimal-prefix widths, without projections.

The dense cyclic distance-transform core takes O(n*p) integer operations and
stores (n+1)*p costs.  This is exponential in log(p), not a QP algorithm.
Optional counting of the complete minimum shell is charged separately.

Run the standard-library-only pilot:
    python3 experiments/joint_suffix_width.py
Supply any coordinate permutation, for example:
    python3 experiments/joint_suffix_width.py --order even-odd
    python3 experiments/joint_suffix_width.py --order shuffle:17
    python3 experiments/joint_suffix_width.py --order 3,1,0,2 --n 4 --p 17 --root 2
"""

from argparse import ArgumentParser
from array import array
from functools import lru_cache
from math import gcd, isqrt
from random import Random
from time import perf_counter
import json

from native_cofactor import DEGREE, PRIME, ROOT, evaluate, is_prime


def cost_array(size, value, infinity):
    """Compact exact int64 storage when possible; otherwise Python integers."""
    if infinity <= (1 << 63) - 1:
        return array("q", [value]) * size
    return [value] * size


def advance(costs, nonzero_at_zero, generator, modulus, infinity, ledger):
    """Append one unrestricted integer coordinate, with a nonzero flag.

    costs[s] allows the zero word.  At nonzero residues a word is already
    nonzero, so the only extra flag cost needed is nonzero_at_zero.
    The returned costs are indexed by the ORIGINAL modular syndrome.
    """
    if not 0 < generator < modulus or gcd(generator, modulus) != 1:
        raise ValueError("each cyclic generator must be invertible")
    base = cost_array(modulus, 0, infinity)
    residue = 0
    minimum_nonzero = min(nonzero_at_zero, modulus * modulus)
    for position in range(modulus):
        weight = costs[residue]
        base[position] = weight
        if position and weight < infinity:
            coordinate = min(position, modulus - position)
            minimum_nonzero = min(
                minimum_nonzero, weight + coordinate * coordinate)
        residue += generator
        if residue >= modulus:
            residue -= modulus

    # Parabolas weight+(t-center)^2 at three lifts of every cyclic center.
    # starts are exact INTEGER crossings: the new parabola wins ties.
    centers, intercepts, starts = [], [], []
    pops = inserted = 0
    for shift in (-modulus, 0, modulus):
        for position in range(modulus):
            weight = base[position]
            if weight >= infinity:
                continue
            center = position + shift
            intercept = weight + center * center
            while centers:
                numerator = intercept - intercepts[-1]
                denominator = 2 * (center - centers[-1])
                crossing = (numerator + denominator - 1) // denominator
                if len(centers) == 1 or crossing > starts[-1]:
                    break
                centers.pop()
                intercepts.pop()
                starts.pop()
                pops += 1
            starts.append(None if not centers else crossing)
            centers.append(center)
            intercepts.append(intercept)
            inserted += 1

    result = cost_array(modulus, infinity, infinity)
    if centers:
        active = residue = 0
        for position in range(modulus):
            while (active + 1 < len(centers)
                   and starts[active + 1] <= position):
                active += 1
            result[residue] = (intercepts[active]
                               - 2 * centers[active] * position
                               + position * position)
            residue += generator
            if residue >= modulus:
                residue -= modulus
    ledger["transforms"] += 1
    ledger["reindex_entries"] += modulus
    ledger["centers_scanned"] += 3 * modulus
    ledger["finite_parabolas_inserted"] += inserted
    ledger["hull_pops"] += pops
    ledger["value_queries"] += modulus
    ledger["nonzero_residue_candidates"] += modulus - 1
    return result, minimum_nonzero


def new_ledger():
    return dict.fromkeys(("transforms", "reindex_entries", "centers_scanned",
                          "finite_parabolas_inserted", "hull_pops",
                          "value_queries", "nonzero_residue_candidates"), 0)


def suffix_potentials(generators, modulus, ledger):
    size = len(generators)
    infinity = modulus * modulus + 1
    suffix = [None] * (size + 1)
    nonzero = [infinity] * (size + 1)
    suffix[size] = cost_array(modulus, infinity, infinity)
    suffix[size][0] = 0
    for stage in range(size - 1, -1, -1):
        suffix[stage], nonzero[stage] = advance(
            suffix[stage + 1], nonzero[stage + 1], generators[stage],
            modulus, infinity, ledger)
    return suffix, nonzero, infinity


def tail_cost(suffix, nonzero, stage, target, seen_nonzero):
    if seen_nonzero or target:
        return suffix[stage][target]
    return nonzero[stage]


def recover_word(generators, modulus, suffix, nonzero):
    target, remaining, seen = 0, nonzero[0], False
    word = []
    for stage, generator in enumerate(generators):
        radius = isqrt(remaining)
        for coordinate in range(-radius, radius + 1):
            following = (target - coordinate * generator) % modulus
            flag = seen or coordinate != 0
            tail = tail_cost(suffix, nonzero, stage + 1, following, flag)
            if coordinate * coordinate + tail == remaining:
                word.append(coordinate)
                target, remaining, seen = following, tail, flag
                break
        else:
            raise AssertionError("exact suffix table has no witness")
    assert target == remaining == 0 and seen
    assert sum(c * c for c in word) == nonzero[0]
    return word


def optimal_widths(generators, modulus, suffix, nonzero, infinity, ledger):
    """Count actual (syndrome, nonzero-prefix flag) states on minimum words."""
    minimum = nonzero[0]
    forward = cost_array(modulus, infinity, infinity)
    forward[0] = 0
    forward_nonzero = infinity
    widths, flag_zero, flag_one = [], [], []
    for stage in range(len(generators) + 1):
        one = int(forward_nonzero <= minimum)
        for syndrome in range(1, modulus):
            one += forward[syndrome] + suffix[stage][modulus - syndrome] <= minimum
        zero = int(nonzero[stage] <= minimum)
        widths.append(one + zero)
        flag_zero.append(zero)
        flag_one.append(one)
        if stage < len(generators):
            forward, forward_nonzero = advance(
                forward, forward_nonzero, generators[stage], modulus,
                infinity, ledger)
    assert forward_nonzero == minimum
    assert widths[0] == widths[-1] == 1
    return widths, flag_zero, flag_one


def minimum_shell_count(generators, modulus, suffix, nonzero, infinity):
    """Exact count on the optimal-state DAG; additional cost is reported.

    This does not assume a shell size or enumerate a supplied orbit.  Its
    transition work is O(sqrt(mu) * sum(optimal widths)), beyond the dense
    O(n*p) potential construction.
    """
    reached = [set() for _ in range(len(generators) + 1)]
    transitions = 0

    @lru_cache(None)
    def count(stage, target, seen):
        nonlocal transitions
        reached[stage].add(((-target) % modulus, seen))
        if stage == len(generators):
            return int(target == 0 and seen)
        energy = tail_cost(suffix, nonzero, stage, target, seen)
        assert energy < infinity
        total = 0
        for coordinate in range(-isqrt(energy), isqrt(energy) + 1):
            transitions += 1
            following = (target - coordinate * generators[stage]) % modulus
            flag = seen or coordinate != 0
            tail = tail_cost(suffix, nonzero, stage + 1, following, flag)
            if coordinate * coordinate + tail == energy:
                total += count(stage + 1, following, flag)
        assert total > 0
        return total

    total = count(0, 0, False)
    return total, [len(layer) for layer in reached], {
        "cached_states": count.cache_info().currsize,
        "coordinate_candidates_checked": transitions,
    }


def solve(generators, modulus, order=None, count_shell=True):
    size = len(generators)
    order = list(range(size)) if order is None else list(order)
    if sorted(order) != list(range(size)) or not size:
        raise ValueError("order must be a permutation of all coordinates")
    ordered = [generators[index] % modulus for index in order]
    ledger = new_ledger()
    start = perf_counter()
    suffix, nonzero, infinity = suffix_potentials(ordered, modulus, ledger)
    suffix_seconds = perf_counter() - start
    start = perf_counter()
    widths, zero, one = optimal_widths(
        ordered, modulus, suffix, nonzero, infinity, ledger)
    width_seconds = perf_counter() - start
    start = perf_counter()
    reordered = recover_word(ordered, modulus, suffix, nonzero)
    word = [0] * size
    for index, coordinate in zip(order, reordered):
        word[index] = coordinate
    assert any(word)
    assert sum(a * b for a, b in zip(word, generators)) % modulus == 0
    assert sum(a * a for a in word) == nonzero[0]
    recovery_seconds = perf_counter() - start
    result = {
        "dimension": size, "modulus": modulus, "order": order,
        "minimum": nonzero[0], "witness": word,
        "witness_syndrome": sum(a * b for a, b in zip(word, generators)) % modulus,
        "widths_by_stage": widths, "zero_flag_widths": zero,
        "nonzero_flag_widths": one, "maximum_width": max(widths),
        "total_width": sum(widths),
        "suffix_table_entries": (size + 1) * modulus,
        "suffix_table_storage_bytes": (
            sum(row.buffer_info()[1] * row.itemsize for row in suffix)
            if isinstance(suffix[0], array) else None),
        "integer_cost_bound": modulus * modulus,
        "dense_ledger": ledger,
        "width_pair_checks": (size + 1) * (modulus - 1),
        "seconds": {"suffix": suffix_seconds, "forward_and_widths": width_seconds,
                    "witness": recovery_seconds},
    }
    if count_shell:
        start = perf_counter()
        shell, counted_widths, shell_ledger = minimum_shell_count(
            ordered, modulus, suffix, nonzero, infinity)
        assert counted_widths == widths
        result["minimum_shell_size"] = shell
        result["shell_count_ledger"] = shell_ledger
        result["seconds"]["shell_count"] = perf_counter() - start
    result["seconds"]["total"] = sum(result["seconds"].values())
    return result


def naive_tables(generators, modulus):
    """Independent full (residue, flag) DP using coordinates -p,...,p."""
    states = {(0, False): 0}
    for generator in generators:
        following = {}
        for (old, flag), energy in states.items():
            for coordinate in range(-modulus, modulus + 1):
                key = ((old + coordinate * generator) % modulus,
                       flag or coordinate != 0)
                value = energy + coordinate * coordinate
                following[key] = min(following.get(key, value), value)
        states = following
    return states


def bounded_words(size, budget):
    if not size:
        yield ()
        return
    for coordinate in range(-isqrt(budget), isqrt(budget) + 1):
        for rest in bounded_words(size - 1, budget - coordinate * coordinate):
            yield (coordinate,) + rest


def self_test():
    random = Random(1703)
    comparisons = 0
    for modulus in (2, 3, 5, 7, 9, 17, 29):
        units = [g for g in range(1, modulus) if gcd(g, modulus) == 1]
        infinity = modulus * modulus + 1
        for _ in range(12):
            generator = random.choice(units)
            costs = [random.randrange(12) if random.randrange(3) else infinity
                     for _ in range(modulus)]
            costs[random.randrange(modulus)] = 0
            actual, _ = advance(costs, infinity, generator, modulus,
                                infinity, new_ledger())
            inverse = pow(generator, -1, modulus)
            for target in range(modulus):
                expected = min(
                    energy + min((target - old) * inverse % modulus,
                                 (old - target) * inverse % modulus) ** 2
                    for old, energy in enumerate(costs) if energy < infinity)
                assert actual[target] == expected
                comparisons += 1

    fixtures = [([1], 3), ([1, 2], 5), ([1, 2, 4, 8], 17),
                ([1, 3, 9, 10, 13, 5, 15, 11], 17)]
    for _ in range(20):
        modulus = random.choice((3, 5, 7, 11))
        fixtures.append(([random.randrange(1, modulus)
                          for _ in range(random.randrange(1, 6))], modulus))
    for generators, modulus in fixtures:
        order = list(range(len(generators)))
        random.shuffle(order)
        result = solve(generators, modulus, order)
        naive = naive_tables(generators, modulus)
        minimum = naive[(0, True)]
        assert result["minimum"] == minimum
        words = [word for word in bounded_words(len(generators), minimum)
                 if any(word) and sum(x * x for x in word) == minimum
                 and sum(x * g for x, g in zip(word, generators)) % modulus == 0]
        assert len(words) == result["minimum_shell_size"]
        layers = [set() for _ in range(len(generators) + 1)]
        for word in words:
            syndrome, flag = 0, False
            layers[0].add((0, False))
            for stage, index in enumerate(order, 1):
                syndrome = (syndrome + word[index] * generators[index]) % modulus
                flag = flag or word[index] != 0
                layers[stage].add((syndrome, flag))
        assert list(map(len, layers)) == result["widths_by_stage"]
    return {"distance_values_checked": comparisons,
            "exhaustive_instances": len(fixtures)}


def parse_order(description, size):
    if description == "natural":
        return list(range(size))
    if description == "even-odd":
        return list(range(0, size, 2)) + list(range(1, size, 2))
    if description == "bit-reversal":
        if size & (size - 1):
            raise ValueError("bit reversal requires a dyadic dimension")
        width = (size - 1).bit_length()
        return sorted(range(size), key=lambda x: int(f"{x:0{width}b}"[::-1], 2))
    if description.startswith("shuffle:"):
        result = list(range(size))
        Random(int(description.split(":", 1)[1])).shuffle(result)
        return result
    result = [int(entry) for entry in description.split(",")]
    if sorted(result) != list(range(size)):
        raise ValueError("explicit order is not a permutation")
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=DEGREE)
    parser.add_argument("--p", type=int, default=PRIME)
    parser.add_argument("--root", type=int, default=ROOT)
    parser.add_argument("--order", action="append",
                        help="may be repeated; default natural and even-odd")
    parser.add_argument("--small-only", action="store_true")
    parser.add_argument("--no-shell-count", action="store_true")
    args = parser.parse_args()
    start = perf_counter()
    tests = self_test()
    tests["seconds"] = perf_counter() - start
    report = {"status": "PASS", "self_tests": tests,
              "core_cost": "O(n*p) integer operations; exponential in log(p)",
              "uses_projected_or_supplied_potentials": False}
    if not args.small_only:
        if (args.n < 1 or args.n & (args.n - 1) or args.p <= 2
                or not is_prime(args.p)
                or pow(args.root, args.n, args.p) != args.p - 1):
            raise ValueError("need dyadic n, prime p, and root of exact order 2n")
        generators = [pow(args.root, index, args.p) for index in range(args.n)]
        report["native_root"] = args.root
        report["runs"] = []
        for description in args.order or ("natural", "even-odd"):
            result = solve(generators, args.p, parse_order(description, args.n),
                           count_shell=not args.no_shell_count)
            assert evaluate(result["witness"], args.root, args.p) == 0
            result["order_description"] = description
            report["runs"].append(result)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
