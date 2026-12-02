"""Exact replay of the finite predicate in QUANTILE_JOIN.md.

Checks interval counts, modular wrap, energy cutoffs, tied rank-chunk
endpoints and equality with exhaustive joining in 512 deterministic cases.
The two exponent certificates use integer arithmetic. This is a classical
predicate replay, not a quantum simulation or a general SVP implementation.

Run: python3 experiments/quantile_join.py
"""

from bisect import bisect_left
from collections import Counter, defaultdict
from random import Random


def modular_ranges(value, lower, upper, modulus):
    """Right-key intervals for lower <= (value + right_key) % modulus <= upper."""
    start = (lower - value) % modulus
    end = (upper - value) % modulus
    if start <= end:
        return [(start, end)]
    return [(start, modulus - 1), (0, end)]


def prepare_side(left_rows, right_rows, energy_cap):
    """Group right records by energy, then sort each bin by (key, index)."""
    energy_bins = defaultdict(list)
    for key, energy, index in right_rows:
        energy_bins[energy].append((key, index))
    sorted_bins = [
        (energy, sorted(records)) for energy, records in energy_bins.items()
    ]
    return left_rows, sorted_bins, energy_cap


def interval_report(side, lower, upper, modulus, materialize):
    """Count or report all valid intermediate records in a closed key interval."""
    left_rows, right_bins, energy_cap = side
    count = 0
    output = []
    for left_key, left_energy, left_index in left_rows:
        for right_energy, right_records in right_bins:
            if left_energy + right_energy > energy_cap:
                continue
            for start_key, end_key in modular_ranges(
                left_key, lower, upper, modulus
            ):
                # Indices are nonnegative, so -1 sorts before every equal key.
                start = bisect_left(right_records, (start_key, -1))
                end = bisect_left(right_records, (end_key + 1, -1))
                count += end - start
                if materialize:
                    output.extend(
                        ((left_key + right_key) % modulus, left_index, right_index)
                        for right_key, right_index in right_records[start:end]
                    )
    return output if materialize else count


def equal_key_matches(pair_of_tables):
    """Return every root match, retaining both half-list record identifiers."""
    grouped_sides = [defaultdict(list) for _ in pair_of_tables]
    for groups, records in zip(grouped_sides, pair_of_tables):
        for key, left_index, right_index in records:
            groups[key].append((left_index, right_index))
    return {
        (key, left_record, right_record)
        for key in grouped_sides[0]
        for left_record in grouped_sides[0][key]
        for right_record in grouped_sides[1][key]
    }


def replay_case(rng, modulus, half_list_size, window, chunk_size):
    def random_rows():
        return [
            (rng.randrange(modulus), rng.randrange(6), index)
            for index in range(half_list_size)
        ]

    input_sides = [
        (random_rows(), random_rows(), rng.randrange(2, 10)) for _ in range(2)
    ]
    prepared_sides = [prepare_side(*side) for side in input_sides]
    window_lower, window_upper = window

    # This independent reference explicitly forms every pair before filtering.
    exhaustive_sides = [
        [
            ((left_key + right_key) % modulus, left_index, right_index)
            for left_key, left_energy, left_index in left_rows
            for right_key, right_energy, right_index in right_rows
            if window_lower
            <= (left_key + right_key) % modulus
            <= window_upper
            and left_energy + right_energy <= energy_cap
        ]
        for left_rows, right_rows, energy_cap in input_sides
    ]

    def prefix_count(endpoint):
        if endpoint < window_lower:
            return 0
        return sum(
            interval_report(side, window_lower, endpoint, modulus, False)
            for side in prepared_sides
        )

    for endpoint in range(window_lower, window_upper + 1):
        assert prefix_count(endpoint) == sum(
            key <= endpoint
            for side in exhaustive_sides
            for key, _, _ in side
        )

    def select_key(rank):
        """Return the key at a one-based rank in the combined sorted multiset."""
        lower, upper = window_lower, window_upper
        while lower < upper:
            midpoint = (lower + upper) // 2
            if prefix_count(midpoint) >= rank:
                upper = midpoint
            else:
                lower = midpoint + 1
        return lower

    reported_matches = set()
    total_records = prefix_count(window_upper)
    largest_fiber = max(
        (
            count
            for side in exhaustive_sides
            for count in Counter(row[0] for row in side).values()
        ),
        default=0,
    )
    for first_rank in range(0, total_records, chunk_size):
        lower = select_key(first_rank + 1)
        upper = select_key(min(total_records, first_rank + chunk_size))
        reported_sides = [
            interval_report(side, lower, upper, modulus, True)
            for side in prepared_sides
        ]
        assert sum(map(len, reported_sides)) <= chunk_size + 4 * largest_fiber
        reported_matches.update(equal_key_matches(reported_sides))
    assert reported_matches == equal_key_matches(exhaustive_sides)
    return total_records, len(reported_matches)


def check_exponent_certificates():
    numerator = 15971224611
    denominator = 15420489700
    assert (
        numerator**150000 * 56**5151
        < denominator**150000 * 2**37508
    )
    assert (
        numerator**50000 * 56**1717
        < denominator**50000 * 2**12503
    )


def main():
    rng = Random(752850)
    total_records = 0
    total_matches = 0
    for _ in range(512):
        modulus = rng.choice([3, 5, 7, 11, 17, 31, 101])
        lower = rng.randrange(modulus)
        upper = rng.randrange(lower, modulus)
        half_list_size = rng.randrange(1, 19)
        chunk_size = rng.randrange(1, 9)
        records, matches = replay_case(
            rng, modulus, half_list_size, (lower, upper), chunk_size
        )
        total_records += records
        total_matches += matches
    check_exponent_certificates()
    print(
        f"512 exact cases, {total_records} interval records, "
        f"{total_matches} matching pairs; both rational exponent bounds passed"
    )


if __name__ == "__main__":
    main()
