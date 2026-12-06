"""Contract two whole-site allocations through their actual raw native rows."""

from collections import Counter
from itertools import product
from math import comb

from joint_raw_target import brute_words
from overflow_regression_cuts import first_overflow, terminal_targets


def center(value, p):
    return (value + p // 2) % p - p // 2


def site_records(weight, digits, p, modes):
    rows = []
    for f in digits:
        choices = list(product((0, 1), repeat=2)) if f else [(0, 0)]
        raw = center(weight * f, p)
        for a, b in choices:
            fields = {"parent": raw, "exchange": (a - b) * raw}
            labels = tuple(fields[mode] for mode in modes)
            rows.append((labels, (f, a, b)))
    return rows


def add_state(table, key, count, witness):
    if key in table:
        old, retained = table[key]
        table[key] = (old + count, retained)
    else:
        table[key] = (count, witness)


def target_tape(sites, target, base, grade, cap, distinct):
    fields = len(target)
    minima = [tuple(min(a[j] for a, _ in row) for j in range(fields)) for row in sites]
    shifted = [
        [(tuple(x - c for x, c in zip(a, lo)), v) for a, v in row]
        for row, lo in zip(sites, minima)
    ]
    target = tuple(target[j] - sum(lo[j] for lo in minima) for j in range(fields))
    totals = [sum(max(s[j] for s, _ in row) for row in shifted) for j in range(fields)]
    if any(u < 0 or u > bound for u, bound in zip(target, totals)):
        return 0, 0, None
    width = 1
    upper = max(totals)
    while upper >= base:
        upper //= base
        width += 1
    born = [[] for _ in range(width)]
    for i, row in enumerate(shifted):
        start = 0
        while any(any(q) for q, _ in row) and all(
            all(v % base == 0 for v in q) for q, _ in row
        ):
            row = [(tuple(v // base for v in q), x) for q, x in row]
            start += 1
        born[start].append((i, row))

    zero = (0,) * fields
    states = {(zero, (), 0, 0, 0, False): (1, ())}
    peak = 1
    for row in range(width):
        for i, options in born[row]:
            nxt = {}
            for (carry, bag, energy, u, v, changed), (count, witness) in states.items():
                for q, (f, a, b) in options:
                    d = f * f
                    new_e, new_u, new_v = energy + d, u + a * d, v + b * d
                    if (
                        max(new_u, new_v, new_e - new_u, new_e - new_v) > cap
                        or new_e > grade
                    ):
                        continue
                    if any(q):
                        selected = dict(bag)
                        selected[q] = selected.get(q, 0) + 1
                        tail = tuple(sorted(selected.items()))
                    else:
                        tail = bag
                    key = (carry, tail, new_e, new_u, new_v, changed or a != b)
                    add_state(nxt, key, count, witness + ((i, f, a, b),))
            states = nxt
            peak = max(peak, len(states))

        want = tuple(t % base for t in target)
        target = tuple(t // base for t in target)
        nxt = {}
        for (carry, bag, e, u, v, changed), (count, witness) in states.items():
            raw_digit = list(carry)
            merged = Counter()
            for q, multiplicity in bag:
                for j, value in enumerate(q):
                    raw_digit[j] += (value % base) * multiplicity
                tip = tuple(value // base for value in q)
                if any(tip):
                    merged[tip] += multiplicity
            step = [
                divmod(value - digit, base) for value, digit in zip(raw_digit, want)
            ]
            if any(
                remainder or not 0 <= carry_out <= len(sites)
                for carry_out, remainder in step
            ):
                continue
            key = (
                tuple(q for q, _ in step),
                tuple(sorted(merged.items())),
                e,
                u,
                v,
                changed,
            )
            add_state(nxt, key, count, witness)
        states = nxt
        peak = max(peak, len(states))

    total = 0
    witness = None
    for (carry, bag, e, _, _, changed), (count, record) in states.items():
        if not any(carry) and not bag and e == grade and (changed or not distinct):
            total += count
            witness = tuple(record_item[1:] for record_item in sorted(record))
    return total, peak, witness


def native_contraction(row, alphabets, p, modes, grade, cap, base, distinct):
    sites = [
        site_records(weight, options, p, modes)
        for weight, options in zip(row, alphabets)
    ]
    vectors = range(-(grade // 2), grade // 2 + 1)
    total, peak, witness = 0, 0, None
    for carries in product(vectors, repeat=len(modes)):
        count, width, record = target_tape(
            sites, tuple(p * c for c in carries), base, grade, cap, distinct
        )
        total += count
        peak = max(peak, width)
        if record is not None:
            witness = record
    if witness is not None:
        check_record(row, witness, p, modes, grade, cap, distinct)
    return total, peak, witness


def check_record(row, record, p, modes, grade, cap, distinct):
    assert sum(f * f for f, _, _ in record) == grade
    left = sum(a * f * f for f, a, _ in record)
    other = sum(b * f * f for f, _, b in record)
    assert max(left, other, grade - left, grade - other) <= cap
    assert not distinct or any(a != b for _, a, b in record)
    if "parent" in modes:
        assert sum(h * f for h, (f, _, _) in zip(row, record)) % p == 0
    if "exchange" in modes:
        assert sum(h * f * (a - b) for h, (f, a, b) in zip(row, record)) % p == 0


def first_shell():
    n, p, root, grade = 8, 17, 3, 3
    row = [pow(root, i, p) for i in range(n)]
    q = Counter(
        sum(x * x for x in f)
        for f in brute_words(n, grade)
        if any(f) and sum(x * a for x, a in zip(f, row)) % p == 0
    )
    assert q == {3: 32}
    alphabet = [(-1, 0, 1)] * n
    specs = [
        (("parent",), False, 32 * 6**2),
        (("exchange",), True, 32 * 6),
        (("parent", "exchange"), True, 0),
    ]
    for modes, distinct, expected in specs:
        total, peak, _ = native_contraction(
            row, alphabet, p, modes, grade, 2, 2, distinct
        )
        assert total == expected
        print(
            f"p={p} first shell {modes}: {total:,} ordered pairs, peak states {peak:,}"
        )


def occupied_simultaneous():
    n, p, root, grade = 8, 17, 3, 5
    row = [pow(root, i, p) for i in range(n)]
    actual = 0
    for parent in product((-1, 0, 1), repeat=n):
        kept = [i for i, digit in enumerate(parent) if digit]
        if len(kept) != grade or sum(x * a for x, a in zip(parent, row)) % p:
            continue
        # Separate audit only. The synchronization transfer has no half labels.
        audit = Counter()
        for flags in product((0, 1), repeat=grade):
            if sum(flags) in (2, 3):
                audit[sum(a * row[i] * parent[i] for a, i in zip(flags, kept)) % p] += 1
        actual += sum(number * (number - 1) for number in audit.values())
    total, peak, witness = native_contraction(
        row, [(-1, 0, 1)] * n, p, ("parent", "exchange"), grade, 3, 2, True
    )
    assert total == actual == 1408 and witness is not None
    print(
        f"p={p} grade {grade} positive simultaneous check: {total:,} ordered pairs, peak states {peak:,}"
    )


def large_cube_audit(both):
    # The raw row is 1,2,...,2^14,-1. A nonzero ternary zero-sum
    # chooses a largest bit j, all lower bits with opposite sign, and last.
    count = 0
    native_parent = [1] * 14 + [-1, -1]
    for highest in range(15):
        switched = list(range(highest + 1)) + [15]
        base_e = [1] * (highest + 1) + [4]
        k = [-1] * highest + [1, 1]
        free = 14 - highest
        if both:
            for parent_sign in (-1, 1):
                for d_sign in (-1, 1):
                    left = sum(
                        e
                        for i, d, e in zip(switched, k, base_e)
                        if parent_sign * native_parent[i] == d_sign * d
                    )
                    right = sum(base_e) - left
                    count += sum(
                        comb(free, u)
                        for u in range(free + 1)
                        if left + u in (9, 10) and right + u in (9, 10)
                    )
        else:
            for left in range(sum(base_e) + 1):
                choices = sum(
                    comb(highest + 1, u)
                    for u in (left, left - 4)
                    if 0 <= u <= highest + 1
                )
                right = sum(base_e) - left
                count += (
                    2
                    * (2**free)
                    * choices
                    * sum(
                        comb(free, u)
                        for u in range(free + 1)
                        if left + u in (9, 10) and right + u in (9, 10)
                    )
                )
    return count


def large_cube():
    n, p, root, grade = 16, 65537, 2, 19
    row = [pow(root, i, p) for i in range(n)]
    scale, _, edges, _, _ = first_overflow(row, p, grade, 1)
    assert scale == 1
    state = (0, 0)
    magnitudes = [1] * 15 + [2]
    for row_edges, b in zip(edges, magnitudes):
        outgoing = {(src, digit): (dst, error) for src, dst, digit, error in row_edges}
        plus = outgoing[state, b]
        minus = outgoing[state, -b]
        assert plus == (minus[0], -minus[1])
        state = plus[0]
    assert state == (grade, 0) and (state, 0) in set(terminal_targets(edges, p, scale))
    counts = 2 * (2 * (comb(15, 9) + comb(15, 5))) ** 2
    specs = [
        (("parent",), False, counts),
        (("exchange",), True, large_cube_audit(False)),
        (("parent", "exchange"), True, large_cube_audit(True)),
    ]
    for modes, distinct, expected in specs:
        alphabet = [(-a, a) for a in magnitudes]
        total, peak, _ = native_contraction(
            row, alphabet, p, modes, grade, 10, 2, distinct
        )
        assert total == expected
        print(
            f"p={p} grade {grade} {modes}: {total:,} ordered pairs, peak states {peak:,}"
        )


if __name__ == "__main__":
    first_shell()
    large_cube()
    occupied_simultaneous()
