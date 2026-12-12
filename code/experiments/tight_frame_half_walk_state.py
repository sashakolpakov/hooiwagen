"""Price the first tight-frame overflow by joining two bounded signed walks."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd

from flint import fmpq_mat, fmpz_mat

from bounded_overlap_diamonds import GradeGraph, Physical, frame_bounds, symbol_graph
from folded_anchor_windows import energy, evaluate, integer_rows
from native_failed_response import ball
from rational_tight_orbit_frame import construct_frame
from rectangular_prefix_overflow import first_window


def tight_frame(n, prime, omega):
    cap, original, values, certificate = construct_frame(n, prime, omega)
    integral = fmpz_mat([[int(q) for q in row] for row in values.tolist()])
    assert fmpq_mat(integral) == values
    image, change = integral.hnf(transform=True)
    return certificate, cap, integer_rows(change * original), integer_rows(image)


def quotient_readings(physical, image_index):
    # When the index is E, any character surjecting onto Z/E tests membership.
    # Otherwise keep the full HNF coordinates. Only attained keys are stored.
    exponent = physical.den
    if exponent == image_index:
        for j, column in enumerate(zip(*physical.check)):
            if gcd(exponent, *column) == 1:
                return [(x % exponent,) for x in column], j
    return physical.check, None


def half_walks(offset, length, windows, budget, readings, exponent, stats, work_cap):
    m = len(next(iter(windows)))
    digits = sorted({row[0] for row in windows})

    def visit(prefix, grade, syndrome):
        stats["half-prefix visits"] += 1
        if stats["half-prefix visits"] > work_cap:
            raise RuntimeError("half-prefix budget exceeded")
        if len(prefix) == length:
            yield prefix, grade, syndrome
            return
        row = readings[offset + len(prefix)]
        for digit in digits:
            total = grade + digit * digit
            if total > budget:
                continue
            extended = prefix + (digit,)
            if len(extended) >= m and extended[-m:] not in windows:
                continue
            new_syndrome = tuple((x + digit*y) % exponent for x, y in zip(syndrome, row))
            yield from visit(extended, total, new_syndrome)

    yield from visit((), 0, (0,) * len(readings[0]))


def arm_audit(n, windows, budget, physical, work_cap):
    origins, transitions = symbol_graph(windows)
    # Per-origin graded vertices <= |states|*(n+1)*(1+budget).
    vertex_bound = len(origins)**2 * (n+1) * (budget+1)
    if vertex_bound > work_cap:
        raise RuntimeError("arm graph vertex budget exceeded")
    differences = set()
    stats = Counter()
    for origin in origins:
        graph = GradeGraph(n, origin, transitions, budget)
        stats["vertices"] += len(graph.nodes)
        stats["edges"] += graph.edges
        for end in graph.terminal:
            stats["signed paths counted"] += graph.count[end]
            serial = graph.serial_differences(end)
            stats["serial probes"] += len(serial)
            differences.update(serial)
            for change in graph.reference_differences(end, stats):
                if stats["additional merging-arm probes"] > work_cap:
                    raise RuntimeError("arm probe budget exceeded")
                differences.add(change)
    orders = Counter()
    best = None
    for change in differences:
        word, order = physical.probe(change, True)
        orders[order] += 1
        value = energy(word)
        best = value if best is None else min(best, value)
    print("all merging-arm probes", dict(stats), "distinct orders", dict(sorted(orders.items())),
          "least lifted energy", best)


def run(n, frontier, work_cap):
    prime, omega = {4: (41, 3), 8: (3217, 279)}[n]
    certificate, cap, basis, image = tight_frame(n, prime, omega)
    print(certificate)
    lower, upper, psd_tests = frame_bounds(basis, image)
    grade_cap = int(upper * cap)
    widths, prefix_work, window_list = first_window(basis, image, cap, frontier)
    assert prefix_work["history cap drops"] == 0
    windows = set(window_list)
    m = len(window_list[0])
    assert m <= n//2
    physical = Physical(basis, image)
    index = abs(int(fmpz_mat(image).det()))
    readings, column = quotient_readings(physical, index)
    print("first widths", widths, "prefix work", dict(prefix_work), "windows", len(windows),
          "frame bounds", lower, upper, "PSD tests", psd_tests, "reading grade cap", grade_cap,
          "image index", index, "injective HNF character column, zero-based", column)
    # The first reference arm at each node depends on edge traversal order.
    arm_audit(n, window_list, grade_cap, Physical(basis, image), work_cap)

    left = defaultdict(list)
    stats = Counter()
    def half(offset):
        return half_walks(offset, n//2, windows, grade_cap, readings, physical.den,
                          stats, work_cap)
    for prefix, grade, key in half(0):
        left[key].append((prefix, grade))
        stats["left half walks"] += 1
    stats["left occupied keys"] = len(left)
    right_keys = set()
    full_profile = Counter()
    accepted = []
    for suffix, right_grade, key in half(n//2):
        stats["right half walks"] += 1
        right_keys.add(key)
        opposite = tuple(-v % physical.den for v in key)
        for prefix, left_grade in left.get(opposite, ()):
            stats["compatible pairs"] += 1
            if stats["compatible pairs"] > work_cap:
                raise RuntimeError("compatible pair budget exceeded")
            if right_grade + left_grade > grade_cap:
                continue
            digits = prefix + suffix
            around = digits + tuple(-v for v in digits)
            if not all(around[j:j+m] in windows for j in range(n)):
                continue
            stats["compatible within joint reading cap"] += 1
            if not any(digits):
                continue
            word, order = physical.probe(digits, False)
            assert order == 1 and evaluate(word, omega, prime) == 0
            value = energy(word)
            full_profile[value] += 1
            if value <= cap:
                accepted.append(word)
    stats["right occupied keys"] = len(right_keys)

    # The state uses the input incumbent as its only physical energy threshold.
    # Unrank gives a physical output. Ranking the same output clears its label.
    source = sorted(accepted)
    inverse = {word: rank for rank, word in enumerate(source)}
    assert len(inverse) == len(source) and all(inverse[word] == rank
                                               for rank, word in enumerate(source))
    print("joint work", dict(stats), "nonzero physical spectrum before cap",
          dict(sorted(full_profile.items())), "physical source size", len(source))

    # Independent original-coordinate sphere check only after preparing the table.
    identity = [[int(i == j) for j in range(n)] for i in range(n)]
    physical_ball, nodes = ball(identity, (0,)*n, Fraction(cap))
    native = [word for word in physical_ball if any(word) and evaluate(word, omega, prime) == 0]
    optimum = min(map(energy, native))
    true_minima = {word for word in native if energy(word) == optimum}
    assert set(source) <= set(native) and true_minima <= set(source)
    print("independent sphere nodes", nodes, "minimum", optimum, "minimum count", len(true_minima),
          "preparation mass", Fraction(len(true_minima), len(source)))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, choices=(4, 8), default=8)
    args = parser.parse_args()
    run(args.degree, 3 if args.degree == 8 else 7, 300_000)
