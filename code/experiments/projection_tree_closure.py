"""Measure exact and finite-defect tree closures on conductor affine flags."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod

from flint import fmpz_mat, fmpz_mod_ctx, fmpz_mod_mat
from projection_glue_buckets import (
    chain,
    coordinates,
    direct_sum,
    install,
    pivot_rows,
    replay,
)


def quotient_stats(big, small):
    rows, cols = len(small), len(big)
    assert rows <= cols
    if rows == 0:
        return cols, 1
    if big == small:
        return 0, 1
    pr = pivot_rows(big)
    snf = fmpz_mat([coordinates(row, pr) for row in small]).snf()
    return cols - rows, prod(abs(int(snf[i, i])) for i in range(rows))


def maximum_tree(size, weights):
    components = list(range(size))
    tree = []
    for (a, b), _ in sorted(weights.items(), key=lambda item: item[1], reverse=True):
        if components[a] == components[b]:
            continue
        previous, new = components[a], components[b]
        components = [new if c == previous else c for c in components]
        tree.append((a, b))
    assert len(tree) == size - 1
    return tree


def prime_saturation_lift(lifts, prime):
    if not lifts:
        return None
    count = len(lifts)
    matrix = fmpz_mod_mat(lifts, fmpz_mod_ctx(prime)).transpose()
    reduced, rank = matrix.rref()
    assert rank in {count, count - 1}
    if rank == count:
        return None
    pivots = [next(j for j in range(count) if reduced[i, j]) for i in range(rank)]
    free = next(j for j in range(count) if j not in pivots)
    coefficients = [0] * count
    coefficients[free] = 1
    for i, j in enumerate(pivots):
        coefficients[j] = int(-reduced[i, free])
    numerator = [replay.dot(coefficients, column) for column in zip(*lifts)]
    assert all(value % prime == 0 for value in numerator)
    return tuple(value // prime for value in numerator)


def inspect_prime_visibility(lifts, readings, prime, powers, degree, active, stats):
    """Record first native visibility per coalition while the prime check is live."""
    u = prime_saturation_lift(lifts, prime)
    if u is None:
        return {}, len(lifts)
    assert replay.dot(u, powers) % prime
    sites = [(j,) for j in range(active)] + list(combinations(range(active), 2))
    coordinates_by_group = {
        group: tuple(j * degree + k for j in group for k in range(degree))
        for group in sites
    }
    chains = {
        group: chain(lifts, columns, stats)
        for group, columns in coordinates_by_group.items()
    }
    first = {}
    for depth, (v, read) in enumerate(zip(lifts, readings)):
        remaining = len(lifts) - depth
        for group, columns in coordinates_by_group.items():
            projected = tuple(u[k] for k in columns)
            pivots = pivot_rows(chains[group][depth])
            if any(replay.quotient_remainder(projected, pivots)):
                first.setdefault(group, remaining)
            else:
                assert group not in first
        audit = prime_saturation_lift(lifts[depth:], prime)
        assert audit is not None and replay.dot(audit, powers) % prime
        reading = replay.dot(read, u)
        coefficient = int(prime * reading)
        assert prime * reading == coefficient
        if coefficient % prime:
            assert prime_saturation_lift(lifts[depth + 1 :], prime) is None
            return first, remaining - 1
        u = tuple(x - int(reading) * y for x, y in zip(u, v))
    raise AssertionError("A live prime quotient must disappear at rank zero")


def inspect(lifts, degree, active, stats, first_plan=False):
    width = len(lifts)
    lane_sites = [tuple(range(j * degree, (j + 1) * degree)) for j in range(active)]
    lanes = [chain(lifts, sites, stats) for sites in lane_sites]
    pairs = {
        (j, k): chain(lifts, lane_sites[j] + lane_sites[k], stats)
        for j, k in combinations(range(active), 2)
    }
    checks = []
    for depth in range(width + 1):
        marginal = tuple(
            (0,) * (j * degree) + row + (0,) * ((active - j - 1) * degree)
            for j, lane in enumerate(lanes)
            for row in lane[depth]
        )
        full_rank, full_torsion = quotient_stats(marginal, tuple(lifts[depth:]))
        edge = {
            (j, k): quotient_stats(
                direct_sum(lanes[j][depth], lanes[k][depth], degree), pair[depth]
            )
            for (j, k), pair in pairs.items()
        }
        tree = maximum_tree(active, edge)
        tree_rank = sum(edge[e][0] for e in tree)
        tree_torsion = prod(edge[e][1] for e in tree)
        assert tree_rank <= full_rank
        if tree_rank != full_rank:
            defect = 0
        else:
            assert full_torsion % tree_torsion == 0
            defect = full_torsion // tree_torsion
        stats["tree_closure_checks"] += 1
        if first_plan and defect == 1:
            marg = [x[depth] for x in lanes]
            edge = {e: pairs[e][depth] for e in tree}
            return depth, marg, edge
        checks.append((width - depth, defect))
    return checks


def backwards_tree(size, edges):
    neighbors = [[] for _ in range(size)]
    for a, b in edges:
        neighbors[a].append(b)
        neighbors[b].append(a)
    children = [[] for _ in range(size)]
    bfs = [0]
    parent = [-1] * size
    for lane in bfs:
        for neighbor in neighbors[lane]:
            if neighbor != parent[lane]:
                parent[neighbor] = lane
                children[lane].append(neighbor)
                bfs.append(neighbor)
    assert len(bfs) == size
    return bfs, children


def terminal_plan(lifts, grades, degree, stats):
    local = [replay.small_grade_words(degree, e, 4096) for e in grades]
    if any(x is None for x in local):
        return None
    depth, marg, edge = inspect(lifts, degree, len(grades), stats, first_plan=True)
    marg = [pivot_rows(b) for b in marg]
    tables = [defaultdict(list) for _ in local]
    for j, words in enumerate(local):
        for i, word in enumerate(words):
            tables[j][replay.quotient_remainder(word, marg[j])].append(i)
            stats["tree_prep_domain_entries"] += 1
    keys = {}
    zero = (0,) * degree
    for (a, b), basis in edge.items():
        piv = pivot_rows(basis)
        left = [replay.quotient_remainder(word + zero, piv) for word in local[a]]
        right = [replay.quotient_remainder(zero + word, piv) for word in local[b]]
        keys[a, b] = piv, {a: left, b: right}
        stats["tree_prep_glue_entries"] += len(left) + len(right)
    bfs, children = backwards_tree(len(local), edge)
    return depth, local, marg, tables, keys, bfs, children


def tree_complete(plan, origin, degree, stats):
    _depth, local, marg, tables, keys, bfs, children = plan
    domains = []
    for j, table in enumerate(tables):
        word = tuple(origin[j * degree : (j + 1) * degree])
        domain = table.get(replay.quotient_remainder(word, marg[j]), ())
        if not domain:
            stats["tree_empty_local_domain"] += 1
            return
        domains.append(domain)
    nonempty = [() for _ in bfs]
    choices = {}
    for lane in reversed(bfs):
        tests = []
        for child in children[lane]:
            edge = tuple(sorted((lane, child)))
            piv, by_word = keys[edge]
            a, b = edge
            physical = tuple(origin[a * degree : (a + 1) * degree]) + tuple(
                origin[b * degree : (b + 1) * degree]
            )
            target = replay.quotient_remainder(physical, piv)
            bucket = defaultdict(list)
            for j in nonempty[child]:
                bucket[by_word[child][j]].append(j)
                stats["tree_message_entries"] += 1
            tests.append((child, piv, target, by_word[lane], bucket))
        nonempty_here = []
        for i in domains[lane]:
            all_choices = []
            for child, piv, target, local_keys, bucket in tests:
                key = replay.quotient_remainder(
                    tuple(x - y for x, y in zip(target, local_keys[i])), piv
                )
                selection = bucket.get(key)
                stats["tree_message_queries"] += 1
                if not selection:
                    break
                all_choices.append((child, selection))
            else:
                choices[lane, i] = all_choices
                nonempty_here.append(i)
        nonempty[lane] = nonempty_here
        if not nonempty_here:
            stats["tree_empty_messages"] += 1
            return

    def fill(lane, variants):
        for i in variants:
            for assignments in product(
                *(fill(j, values) for j, values in choices[lane, i])
            ):
                yield ((lane, local[lane][i]),) + tuple(
                    t for a in assignments for t in a
                )

    for assignment in fill(0, nonempty[0]):
        stats["tree_final_words"] += 1
        yield tuple(x for _, word in sorted(assignment) for x in word)


def install_terminal_search():
    install(classify=False)
    original_guards = replay.projection_guards
    plans = {}

    def flagged_guards(lifts, grades, degree, stats, use_pairs=False, limit=4096):
        guards = original_guards(lifts, grades, degree, stats, use_pairs, limit)
        plans.clear()
        if len(grades) > 2:
            plans[id(lifts)] = terminal_plan(lifts, grades, degree, stats), degree
        return guards

    base_membership = replay.projected_membership

    def tree_walk(flag, origin, metrics, cap, stats, edit_limit=None, guards=None):
        lifts, readings, lengths, link = flag
        if id(lifts) not in plans or plans[id(lifts)][0] is None:
            yield from original_walk(
                flag, origin, metrics, cap, stats, edit_limit, guards
            )
            return
        assert edit_limit is None
        plan, degree = plans[id(lifts)]
        depth_terminal = plan[0]
        offsets = [replay.dot(row, origin) for row in readings]
        initial = replay.real_minimum(flag, origin, metrics)
        coordinates = []

        def visit(depth, lower, edits):
            stats["nodes"] += 1
            if depth == depth_terminal:
                stats["tree_affine_calls"] += 1
                translation = tuple(
                    origin[j] + sum(k * row[j] for k, row in zip(coordinates, lifts))
                    for j in range(len(origin))
                )
                for word in tree_complete(plan, translation, degree, stats):
                    remainder = tuple(w - t for w, t in zip(word, translation))
                    full_edits = edits
                    for i in range(depth, len(lifts)):
                        k = int(replay.dot(readings[i], remainder))
                        offset = replay.dot(
                            readings[i], tuple(w - r for w, r in zip(word, remainder))
                        )
                        nearest = int((-offset + replay.fmpq(1, 2)).floor())
                        full_edits += abs(k - nearest)
                        remainder = tuple(
                            r - k * v for r, v in zip(remainder, lifts[i])
                        )
                    assert not any(remainder)
                    yield word, full_edits
                return
            for sites, pivots, left, right, memo in guards[depth]:
                physical = tuple(
                    origin[j] + sum(k * row[j] for k, row in zip(coordinates, lifts))
                    for j in sites
                )
                stats["projection_queries"] += 1
                target = replay.quotient_remainder(physical, pivots)
                if not base_membership(target, pivots, left, right, memo, stats):
                    stats["projection_rejections"] += 1
                    return
            offset = offsets[depth] + replay.dot(link[depth], coordinates)
            length = lengths[depth]
            low, high = replay.integral_interval(-offset, (cap - lower) * length)
            if low > high:
                stats["empty_intervals"] += 1
                return
            for reading, edit in replay.nearest_order(-offset, low, high):
                increment = (reading + offset) ** 2 / length
                coordinates.append(reading)
                yield from visit(depth + 1, lower + increment, edits + edit)
                coordinates.pop()

        if initial <= cap:
            yield from visit(0, initial, 0)

    original_walk = replay.affine_walk
    replay.projection_guards = flagged_guards
    replay.affine_walk = tree_walk


def finite_defect_control():
    standard = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    basis = ((1, 1, 1), (0, 2, -2), (0, 0, 6))
    assert quotient_stats(standard, basis) == (0, 12)
    all_hnf = tuple(tuple(map(int, row)) for row in fmpz_mat(basis).hnf().tolist())
    all_pivots = pivot_rows(all_hnf)
    groups = {
        (a, b): quotient_stats(((1, 0), (0, 1)), chain(basis, (a, b), Counter())[0])
        for a, b in combinations(range(3), 2)
    }
    assert all(stat == (0, 2) for stat in groups.values())

    signs = (-1, 1)
    dp = Counter()
    for x, y in product(signs, repeat=2):
        y_label = 2 * (y - x) % 3
        z_labels = Counter((z - y) % 3 for z in signs)
        for z_label, count in z_labels.items():
            dp[(y_label + z_label) % 3] += count
    native = [
        word
        for word in product(signs, repeat=3)
        if not any(replay.quotient_remainder(word, all_pivots))
    ]
    assert dp[0] == len(native) == 2
    print(
        "Finite-defect control: pair tree order 4, full order 12, label group 3, native sign words 2/8."
    )


def run(visibility=False):
    n, prime, root, lanes = 64, 67073, 1266, 8
    weights = tuple(pow(root, i, prime) for i in range(n))
    degree = n // lanes
    cap = min(map(replay.energy, replay.native_rows(prime, weights))) - 1
    assert cap == 4
    winning = {
        tuple(sum(x * x for x in word[j::lanes]) for j in range(lanes))
        for word in replay.cap_four_audit(weights, prime)
    }
    stats = Counter()
    hist = Counter()
    for profile in replay.grade_profiles(lanes, cap):
        active = [j for j, e in enumerate(profile) if e]
        if not active or (not visibility and len(active) < 3):
            continue
        sites = [j + lanes * k for j in active for k in range(degree)]
        powers = [weights[i] for i in sites]
        local = [profile[j] for j in active]
        equations = replay.cut_profile(
            powers, prime, local, degree, stats, signed=False
        )
        if equations is None:
            continue
        basis = replay.section_basis(equations, powers, prime)
        section = replay.grade_parity(basis, local, degree)
        if section is None:
            continue
        _, basis = section
        metrics = [replay.fmpq(1, e) for e in local for _ in range(degree)]
        flag = replay.compile_flag(basis, metrics)
        if visibility:
            first, lost = inspect_prime_visibility(
                flag[0], flag[1], prime, powers, degree, len(active), stats
            )
            single = max(
                (r for group, r in first.items() if len(group) == 1), default=0
            )
            pair = max((r for group, r in first.items() if len(group) == 2), default=0)
            hist[len(active), single, pair, lost] += 1
            if profile in winning:
                print(
                    "Winning profile: ", profile, "visibility/lost", single, pair, lost
                )
            continue
        checks = inspect(flag[0], degree, len(active), stats)
        first_exact = next(r for r, d in checks if d == 1)
        first_finite = next((r, d) for r, d in checks if d)
        first_small = next((r, d) for r, d in checks if 1 <= d <= 16)
        hist[len(active), first_exact, first_small] += 1
        if profile in winning:
            print(
                "Winning profile:",
                profile,
                "rank",
                len(flag[0]),
                "first finite/small/exact",
                first_finite,
                first_small,
                first_exact,
                flush=True,
            )
    if visibility:
        summary = Counter()
        for (size, single, pair, _), count in hist.items():
            summary[size, bool(single), bool(pair)] += count
        print(
            "Native visibility (lanes, singleton ever, pair ever):",
            sorted(summary.items()),
        )
        print(
            "Pair events (lanes, first singleton/pair rank, rank after loss):",
            sorted((key, count) for key, count in hist.items() if key[2]),
        )
    else:
        print(
            "Tree thresholds (lanes, rank at first exact, (rank, defect) first <=16):",
            sorted(hist.items()),
        )
    print("Stats", stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--terminal", action="store_true")
    mode.add_argument("--visibility", action="store_true")
    args = parser.parse_args()
    finite_defect_control()
    if args.terminal:
        install_terminal_search()
        replay.run(64, 67073, 1266, 8, parity=True, signed=False, projection=2)
    else:
        run(visibility=args.visibility)
