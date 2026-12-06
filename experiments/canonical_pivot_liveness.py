"""Acquire ordered half-grade keys after canonical pivot-cell liveness."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from math import isqrt

from congruence_dither_anchors import SplitBall, energy, native_rows
from native_ap_edge_separator import common_key_count
from raw_deficit_escape import add_hull, shifted, size
from target_arithmetic_join_trees import sparse_reference


def extend(cell, reading, target):
    hull, count = cell
    old, copies = target
    return add_hull(old, shifted(hull, reading)), copies + count


def end_geometry(weights, g, q, indices, work):
    """Exact hull and physical count in each final nonzero-position cell."""
    n = len(weights)
    pre = [{(0, 0): ((0, 0, 0), 1)}]
    end = [{} for _ in weights]
    for j in indices:
        nxt = {}
        for (e, r), cell in pre[-1].items():
            bound = isqrt(g - e)
            for d in range(-bound, bound + 1):
                stage = e + d * d
                a = weights[j] * d
                key = stage, (r + a) % q
                if stage == g:
                    assert d
                    dct, end_key = end[j], key[1]
                else:
                    dct, end_key = nxt, key
                dct[end_key] = extend(cell, a, dct.get(end_key, (None, 0)))
                work["hull moves"] += 1
        pre.append(nxt)
    assert len(pre) == n + 1
    return pre, end


def field_progression(a, p):
    low, _, d = a
    if d % p == 0:
        return low % p, 0, 1
    return low % p, d % p, min(p, size(a))


def boundary_bank(cells, block, work):
    n = len(cells)
    tree = {}

    def build(a, b):
        if b - a == 1:
            summary = {r: box for r, (box, _) in cells[a].items()}
        else:
            mid = (a + b) // 2
            summary = dict(build(a, mid))
            for r, box in build(mid, b).items():
                summary[r] = add_hull(summary.get(r), box)
                work["boundary hull unions"] += 1
        tree[a, b] = summary
        return summary

    build(0, n)

    def report(lo, hi):
        def visit(a, b):
            if b <= lo or hi <= a:
                return
            if lo <= a and b <= hi and b - a <= block:
                yield tree[a, b]
                return
            mid = (a + b) // 2
            yield from visit(a, mid)
            yield from visit(mid, b)

        return tuple(visit(0, n))

    return report


def relevant_cells(end, opposite, order, p, work, block):
    """Preflight against all compatible opposite final positions."""
    result = [set() for _ in end]
    future = {}
    report = boundary_bank(opposite, block, work) if block else None
    descending = order[0] > order[-1]
    for j in order:
        if report:
            alternatives = report(j + 1, len(end)) if descending else report(0, j)
        else:
            alternatives = (future,)
        for r, (box, count) in end[j].items():
            work["unfiltered words"] += count
            work["end cells"] += 1
            left = field_progression(box, p)
            for summary in alternatives:
                work["boundary block tests"] += 1
                for hull in summary.values():
                    work["AP meets"] += 1
                    if common_key_count(left, field_progression(hull, p), 0, p):
                        result[j].add(r)
                        work["viable words"] += count
                        break
                if r in result[j]:
                    break
        if not report:
            for r, (d, _) in opposite[j].items():
                future[r] = add_hull(future.get(r), d)
                work["boundary hull unions"] += 1
    return result


def eligible_words(weights, g, q, pre, admissible, indices, p, work):
    live = [set() for _ in pre]
    routes = [{} for _ in indices]
    for i in reversed(range(len(indices))):
        j = indices[i]
        for e, r in pre[i]:
            edges = []
            bound = isqrt(g - e)
            for d in range(-bound, bound + 1):
                work["liveness tests"] += 1
                stage = e + d * d
                dr = weights[j] * d
                residue = (r + dr) % q
                stop = stage == g
                if stop and residue in admissible[j]:
                    edges.append((d, dr, stage, residue, True))
                if not stop and (stage, residue) in live[i + 1]:
                    edges.append((d, dr, stage, residue, False))
            if edges:
                live[i].add((e, r))
                routes[i][e, r] = edges
    words = defaultdict(list)

    def visit(i, grade, residue, raw, used):
        for d, dr, new_grade, new_r, stop in routes[i].get((grade, residue), ()):
            work["half acquisition arcs"] += 1
            j = indices[i]
            new = used + ((j, d),) if d else used
            reading = (raw + dr) % p
            if stop:
                words[reading].append((j, new))
                work["acquired half words"] += 1
            else:
                visit(i + 1, new_grade, new_r, reading, new)

    visit(0, 0, 0, 0, ())
    return words


def amplitude(n, *entries):
    word = [0] * n
    for part in entries:
        for j, d in part:
            assert not word[j]
            word[j] = d
    return tuple(word)


def exact_boundary_join(n, left, right, p, work):
    words = set()
    for r, offers in left.items():
        work["ordered label lookups"] += 1
        rhs = sorted(right.get(-r % p, ()))
        if not rhs:
            continue
        boundaries = [j for j, _ in rhs]
        for j, u in offers:
            work["ordered key queries"] += 1
            start = bisect_right(boundaries, j)
            for _, v in rhs[start:]:
                word = amplitude(n, u, v)
                assert word not in words
                words.add(word)
    return words


def jump_preflight(weights, p, grade, left, right, work):
    n = len(weights)
    easy = (grade - 1) // 2
    options = [
        (d, e, grade - d * d - e)
        for d in range(-isqrt(grade), isqrt(grade) + 1)
        if d
        for e in range(easy + 1)
        if 0 <= grade - d * d - e <= easy
    ]
    wanted = {g for _, a, b in options for g in (a, b)}
    for tape in (left, right):
        work["unfiltered jump words"] += sum(
            count for (e, _), (_, count) in tape[-1].items() if e in wanted
        )
    left_need, right_need = {}, {}
    active = defaultdict(list)
    for j in range(n):
        a = defaultdict(list)
        b = defaultdict(list)
        for (e, r), (box, _) in left[j].items():
            a[e].append((r, field_progression(box, p)))
        for (e, r), (box, _) in right[n - 1 - j].items():
            b[e].append((r, field_progression(box, p)))
        for digit, g, h in options:
            target = -digit * weights[j] % p
            match = False
            for ra, left_box in a[g]:
                for rb, right_box in b[h]:
                    work["jump AP meets"] += 1
                    if common_key_count(left_box, right_box, target, p):
                        match = True
                        left_need[g, ra] = j
                        right_need.setdefault((h, rb), j)
            if match:
                active[j].append((digit, g, h))
    return active, left_need, right_need


def gated_light(weights, cap, q, p, indices, pre, requirements, work):
    live = [{} for _ in pre]
    routes = [{} for _ in indices]
    reverse = indices[0] > indices[-1]
    for i in reversed(range(len(indices))):
        j = indices[i]
        for e, r in pre[i]:
            edges = []
            count = 0
            bound = isqrt(cap - e)
            for d in range(-bound, bound + 1):
                work["jump liveness tests"] += 1
                stage = e + d * d
                add = weights[j] * d
                residue = (r + add) % q
                later = (stage, residue) in live[i + 1]
                end = d and (stage, residue) in requirements
                if end:
                    boundary = requirements[stage, residue]
                    end = j > boundary if reverse else j < boundary
                if later or end:
                    edges.append((d, add, stage, residue, end, later))
                    count += int(bool(end)) + live[i + 1].get((stage, residue), 0)
            if edges:
                live[i][e, r] = count
                routes[i][e, r] = edges
    words = defaultdict(lambda: defaultdict(list))
    if (0, 0) in requirements:
        words[0][0].append((len(indices) if reverse else -1, ()))
        work["acquired jump words"] += 1
    work["predicted jump words"] += live[0].get((0, 0), 0) + int((0, 0) in requirements)

    def visit(i, grade, residue, raw, used):
        for d, add, e1, r1, end, later in routes[i].get((grade, residue), ()):
            work["jump acquisition arcs"] += 1
            j = indices[i]
            new = used + ((j, d),) if d else used
            reading = (raw + add) % p
            if end:
                words[e1][reading].append((j, new))
                work["acquired jump words"] += 1
            if later:
                visit(i + 1, e1, r1, reading, new)

    visit(0, 0, 0, 0, ())
    return words


def one_pivot(n, weights, p, grade, q, pre, suf, work):
    active, left_need, right_need = jump_preflight(weights, p, grade, pre, suf, work)
    if not active:
        return set()
    cap = (grade - 1) // 2
    order = tuple(range(n))
    left = gated_light(weights, cap, q, p, order, pre, left_need, work)
    right = gated_light(weights, cap, q, p, order[::-1], suf, right_need, work)
    left = {
        e: {r: (sorted(v), sorted(a for a, _ in v)) for r, v in table.items()}
        for e, table in left.items()
    }
    right = {
        e: {r: (sorted(v), sorted(a for a, _ in v)) for r, v in table.items()}
        for e, table in right.items()
    }
    words = set()
    for j, weight in enumerate(weights):
        for d, a, b in active.get(j, ()):
            other = -d * weight % p
            a_cells, b_cells = left.get(a, {}), right.get(b, {})
            look_left = len(a_cells) <= len(b_cells)
            for r in a_cells if look_left else b_cells:
                work["one-pivot key trials"] += 1
                ra, rb = (r, (other - r) % p) if look_left else ((other - r) % p, r)
                if ra not in a_cells or rb not in b_cells:
                    continue
                v, ui = a_cells[ra]
                right_records, vi = b_cells[rb]
                for _, first in v[: bisect_left(ui, j)]:
                    for _, second in right_records[bisect_right(vi, j) :]:
                        word = amplitude(n, first, ((j, d),), second)
                        assert word not in words
                        words.add(word)
    return words


def price_grade(n, p, weights, grade, q, block):
    assert grade >= 1
    half = (grade + 1) // 2
    order = tuple(range(n))
    reverse = order[::-1]
    stats = Counter()
    a, end_left = end_geometry(weights, half, q, order, stats)
    b, end_right = end_geometry(weights, half, q, reverse, stats)
    result = set()
    if grade % 2 == 0:
        allow_left = relevant_cells(end_left, end_right, reverse, p, stats, block)
        allow_right = relevant_cells(end_right, end_left, order, p, stats, block)
        left = eligible_words(weights, half, q, a, allow_left, order, p, stats)
        right = eligible_words(weights, half, q, b, allow_right, reverse, p, stats)
        assert stats["viable words"] == stats["acquired half words"]
        result = exact_boundary_join(n, left, right, p, stats)
    jumps = one_pivot(n, weights, p, grade, q, a, b, stats)
    assert not (jumps & result)
    assert stats["predicted jump words"] == stats["acquired jump words"]
    return result, jumps, stats


def replay(n, p, omega, grade, q, block, through):
    weights = tuple((pow(omega, j, p) + p // 2) % p - p // 2 for j in range(n))
    inc = min(map(energy, native_rows(p, weights)))
    checked = Counter()
    for trial in range(1, inc + 1) if through else (grade,):
        result, jumps, stats = price_grade(n, p, weights, trial, q, block)
        if result or jumps:
            break
        checked.update(stats)
        print(f"p={p} grade={trial} exact=0 {dict(stats)}", flush=True)
    assert trial == grade
    combined = result | jumps
    assert all(
        energy(f) == grade and sum(x * w for x, w in zip(f, weights)) % p == 0
        for f in combined
    )
    known = (
        sparse_reference(p, weights, grade)
        if grade <= 4
        else {f for f in SplitBall(p, weights, grade).fiber(0, grade) if any(f)}
    )
    assert not any(energy(f) < grade for f in known) and combined == known
    print(
        f"n={n} p={p} LLL={inc} B={grade} mod={q} block={block} exact={len(combined)} "
        f"strict-between={len(result)} jump={len(jumps)} {dict(stats)}",
        flush=True,
    )
    if through:
        print("total lower-grade work", dict(checked), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture", choices=("641", "337", "47809", "67073"), default="67073"
    )
    parser.add_argument("--modulus", type=int, default=17)
    parser.add_argument("--block", type=int, default=0)
    parser.add_argument("--through-incumbent", action="store_true")
    args = parser.parse_args()
    bank = {
        "641": (16, 641, 160, 4),
        "337": (8, 337, 191, 6),
        "47809": (16, 47809, 21588, 8),
        "67073": (64, 67073, 1266, 4),
    }
    replay(*bank[args.fixture], args.modulus, args.block, args.through_incumbent)
