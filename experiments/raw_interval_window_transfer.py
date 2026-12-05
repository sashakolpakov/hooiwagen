"""Refine a raw arithmetic-progression preflight with bounded interval covers."""

import argparse
from collections import Counter, defaultdict
from itertools import pairwise

from congruence_dither_anchors import SplitBall, energy, native_rows
from native_coarse_interval import interval_basis
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_tiled_moments import normalized_edges
from raw_deficit_escape import ap_passes, intersection, shifted, size


def clipped_pieces(old, moved, budget):
    overlap = intersection(old, moved)
    if overlap is None:
        return ()
    left, right, stride = overlap
    if stride != old[2] and 0 < size(overlap) <= budget:
        if not stride:
            return ((left, right, 0),)
        return tuple((j, j, 0) for j in range(left, right + 1, stride))
    return ((left, right, old[2] if left != right else 0),)


def compact(old, groups, limit):
    """Keep the largest provable holes, with all previous holes mandatory."""
    runs, gaps = [], []
    for box, pieces in zip(old, groups, strict=True):
        if not pieces:
            continue
        step = box[2] or 1
        merged = []
        for lo, hi, _ in sorted(pieces):
            if merged and lo <= merged[-1][1] + step:
                merged[-1] = merged[-1][0], max(hi, merged[-1][1])
            else:
                merged.append((lo, hi))
        runs.append((step, merged))
        for j, ((_, hi), (lo, _)) in enumerate(pairwise(merged)):
            gaps.append(((lo - hi) // step - 1, len(runs) - 1, j))
    keep = {(i, j) for _, i, j in sorted(gaps, reverse=True)[: limit - len(runs)]}
    result = []
    for i, (step, merged) in enumerate(runs):
        lo = merged[0][0]
        for j, (_, hi) in enumerate(merged):
            if j == len(merged) - 1 or (i, j) in keep:
                result.append((lo, hi, step if lo != hi else 0))
                if j + 1 < len(merged):
                    lo = merged[j + 1][0]
    return tuple(result)


def refine(rows, initial, limit, sweeps, work):
    domains = [{v: (a,) for v, a in layer.items() if a} for layer in initial]

    def update(i, forward):
        old = domains[i + int(forward)]
        side = domains[i + int(not forward)]
        pieces = {}
        for u, v, _, addend in rows[i]:
            if not forward:
                u, v, addend = v, u, -addend
            if u not in side or v not in old:
                continue
            into = pieces.setdefault(v, [[] for _ in old[v]])
            for a in side[u]:
                moved = shifted(a, addend)
                for j, b in enumerate(old[v]):
                    work["piece intersections"] += 1
                    into[j].extend(clipped_pieces(b, moved, limit))
        live = {
            v: after
            for v, before in old.items()
            if v in pieces and (after := compact(before, pieces[v], limit))
        }
        changed = live != old
        domains[i + int(forward)] = live
        return changed

    for _ in range(sweeps):
        changes = [update(i, True) for i in range(len(rows))]
        changes.extend(update(i, False) for i in reversed(range(len(rows))))
        work["envelope sweeps"] += 1
        if not any(changes):
            break
    work["window width"] = max(
        sum(size(box) for cover in layer.values() for box in cover) for layer in domains
    )
    return domains


def exact_price(rows, start, end, target, domains, work):
    live = {start: {0}} if start in domains[0] else {}
    choices = []
    for row, domain in zip(rows, domains[1:], strict=True):
        nxt, links = defaultdict(set), defaultdict(list)
        for u, v, digit, addend in row:
            for x in live.get(u, ()):
                y = x + addend
                work["exact transitions"] += 1
                if any(
                    lo <= y <= hi and (y - lo) % (step or 1) == 0
                    for lo, hi, step in domain.get(v, ())
                ):
                    nxt[v].add(y)
                    links[u, x].append((v, digit, y))
        choices.append(links)
        live = nxt
    totals = {(end, target): 1} if target in live.get(end, ()) else {}
    for i in reversed(range(len(rows))):
        ranked = {
            key: [
                (v, digit, y, totals[v, y])
                for v, digit, y in offers
                if (v, y) in totals
            ]
            for key, offers in choices[i].items()
        }
        choices[i] = ranked
        totals = {
            key: sum(c[-1] for c in offers) for key, offers in ranked.items() if offers
        }
    answer = totals.get((start, 0), 0)

    def unrank(rank):
        if not 0 <= rank < answer:
            raise ValueError("rank outside the exact chart")
        node, reading, digits = start, 0, []
        for i in range(len(rows)):
            for v, digit, y, count in choices[i][node, reading]:
                if rank < count:
                    node, reading = v, y
                    digits.append(digit)
                    break
                rank -= count
            else:
                raise AssertionError("rank fell outside the suffix counts")
        assert rank == 0 and (node, reading) == (end, target)
        return tuple(digits)

    return answer, unrank


def price_grade(weights, p, grade, initial_cap, width_cap, limit, sweeps, shared):
    try:
        scale, _, raw, generated, coarse_width = first_overflow(
            weights, p, grade, initial_cap
        )
    except ValueError:
        basis, work = interval_basis(weights, p, 0, 1, grade, lambda _: (1,), 2)
        print(f"p={p} grade={grade} coarse occupied={bool(basis)} work={work}")
        return (None, []) if basis else (0, [])
    rows = normalized_edges(raw, p, scale)
    targets = []
    for end, carry in terminal_targets(raw, p, scale):
        target, r = divmod(carry + p * end[1], scale)
        assert r == 0
        targets.append((end, target))
    if shared:
        rows.append([(end, None, 0, -target) for end, target in targets])
        targets = [(None, 0)]
    stats, charts, cap_hits = Counter(), [], 0
    for end, target in targets:
        initial, work = ap_passes(rows, (0, 0), end, target, cap=0)
        domains = refine(rows, initial, limit, sweeps, work)
        if work["window width"] <= width_cap:
            count, unrank = exact_price(rows, (0, 0), end, target, domains, work)
            if count:
                charts.append((count, unrank))
        else:
            count = None
            cap_hits += 1
        print(
            f"p={p} grade={grade} end={end} target={target} count={count} {dict(work)}"
        )
        stats.update(
            {
                k: work[k]
                for k in (
                    "initial hull arcs",
                    "piece intersections",
                    "exact transitions",
                )
            }
        )
    observed = sum(count for count, _ in charts)
    print(
        f"p={p} grade={grade} rounded peak={coarse_width}/{generated} total={observed} unresolved={cap_hits} work={dict(stats)}",
        flush=True,
    )
    return (None if cap_hits else observed), charts


def native_trial(n, p, omega, initial_cap, width_cap, limit, sweeps, shared):
    weights = tuple((pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n))
    incumbent = min(map(energy, native_rows(p, weights)))
    for grade in range(1, incumbent + 1):
        observed, charts = price_grade(
            weights, p, grade, initial_cap, width_cap, limit, sweeps, shared
        )
        if observed is None:
            print(f"p={p} unresolved grade={grade} input cap={incumbent}", flush=True)
            return None
        if observed:
            break
    else:
        raise AssertionError("missed the input incumbent")

    # All exact counts and lower-grade decisions precede this independent audit.
    truth = {x for x in SplitBall(p, weights, grade).fiber(0, grade) if any(x)}
    result = [unrank(i)[:n] for count, unrank in charts for i in range(count)]
    assert len(result) == len(set(result)) == observed and set(result) == truth
    assert all(energy(x) == grade for x in result)
    assert all(
        sum(x * y for x, y in zip(v, weights, strict=True)) % p == 0 for v in result
    )
    print(
        f"p={p} limit={limit} input cap={incumbent} minimum={grade} rank audit={observed}",
        flush=True,
    )
    return grade, observed


def large_hole_control():
    height = 1 << 160
    rows = [[(0, 0, 0, 0), (0, 0, 1, a)] for a in (height, 1, -1, -height)]
    _, one = ap_passes(rows, 0, 0, 0, cap=4)
    initial, work = ap_passes(rows, 0, 0, 0, cap=0)
    domains = refine(rows, initial, 2, 4, work)
    total, unrank = exact_price(rows, 0, 0, 0, domains, work)
    assert one["width"] == height + 2 and work["window width"] == total == 4
    assert {unrank(r) for r in range(total)} == {
        (a, b, b, a) for a in (0, 1) for b in (0, 1)
    }
    print(
        f"160-bit separating hole: one progression width {one['width']}, two windows width 4"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--sweeps", type=int, default=4)
    parser.add_argument("--width", type=int, default=100)
    parser.add_argument("--small", action="store_true")
    parser.add_argument("--shared", action="store_true")
    args = parser.parse_args()
    default_limit = 4 if args.shared else 2
    limit = default_limit if args.limit is None else args.limit
    if min(limit, args.sweeps, args.width) < 1:
        parser.error("all bounds must be positive")
    large_hole_control()
    fixture = (8, 353, 36, 45) if args.small else (16, 47809, 21588, 500)
    result = native_trial(*fixture, args.width, limit, args.sweeps, args.shared)
    if (args.width, limit, args.sweeps) == (100, default_limit, 4):
        assert result == ((6, 16) if args.small else (8, 32))
