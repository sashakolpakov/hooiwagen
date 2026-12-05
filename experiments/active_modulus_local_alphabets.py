"""Price many active moduli with per-vertex live residue alphabet bounds."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt, prod

from congruence_dither_anchors import SplitBall, energy
from overflow_regression_cuts import first_overflow, terminal_targets


def merge(ranges, vertex, lo, hi):
    if vertex in ranges:
        a, b = ranges[vertex]
        lo, hi = min(a, lo), max(b, hi)
    ranges[vertex] = lo, hi


def raw_ranges(rows, start, end):
    prefix = [{start: (0, 0)}]
    for row in rows:
        current = {}
        for u, v, delta in row:
            if u in prefix[-1]:
                lo, hi = prefix[-1][u]
                merge(current, v, lo + delta, hi + delta)
        prefix.append(current)
    suffix = [None] * len(prefix)
    suffix[-1] = {end: (0, 0)}
    for i in reversed(range(len(rows))):
        current = {}
        for u, v, delta in rows[i]:
            if v in suffix[i + 1]:
                lo, hi = suffix[i + 1][v]
                merge(current, u, lo + delta, hi + delta)
        suffix[i] = current
    return prefix, suffix


def mod_tape(rows, domain, prime, start, end, target, work):
    forward = [defaultdict(set, {start: {0} & domain[0].get(start, set())})]
    for i, row in enumerate(rows):
        nxt = defaultdict(set)
        for u, v, delta in row:
            allowed = domain[i + 1].get(v, set())
            for r in forward[-1].get(u, ()):
                work["unary steps"] += 1
                r = (r + delta) % prime
                if r in allowed:
                    nxt[v].add(r)
        forward.append(nxt)
    result = [None] * len(forward)
    final = {target % prime} & forward[-1].get(end, set())
    result[-1] = {end: final} if final else {}
    for i in reversed(range(len(rows))):
        back = defaultdict(set)
        for u, v, delta in rows[i]:
            for r in result[i + 1].get(v, ()):
                work["unary steps"] += 1
                r = (r - delta) % prime
                if r in forward[i].get(u, set()):
                    back[u].add(r)
        result[i] = dict(back)
    return result


def join_crt(a, m, b, q):
    return a + m * ((b - a) * pow(m, -1, q) % q), m * q


def crt_singletons(domains, primes, i, vertex):
    residue, modulus = 0, 1
    for q, domain in zip(primes, domains):
        live = domain[i].get(vertex, ())
        if len(live) == 1:
            residue, modulus = join_crt(residue, modulus, next(iter(live)), q)
    return residue, modulus


def contains_interval(residue, modulus, lo, hi):
    return lo + (residue - lo) % modulus <= hi


def intervals_for(lohi, sufh, aliases):
    lo, hi = lohi
    if aliases is None:
        return [(lo, hi)]
    left, right = sufh
    out = []
    for total in aliases:
        a, b = max(lo, total - right), min(hi, total - left)
        if a > b:
            continue
        if out and a <= out[-1][1] + 1:
            out[-1] = out[-1][0], max(b, out[-1][1])
        else:
            out.append((a, b))
    return out


def raw_aliases(lo, hi, target, modulus, budget):
    low = lo + (target - lo) % modulus
    count = (hi - low) // modulus + 1
    if count > budget:
        return None
    return [low + modulus * i for i in range(count)]


def lengths(group, residue, modulus):
    return sum(
        max(0, (b - a - (residue - a) % modulus) // modulus + 1) for a, b in group
    )


def enumerate_keys(allowed, group, residue, divisor, primes, full, tail, target):
    options = prod(map(len, allowed))
    raw_options = lengths(group, residue, divisor)
    if raw_options <= options:
        return {
            z % full
            for a, b in group
            for z in range(a + (residue - a) % divisor, b + 1, divisor)
            if all(z % q in mask for q, mask in zip(primes, allowed))
            and contains_interval(target - z, full, *tail)
        }
    results = [0]
    step = 1
    for q, mask in zip(primes, allowed):
        results = [join_crt(a, step, b, q)[0] for a in results for b in mask]
        step *= q
    return {
        z
        for z in results
        if any(contains_interval(z, full, a, b) for a, b in group)
        and contains_interval(target - z, full, *tail)
    }


def functional(source, target, pairs):
    out = {}
    for pair in pairs:
        a, b = pair[source], pair[target]
        if a in out and out[a] != b:
            return None
        out[a] = b
    return out


def local_pair_tables(rows, domains, primes, start, end, target, work):
    tables = [defaultdict(dict) for _ in range(len(rows) + 1)]
    for i, j in combinations(range(len(primes)), 2):
        p, q = primes[i], primes[j]
        combined = [
            {
                v: {join_crt(a, p, b, q)[0] for a in x[v] for b in y[v]}
                for v in x.keys() & y.keys()
            }
            for x, y in zip(domains[i], domains[j])
        ]
        found = mod_tape(rows, combined, p * q, start, end, target, work)
        for layer, (original, live) in enumerate(zip(combined, found)):
            for v in original:
                tables[layer][v][i, j] = {(z % p, z % q) for z in live.get(v, ())}
    return tables


def generator_factors(allowed, tables):
    neighbors = [{} for _ in allowed]
    for (i, j), pairs in tables.items():
        if not pairs:
            return (), None
        for u, v, a, b in ((i, j, 0, 1), (j, i, 1, 0)):
            mapping = functional(a, b, pairs)
            if mapping is not None:
                neighbors[u][v] = mapping
    reach = []
    for j in range(len(allowed)):
        visited = {j}
        stack = [j]
        while stack:
            for k in neighbors[stack.pop()]:
                if k not in visited:
                    stack.append(k)
                    visited.add(k)
        reach.append(visited)
    sources = []
    seen = set()
    for j in range(len(allowed)):
        if j in seen:
            continue
        component = {k for k in reach[j] if j in reach[k]}
        seen.update(component)
        if not any(j in reach[k] for k in range(len(allowed)) if k not in component):
            sources.append(min(component, key=lambda k: (len(allowed[k]), k)))
    return tuple(sources), neighbors


def function_keys(allowed, tables, seeds, neighbors, group, primes, full, tail, target):
    results = set()
    if neighbors is None:
        return results
    for trial in product(*(allowed[j] for j in seeds)):
        values = dict(zip(seeds, trial))
        agenda = list(seeds)
        consistent = True
        while agenda and consistent:
            i = agenda.pop()
            for j, lookup in neighbors[i].items():
                b = lookup.get(values[i])
                if b is None or b not in allowed[j] or (j in values and values[j] != b):
                    consistent = False
                    break
                if j not in values:
                    values[j] = b
                    agenda.append(j)
        if not consistent:
            continue
        assert len(values) == len(allowed)
        if any((values[i], values[j]) not in pairs for (i, j), pairs in tables.items()):
            continue
        z, divisor = 0, 1
        for i, q in enumerate(primes):
            z, divisor = join_crt(z, divisor, values[i], q)
        if any(
            contains_interval(z, full, a, b) for a, b in group
        ) and contains_interval(target - z, full, *tail):
            results.add(z)
    return results


def compact_count(
    rows, start, end, target, primes, width_budget=20_000, pairs=False, estimate=False
):
    full = prod(primes)
    rows = [list(row) for row in rows]
    prefix, suffix = raw_ranges(rows, start, end)
    if end not in prefix[-1]:
        return 0, {"max local bound": 0}
    domains = [
        [
            {v: set(range(q)) for v in h.keys() & t.keys()}
            for h, t in zip(prefix, suffix)
        ]
        for q in primes
    ]
    work = Counter()
    while True:
        work["rounds"] += 1
        old_domains = sum(
            len(box) for d in domains for row in d for box in row.values()
        )
        old_edges = sum(map(len, rows))
        domains = [
            mod_tape(rows, d, q, start, end, target, work)
            for d, q in zip(domains, primes)
        ]
        rows = [
            [
                (u, v, a)
                for u, v, a in row
                if all(
                    any((r + a) % q in d[i + 1].get(v, set()) for r in d[i].get(u, ()))
                    for d, q in zip(domains, primes)
                )
            ]
            for i, row in enumerate(rows)
        ]
        prefix, suffix = raw_ranges(rows, start, end)
        if end not in prefix[-1]:
            return 0, dict(work)
        aliases = raw_aliases(*prefix[-1][end], target, full, width_budget)
        for i, (pref, tail) in enumerate(zip(prefix, suffix)):
            for v in pref.keys() & tail.keys():
                a, m = crt_singletons(domains, primes, i, v)
                group = intervals_for(pref[v], tail[v], aliases)
                for q, d in zip(primes, domains):
                    retained = set()
                    for r in d[i].get(v, ()):
                        x, div = (a, m) if m % q == 0 else join_crt(a, m, r, q)
                        work["CRT domain tests"] += 1
                        if any(
                            contains_interval(x, div, lo, hi) for lo, hi in group
                        ) and contains_interval(target - x, div, *tail[v]):
                            retained.add(r)
                    d[i][v] = retained
        new_domains = sum(
            len(box) for d in domains for row in d for box in row.values()
        )
        if new_domains == old_domains and sum(map(len, rows)) == old_edges:
            break
    pair_tables = (
        local_pair_tables(rows, domains, primes, start, end, target, work)
        if pairs
        else None
    )
    local = []
    per_vertex_width = []
    for i, (pref, tail) in enumerate(zip(prefix, suffix)):
        current = []
        bound = 0
        for v in pref.keys() & tail.keys():
            allowed = tuple(d[i].get(v, set()) for d in domains)
            a, m = crt_singletons(domains, primes, i, v)
            group = intervals_for(pref[v], tail[v], aliases)
            if any(not a for a in allowed):
                continue
            room = min(prod(map(len, allowed)), lengths(group, a, m))
            generators = None
            if pair_tables is not None:
                tables = pair_tables[i].get(v, {})
                seeds, neighbors = generator_factors(allowed, tables)
                pair_room = prod(len(allowed[j]) for j in seeds) if neighbors else 0
                if pair_room < room:
                    room = pair_room
                    generators = tables, seeds, neighbors
            bound += room
            current.append((v, allowed, group, a, m, tail[v], generators))
        work["max local bound"] = max(work["max local bound"], bound)
        per_vertex_width.append(bound)
        local.append(current)
    if max(per_vertex_width, default=0) > width_budget:
        work["width refused"] = 1
        return None, dict(work)
    if estimate:
        return None, dict(work)
    gates = []
    for layer in local:
        layer_keys = {}
        for v, allowed, group, a, m, tail, generators in layer:
            layer_keys[v] = (
                enumerate_keys(allowed, group, a, m, primes, full, tail, target)
                if generators is None
                else function_keys(
                    allowed, *generators, group, primes, full, tail, target
                )
            )
        work["max local keys"] = max(
            work["max local keys"], sum(map(len, layer_keys.values()))
        )
        gates.append(layer_keys)

    counts = {(start, 0): 1} if 0 in gates[0].get(start, ()) else {}
    for i, row in enumerate(rows):
        by_vertex = defaultdict(list)
        for (v, r), weight in counts.items():
            by_vertex[v].append((r, weight))
        nxt = defaultdict(int)
        for u, v, delta in row:
            for r, weight in by_vertex[u]:
                w = (r + delta) % full
                if w in gates[i + 1].get(v, ()):
                    nxt[v, w] += weight
                    work["joint steps"] += 1
        counts = nxt
        work["max true keys"] = max(work["max true keys"], len(counts))
    return counts.get((end, target % full), 0), dict(work)


def audit_count(rows, start, end, target, modulus):
    states = {start: Counter({0: 1})}
    for row in rows:
        nxt = defaultdict(Counter)
        for u, v, delta in row:
            for r, count in states.get(u, {}).items():
                nxt[v][(r + delta) % modulus] += count
        states = nxt
    return states.get(end, {}).get(target % modulus, 0)


def native_fixture(n, p, root, grade, width, active, budget, skip):
    weights = tuple((pow(root, i, p) + p // 2) % p - p // 2 for i in range(n))
    scale, _, arcs, _, _ = first_overflow(weights, p, grade, width)
    rows = []
    for w, layer in zip(weights, arcs):
        row = []
        for u, v, digit, error in layer:
            z = (scale * w * digit - error) // p
            assert (u[1] + z - v[1]) % scale == 0
            score = w * digit - p * ((u[1] + z - v[1]) // scale)
            row.append((u, v, score))
        rows.append(row)
    caps = []
    chart_targets = [
        (end, p * ((end[1] + raw // p) // scale))
        for end, raw in terminal_targets(arcs, p, scale)
    ]
    prefix, _ = raw_ranges(rows, (0, 0), chart_targets[0][0])
    height = max(
        abs(x - target)
        for terminal, target in chart_targets
        for x in prefix[-1][terminal]
    )
    for k in range(1, len(active) + 1):
        primes = active[:k]
        mod = prod(primes)
        total = 0
        counters = Counter()
        stages = []
        for terminal, target in chart_targets:
            result, info = compact_count(
                rows, (0, 0), terminal, target, primes, budget, estimate=skip
            )
            stages.append(result)
            for key, value in info.items():
                if key.startswith("max"):
                    counters[key] = max(counters[key], value)
                else:
                    counters[key] += value
            counters["charts"] += 1
        if counters["width refused"]:
            assert skip
            print(
                f"native p={p} mod={mod} skipped, counters={dict(counters)}", flush=True
            )
            continue
        for (terminal, target), result in zip(chart_targets, stages):
            if skip:
                result, info = compact_count(
                    rows, (0, 0), terminal, target, primes, budget
                )
                for key, value in info.items():
                    if key.startswith("max"):
                        counters[key] = max(counters[key], value)
                    else:
                        counters[key] += value
            assert result == audit_count(rows, (0, 0), terminal, target, mod)
            total += result
        caps.append(total)
        print(
            f"native p={p} mod={mod} paths={total} cap={width}  "
            f"counters={dict(counters)}",
            flush=True,
        )
        if skip and mod > height:
            break
    assert caps == sorted(caps, reverse=True)
    assert mod > height
    native = {f for f in SplitBall(p, weights, grade).fiber(0, grade) if any(f)}
    assert caps[-1] == len(native) and all(energy(f) == grade for f in native)
    return caps[-1]


def separated(order, m, width_budget):
    primes = []
    for j in range(2 * m + 1, 30 * m):
        if all(j % d for d in range(2, isqrt(j) + 1)):
            primes.append(j)
        if len(primes) == m:
            break
    assert len(primes) == m
    mod = prod(primes)
    weights = tuple(mod // q for q in primes)
    if order == "blocks":
        readings = [x for w in weights for x in (w, -w)]
    else:
        readings = list(weights) + [-w for w in weights]
    rows = [[(0, 0, a), (0, 0, -a)] for a in readings]
    result, work = compact_count(rows, 0, 0, 0, primes, width_budget)
    max_width = work.get("max local bound", 0)
    if order == "blocks":
        assert result == 2**m and max_width <= 2
    else:
        assert result is None and max_width == 2**m
    print(order, "bits", mod.bit_length(), "answer", result, dict(work), flush=True)


def correlated(m, width_budget):
    primes = []
    for j in range(2 * m + 1, 30 * m):
        if all(j % d for d in range(2, isqrt(j) + 1)):
            primes.append(j)
        if len(primes) == m:
            break
    mod = prod(primes)
    height = mod + 1
    rows = [[(0, 0, height), (0, 0, -height)]] * 2
    before, prelim = compact_count(rows, 0, 0, 0, primes, width_budget)
    assert before is None and prelim["max local bound"] == 2**m
    result, work = compact_count(rows, 0, 0, 0, primes, width_budget, pairs=True)
    assert result == 2 and work["max local bound"] == 2
    print(
        "correlated",
        "bits",
        mod.bit_length(),
        "answer",
        result,
        "preliminary",
        prelim,
        "paired",
        work,
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture",
        choices=("337", "641", "1153", "47809", "blocks", "interleaved", "correlated"),
        default="641",
    )
    parser.add_argument("--budget", type=int, default=20_000)
    parser.add_argument("--skip", action="store_true")
    args = parser.parse_args()
    bank = (2, 3, 5, 7, 11, 13, 17)
    if args.fixture == "337":
        assert native_fixture(8, 337, 191, 6, 45, bank, args.budget, args.skip) == 16
    elif args.fixture == "641":
        assert native_fixture(16, 641, 160, 4, 100, bank, args.budget, args.skip) == 96
    elif args.fixture == "1153":
        assert native_fixture(16, 1153, 194, 4, 24, bank, args.budget, args.skip) == 32
    elif args.fixture == "47809":
        assert (
            native_fixture(16, 47809, 21588, 8, 500, bank, args.budget, args.skip) == 32
        )
    elif args.fixture == "correlated":
        correlated(20, 20_000)
    else:
        separated(args.fixture, 20, 20_000)
