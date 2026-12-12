"""Choose a target-conditioned arithmetic join tree on a digit product."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt

from congruence_dither_anchors import SplitBall, energy, native_rows
from raw_deficit_escape import (
    add_hull,
    contains,
    intersection,
    reflected,
    shifted,
    size,
)


class Budget(Exception):
    pass


def add_digit(cells, local, modulus, grade, work):
    nxt = {}
    for (e, r), (hull, count) in cells.items():
        for s, h, _ in local:
            if e + h <= grade:
                key = e + h, (r + s) % modulus
                old, previous = nxt.get(key, (None, 0))
                nxt[key] = add_hull(old, shifted(hull, s)), previous + count
                work["marginal hull updates"] += 1
    return nxt


def interval_marginals(options, modulus, grade, work):
    zero = {(0, 0): ((0, 0, 0), 1)}
    n = len(options)
    inside = {}
    for i in range(n + 1):
        inside[i, i] = zero
        for j in range(i + 1, n + 1):
            inside[i, j] = add_digit(
                inside[i, j - 1], options[j - 1], modulus, grade, work
            )
    outside = {}
    for j in range(n + 1):
        outside[0, j] = inside[j, n]
        for i in range(1, j + 1):
            outside[i, j] = add_digit(
                outside[i - 1, j], options[i - 1], modulus, grade, work
            )
    return inside, outside


def target_domains(inside, outside, modulus, grade, target, work):
    domains = {}
    widths = {}
    paths = {}
    for span, hulls in inside.items():
        if span[0] == span[1]:
            continue
        company = outside[span]
        domains[span] = {}
        paths[span] = {}
        for (e, r), (hx, count) in hulls.items():
            hy = company.get((grade - e, (target - r) % modulus))
            if hy is not None:
                work["domain intersections"] += 1
                if joined := intersection(hx, reflected(hy[0], target)):
                    domains[span][e, r] = joined
                    paths[span][e, r] = min(size(joined), count)
        widths[span] = sum(map(size, domains[span].values()))
    return domains, widths, paths


def join_bound(lw, rw, pw):
    return min(lw * rw, min(lw, rw) * pw)


def plan(width, n, balanced=False, paths=None):
    prices = {}
    split = {}
    child = width if paths is None else {k: sum(v.values()) for k, v in paths.items()}
    for i in range(n):
        prices[i, i + 1] = 0
    for length in range(2, n + 1):
        for left in range(n + 1 - length):
            right = left + length
            choices = (left + length // 2,) if balanced else range(left + 1, right)
            cost, middle = min(
                (
                    prices[left, mid]
                    + prices[mid, right]
                    + join_bound(
                        child[left, mid], child[mid, right], width[left, right]
                    ),
                    mid,
                )
                for mid in choices
            )
            prices[left, right], split[left, right] = cost, middle
    return prices[0, n], split


def ratio_tree(n, numerator, denominator):
    split = {}

    def visit(left, right):
        length = right - left
        if length < 2:
            return
        middle = left + min(length - 1, max(1, length * numerator // denominator))
        split[left, right] = middle
        visit(left, middle)
        visit(middle, right)

    visit(0, n)
    return split


def choose_cell_tree(domains, widths, n, mod, work, paths=None):
    weights = {
        span: {k: size(h) for k, h in box.items()} for span, box in domains.items()
    }
    children = weights if paths is None else paths
    known = {}
    labels = ["flat"]
    candidates = [plan(widths, n, paths=paths)[1]]
    for i, j in ((1, 2), (1, 3), (2, 3), (2, 5), (3, 5), (1, 4), (3, 4)):
        labels.append(f"{i}/{j}")
        candidates.append(ratio_tree(n, i, j))

    def price(tree):
        def visit(i, j):
            if j == i + 1:
                return 0
            k = tree[i, j]
            left, right, parent = children[i, k], children[k, j], weights[i, j]
            choice = i, k, j
            if choice not in known:
                solve = len(left) * len(right)
                for (e, r), a in left.items():
                    for (f, s), b in right.items():
                        work["cell planning tests"] += 1
                        p = parent.get((e + f, (r + s) % mod))
                        if p:
                            solve += min(a * b, p * (1 + min(a, b)))
                known[choice] = solve
            return known[choice] + visit(i, k) + visit(k, j)

        return visit(0, n)

    chosen = min(range(len(candidates)), key=lambda i: price(candidates[i]))
    return price(candidates[chosen]), candidates[chosen], labels[chosen]


def allowed(domains, key, mod):
    e, s = key
    box = domains.get((e, s % mod))
    return box is not None and contains(box, s)


def raw_keys(boxes):
    for (e, _), (lo, hi, step) in boxes.items():
        for k in range(lo, hi + 1, step or 1):
            yield e, k


def score_hull(values):
    summary = None
    for x in values:
        summary = add_hull(summary, (x, x, 0))
    return summary


def cell_join(a, b, mine, mod, add, budget, work):
    boxes = []
    for tape in (a, b):
        packed = defaultdict(set)
        for e, s in tape:
            packed[e, s % mod].add(s)
        boxes.append({k: (v, score_hull(v)) for k, v in packed.items()})
    left, right = boxes
    for (e, r), (a_scores, a_hull) in left.items():
        for (f, t), (b_scores, b_hull) in right.items():
            work["cell headers"] += 1
            parent = mine.get((e + f, (r + t) % mod))
            if parent is None:
                continue
            if len(a_scores) * len(b_scores) <= size(parent) * (
                1 + min(len(a_scores), len(b_scores))
            ):
                quote = len(a_scores) * len(b_scores)
                if (
                    work["join probes"] + work["CRT intersection tests"] + quote
                    > budget
                ):
                    raise Budget
                for s in a_scores:
                    for u in b_scores:
                        if contains(parent, s + u):
                            add((e, s), (f, u), (e + f, s + u))
                work["join probes"] += quote
                continue
            lo, hi, step = parent
            for x in range(lo, hi + 1, step or 1):
                if work["join probes"] + work["CRT intersection tests"] >= budget:
                    raise Budget
                trial = intersection(a_hull, reflected(b_hull, x))
                work["CRT intersection tests"] += 1
                if trial is None:
                    continue
                if size(trial) <= min(len(a_scores), len(b_scores)):
                    a0, a1, d = trial
                    choices = range(a0, a1 + 1, d or 1)
                elif len(a_scores) <= len(b_scores):
                    choices = a_scores
                else:
                    choices = (x - b0 for b0 in b_scores)
                for s in choices:
                    if work["join probes"] + work["CRT intersection tests"] >= budget:
                        raise Budget
                    work["join probes"] += 1
                    if s in a_scores and x - s in b_scores:
                        add((e, s), (f, x - s), (e + f, x))


def execute(
    options, domains, widths, plan, mod, target, grade, budget, work, by_cell=False
):
    n = len(options)
    runs = {}
    links = {}

    def visit(i, j):
        mine = domains[i, j]
        if j == i + 1:
            leaf = defaultdict(list)
            for score, stage, digit in options[i]:
                key = stage, score
                if allowed(mine, key, mod):
                    leaf[key].append(digit)
            links[i, j] = leaf
            runs[i, j] = {k: len(ways) for k, ways in leaf.items()}
            return
        k = plan[i, j]
        visit(i, k)
        visit(k, j)
        a, b = runs[i, k], runs[k, j]
        table = defaultdict(list)
        counts = defaultdict(int)

        def add(a_key, b_key, out):
            c = a[a_key] * b[b_key]
            table[out].append((a_key, b_key, c))
            counts[out] += c

        work["max live keys"] = max(work["max live keys"], len(a), len(b))
        if by_cell:
            cell_join(a, b, mine, mod, add, budget, work)
            links[i, j], runs[i, j] = table, counts
            return
        quote = join_bound(len(a), len(b), widths[i, j])
        if work["join probes"] + quote > budget:
            raise Budget
        if not a or not b:
            pass
        elif len(a) * len(b) <= min(len(a), len(b)) * widths[i, j]:
            for e, s in a:
                for f, t in b:
                    work["join probes"] += 1
                    key = e + f, s + t
                    if allowed(mine, key, mod):
                        add((e, s), (f, t), key)
        else:
            use_left = len(a) <= len(b)
            short, long = (a, b) if use_left else (b, a)
            for e, s in raw_keys(mine):
                for f, t in short:
                    work["join probes"] += 1
                    other = e - f, s - t
                    if other in long:
                        left, right = ((f, t), other) if use_left else (other, (f, t))
                        add(left, right, (e, s))
        links[i, j], runs[i, j] = table, counts

    def unrank(i, j, key, rank):
        if j == i + 1:
            return (links[i, j][key][rank],)
        k = plan[i, j]
        for left, right, multiplicity in links[i, j][key]:
            if rank < multiplicity:
                a, b = divmod(rank, runs[k, j][right])
                return unrank(i, k, left, a) + unrank(k, j, right, b)
            rank -= multiplicity
        raise AssertionError("rank outside count")

    visit(0, n)
    root = grade, target
    count = runs[0, n].get(root, 0)
    return count, lambda r: unrank(0, n, root, r)


def sparse_reference(p, weights, cap):
    """Independent signed support join through grade four."""
    n = len(weights)
    result = set()
    assert cap <= 4 and p > 2 and all(w % p for w in weights)
    if cap < 2:
        return result
    pairs = defaultdict(list)

    def put(positions, signs):
        word = [0] * n
        for i, s in zip(positions, signs):
            word[i] = s
        result.add(tuple(word))

    for i, j in combinations(range(n), 2):
        for u, v in product((-1, 1), repeat=2):
            residue = (u * weights[i] + v * weights[j]) % p
            if not residue:
                put((i, j), (u, v))
            pairs[residue].append((i, j, u, v))
    if cap >= 3:
        for i, w in enumerate(weights):
            for u in (-1, 1):
                for j, k, v, z in pairs[-u * w % p]:
                    if i < j:
                        put((i, j, k), (u, v, z))
    if cap >= 4:
        for residue, rows in list(pairs.items()):
            for i, j, u, v in rows:
                for k, l, w, z in pairs[-residue % p]:
                    if j < k:
                        put((i, j, k, l), (u, v, w, z))
    return result


def choose_row(n, p, root, grade, factor, tag, order):
    parent = tuple((pow(root, i, p) + p // 2) % p - p // 2 for i in range(n))

    def weight(i, x):
        raw = factor * parent[i] * x
        return (raw + p // 2) % p - p // 2 if tag else raw

    coords = (
        list(range(n))
        if order == "identity"
        else sorted(range(n), key=lambda i: abs(weight(i, 1)), reverse=True)
    )
    options = [
        [(weight(i, x), x * x, x) for x in range(-isqrt(grade), isqrt(grade) + 1)]
        for i in coords
    ]
    return parent, coords, options


def native_test(
    n,
    p,
    root,
    requested,
    modulus,
    factor,
    rounded,
    order,
    budget,
    by_cell,
    cell_plan,
    path_price,
):
    core, _, _ = choose_row(n, p, root, 1, factor, rounded, order)
    incumbent = min(map(energy, native_rows(p, core)))
    grade = incumbent if requested is None else requested
    weights, permutation, options = choose_row(
        n, p, root, grade, factor, rounded, order
    )
    work = Counter()
    inside, outside = interval_marginals(options, modulus, grade, work)
    heights = [a for (e, _), (a, _) in inside[0, n].items() if e == grade]
    low, high = min(a[0] for a in heights), max(a[1] for a in heights)
    all_words = set()
    price = Counter()
    for t in range(-(-low // p) * p, high + 1, p):
        domains, widths, paths = target_domains(
            inside, outside, modulus, grade, t, work
        )
        if not path_price:
            paths = None
        results = []
        for balanced in (True, False):
            if cell_plan and not balanced:
                upper, tree, label = choose_cell_tree(
                    domains, widths, n, modulus, work, paths
                )
                print(f"selected cell plan {label} at target {t}", flush=True)
            else:
                upper, tree = plan(widths, n, balanced, paths)
            stat = Counter()
            try:
                count, unrank = execute(
                    options,
                    domains,
                    widths,
                    tree,
                    modulus,
                    t,
                    grade,
                    budget,
                    stat,
                    by_cell,
                )
            except Budget:
                count, unrank = None, None
            results.append(
                (
                    count,
                    stat["join probes"],
                    upper,
                    stat["cell headers"],
                    stat["CRT intersection tests"],
                )
            )
            if not balanced and count is not None:
                for rank in range(count):
                    word = [0] * n
                    for i, digit in zip(permutation, unrank(rank)):
                        word[i] = digit
                    item = tuple(word)
                    assert item not in all_words
                    all_words.add(item)
        a, b = results
        if a[0] is not None and b[0] is not None:
            assert a[0] == b[0]
        for i, col in enumerate(("balanced", "chosen")):
            price[col] += results[i][1]
            price[col + " upper"] += results[i][2]
            price[col + " refused"] += results[i][0] is None
            price[col + " cell headers"] += results[i][3]
            price[col + " CRT tests"] += results[i][4]
        print(
            f"p={p} B={grade} target={t} counts/work/upper balanced={a} chosen={b}",
            flush=True,
        )
    assert all(
        energy(f) == grade and sum(x * w for x, w in zip(f, weights)) % p == 0
        for f in all_words
    )
    if not price["chosen refused"] and (grade <= 4 or n <= 32):
        native = (
            sparse_reference(p, weights, grade)
            if grade <= 4
            else {f for f in SplitBall(p, weights, grade).fiber(0, grade) if any(f)}
        )
        assert all_words == {f for f in native if energy(f) == grade}
        print("independent lower-grade words", sum(energy(f) < grade for f in native))
    print(
        f"p={p} incumbent={incumbent} grade={grade} factor={factor} rounded={rounded} "
        f"modulus={modulus} order={order} {dict(work)} totals={dict(price)} "
        f"verified={len(all_words)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture", choices=("47809", "641", "5953", "67073"), default="47809"
    )
    parser.add_argument("--grade", type=int)
    parser.add_argument("--modulus", type=int, default=17)
    parser.add_argument("--factor", type=int, default=1)
    parser.add_argument("--rounded", action="store_true")
    parser.add_argument(
        "--order", choices=("identity", "magnitude"), default="identity"
    )
    parser.add_argument("--budget", type=int, default=2_000_000)
    parser.add_argument("--by-cell", action="store_true")
    parser.add_argument("--cell-plan", action="store_true")
    parser.add_argument("--path-price", action="store_true")
    args = parser.parse_args()
    if args.cell_plan and not args.by_cell:
        parser.error("--cell-plan requires --by-cell")
    bank = {
        "641": (16, 641, 160),
        "47809": (16, 47809, 21588),
        "5953": (32, 5953, 2840),
        "67073": (64, 67073, 1266),
    }
    native_test(
        *bank[args.fixture],
        args.grade,
        args.modulus,
        args.factor,
        args.rounded,
        args.order,
        args.budget,
        args.by_cell,
        args.cell_plan,
        args.path_price,
    )
