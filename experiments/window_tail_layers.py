"""Exact slot, tail-key and implicit complete-group checks on overflow chains.

Run: python3 experiments/window_tail_layers.py
Density 1/(S+1) is relative to [0,H); in F_p the bound is H/[p(S+1)].
The native acquisition is capped and contains no ambient-ball enumeration.
Group choices use greedy cover and coordinate DP, never the subset audit.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from time import perf_counter

from endpoint_unit_exchange import ball, dot, norm, unit_tokens
from overflow_word_exchange import add, blocks, decode, negative, overflow_words
from native_arc_certificate import learn_arcs, native_shell_dag, verify_result


def check_moves(x, y, bound, exhaustive=False):
    zeros = (0,) * len(x)
    _, _, tokens = unit_tokens(x, y, bound, zeros, zeros, 2)
    moves = blocks(x, y, bound)
    difference = tuple(b-a for a, b in zip(x, y))
    for i, value in enumerate(difference):
        physical = [token.step for token in tokens if token.coordinate == i]
        assert sum(physical) == value
        assert sum(map(abs, physical)) == abs(value)
        assert all(step*value > 0 for step in physical)
        assert sum(abs(move[i]) for move in moves) == abs(value)
    assert sum(norm(move) for move in moves) <= norm(difference)
    subsets = 0
    if exhaustive:
        for mask in range(1 << len(moves)):
            g = tuple(sum(move[i] for j, move in enumerate(moves) if mask >> j & 1)
                      for i in range(len(x)))
            assert norm(add(x, g)) <= bound and norm(add(y, negative(g))) <= bound
            subsets += 1
    return moves, subsets


def selection(values, target, early):
    total, previous = 0, []
    for value in values:
        assert 1 <= value <= total+1
        previous.append(total)
        total += value
    assert 0 <= target <= total
    chosen = [False] * len(values)
    for i in reversed(range(len(values))):
        take = target >= values[i] if early else target > previous[i]
        if take:
            chosen[i], target = True, target-values[i]
        assert 0 <= target <= previous[i]
    assert target == 0
    return chosen


def tail_key(values, cut, j, early):
    chosen = selection(values, j, early)
    r = sum(value for value, take in zip(values[:cut], chosen[:cut]) if take)
    k = sum(value for value, take in zip(values[cut:], chosen[cut:]) if take)
    assert j == k+r
    return k, r, chosen


def invert_tail(values, cut, H, k, early):
    S, attempts = sum(values[:cut]), 0
    if not 0 <= k < H:
        return None, attempts
    for r in range(min(S, H-1-k)+1):
        attempts += 1
        j = k+r
        decoded, _, chosen = tail_key(values, cut, j, early)
        if decoded == k:
            assert attempts <= S+1
            return (j, chosen), attempts
    assert attempts <= S+1
    return None, attempts


def verify_layers(values, p, work, physical=None, brute=False):
    total, H = sum(values), min(p, sum(values)+1)
    assert H <= 32  # Explicit finite audit limit, not a general theorem.
    for cut in range(len(values)+1):
        S = sum(values[:cut])
        for early in (False, True):
            image = defaultdict(list)
            for j in range(H):
                k, r, chosen = tail_key(values, cut, j, early)
                assert 0 <= r <= S and 0 <= k < H
                image[k].append(j)
                if brute:
                    alternatives = [bits for bits in product((False, True), repeat=len(values))
                                    if sum(v for v, take in zip(values, bits) if take) == j]
                    expected = (max if early else min)(alternatives, key=lambda bits: bits[::-1])
                    assert tuple(chosen) == expected
                if physical:
                    base, chain, scale, roots, bound = physical
                    full, suffix = base, base
                    for i, (_, move, _) in enumerate(chain):
                        if chosen[i]:
                            full = add(full, move)
                            if i >= cut:
                                suffix = add(suffix, move)
                    assert full == decode(base, chain, j, early)
                    assert max(norm(full), norm(suffix)) <= bound
                    assert scale*dot(roots, full) % p == (scale*dot(roots, base)+j) % p
                    assert scale*dot(roots, suffix) % p == (scale*dot(roots, base)+k) % p
            assert max(map(len, image.values())) <= S+1
            assert (S+1)*len(image) >= H
            assert Fraction(len(image), p) >= Fraction(H, p*(S+1))
            for k in range(H):
                answer, attempts = invert_tail(values, cut, H, k, early)
                work["inverse_attempts"] += attempts
                work["max_attempts"] = max(work["max_attempts"], attempts)
                assert (answer is not None) == (k in image)
                if answer:
                    assert answer[0] in image[k]
            for k in (-1, H):
                assert invert_tail(values, cut, H, k, early) == (None, 0)
            if physical:
                base, chain, scale, roots, bound = physical
                target = -scale*dot(roots, base) % p
                answer, _ = invert_tail(values, cut, H, target, early)
                if answer:
                    _, chosen = answer
                    word = base
                    for i in range(cut, len(chain)):
                        if chosen[i]:
                            word = add(word, chain[i][1])
                    assert norm(word) <= bound and dot(roots, word) % p == 0
                    work["nonzero_native_targets" if any(word) else "zero_native_targets"] += 1
            work["layers"] += 1
            work["keys"] += H
            work["holes"] += H-len(image)


def overflow_seeds(work):
    """Input-only acquisition; neither group choices nor pricing use subsets."""
    n, p, omega, cap = 8, 337, 191, 2
    roots = tuple(pow(omega, i, p) for i in range(n))
    for bound in range(1, 7):
        graph = native_shell_dag(n, p, omega, bound)
        result = learn_arcs(graph, p, 1, cap)
        assert verify_result(graph, p, 1, cap, result)
        work["arc_"+result.status] += 1
        work["arc_passes"] += result.passes
        if result.status != "overflow":
            continue
        words, neighbors = overflow_words(graph, result)
        words = sorted((x for x in words if dot(roots, x) % p),
                       key=lambda x: (x not in neighbors, x))
        for x, y in combinations(words, 2):
            work["source_pairs"] += 1
            assert work["source_pairs"] <= 200
            moves, _ = check_moves(x, y, bound)
            yield x, y, bound, roots, p, moves


def actual_chains(work):
    for x, y, bound, roots, p, moves in overflow_seeds(work):
        residues = [dot(roots, move) % p for move in moves]
        for scale in sorted({pow(d, -1, p) for d in residues if d}):
            work["scales"] += 1
            base, available, oriented = x, [], []
            for move, residue in zip(moves, residues):
                value = scale*residue % p
                if value > p//2:
                    base, move, value = add(base, move), negative(move), p-value
                oriented.append(move)
                if value:
                    available.append((value, move))
            assert all(sum(abs(move[i]) for move in oriented) == abs(y[i]-x[i])
                       for i in range(len(x)))
            chain, unused, total = [], [], 0
            for value, move in sorted(available):
                if value <= total+1:
                    chain.append((value, move, total))
                    total += value
                else:
                    unused.append(move)
            assert chain and chain[0][0] == 1
            assert all(sum(abs(move[i]) for _, move, _ in chain) <= abs(y[i]-x[i])
                       for i in range(len(x)))
            for offset in [(0,)*len(x)]+unused:
                work["actual_intervals"] += 1
                yield tuple(value for value, _, _ in chain), p, (
                    add(base, offset), chain, scale, roots, bound)


def complete_groups(moves, roots, p, work):
    """All pivot prefixes, greedy cover, then a disjoint assignment of moves."""
    residues = [dot(roots, move) % p for move in moves]
    candidates = []
    for pivot, residue in enumerate(residues):
        if not residue:
            continue
        scale, total, covered = pow(residue, -1, p), 0, []
        ordered = sorted((min(scale*d % p, -scale*d % p), j)
                         for j, d in enumerate(residues) if d)
        work["pivot_roots"] += 1
        work["root_move_scans"] += len(ordered)
        for value, j in ordered:
            if value > total+1:
                break
            covered.append(j)
            total += value
        assert pivot in covered
        candidates.append((scale, frozenset(covered)))
    remaining = {j for j, residue in enumerate(residues) if residue}
    groups = []
    while remaining:
        work["cover_root_tests"] += len(candidates)
        scale, covered = max(candidates,
                             key=lambda c: (len(c[1] & remaining), -c[0]))
        assigned = tuple(sorted(covered & remaining))
        assert assigned
        groups.append((scale, assigned))
        remaining.difference_update(assigned)
    neutral = tuple(j for j, residue in enumerate(residues) if not residue)
    work["neutral_moves"] += len(neutral)
    work["pivot_groups"] += len(groups)
    if neutral:
        groups.append((1, neutral))
    assert sorted(j for _, group in groups for j in group) == list(range(len(moves)))
    return groups


def coordinate_prices(group, values, moves, dimension, work):
    """Sparse height DP; store actual min/max coordinate witnesses, not all subsets."""
    table = {0: ([(0, 0)]*dimension, [(0, 0)]*dimension)}
    for j in group:
        updated = {h: (lo[:], hi[:]) for h, (lo, hi) in table.items()}
        for h, (lo, hi) in table.items():
            target = h+values[j]
            new_lo, new_hi = updated.setdefault(target, ([None]*dimension, [None]*dimension))
            work["height_transitions"] += 1
            for i in range(dimension):
                for old, dest, better in ((lo, new_lo, min), (hi, new_hi, max)):
                    candidate = (old[i][0]+moves[j][i], old[i][1] | (1 << j))
                    dest[i] = candidate if dest[i] is None else better(dest[i], candidate)
                    work["coordinate_comparisons"] += 1
        table = updated
    work["height_states"] += len(table)
    work["height_holes"] += sum(values[j] for j in group)+1-len(table)
    return table


def group_menu(x, moves, roots, p, bound, work):
    """Price every height tuple. Return witnesses and the independently auditable menu.

    The numeric height/tuple work is charged explicitly; this is a finite
    coverage replay, not a quasipolynomial bound on these menu sizes.
    """
    groups = complete_groups(moves, roots, p, work)
    base, oriented, values, flips = x, list(moves), [0]*len(moves), 0
    for scale, group in groups:
        for j in group:
            value = scale*dot(roots, moves[j]) % p
            if value > p//2:
                base, oriented[j], value = add(base, moves[j]), negative(moves[j]), p-value
                flips |= 1 << j
            values[j] = value
    tables = [coordinate_prices(group, values, oriented, len(x), work)
              for _, group in groups]
    prices, witnesses = {}, []
    for heights in product(*(sorted(table) for table in tables)):
        work["height_tuples"] += 1
        native = (dot(roots, base)+sum(h*pow(scale, -1, p)
                  for h, (scale, _) in zip(heights, groups))) % p == 0
        low, high = [], []
        for i in range(len(x)):
            extrema = []
            for side in (0, 1):
                records = [table[h][side][i] for table, h in zip(tables, heights)]
                value, mask = base[i]+sum(r[0] for r in records), 0
                for _, bits in records:
                    mask |= bits
                word = tuple(base[c]+sum(move[c] for j, move in enumerate(oriented)
                                        if mask >> j & 1) for c in range(len(x)))
                assert word[i] == value and norm(word) <= bound
                assert (dot(roots, word) % p == 0) == native
                extrema.append(value)
                work["coordinate_standins"] += 1
                if native and any(word):
                    witnesses.append(word)
            low.append(extrema[0])
            high.append(extrema[1])
        prices[heights] = (tuple(low), tuple(high), native)
    return witnesses, (groups, base, oriented, values, flips, prices)


def audit_group_menu(x, y, bound, roots, p, moves, work):
    witnesses, menu = group_menu(x, moves, roots, p, bound, work)
    groups, base, oriented, values, flips, prices = menu
    actual, native_nonzero = {}, False
    # Only this audit enumerates subsets, after all menu choices and prices exist.
    for mask in range(1 << len(moves)):
        word = tuple(x[i]+sum(move[i] for j, move in enumerate(moves) if mask >> j & 1)
                     for i in range(len(x)))
        bits = mask ^ flips
        assert word == tuple(base[i]+sum(move[i] for j, move in enumerate(oriented)
                             if bits >> j & 1) for i in range(len(x)))
        assert norm(word) <= bound
        heights = tuple(sum(values[j] for j in group if bits >> j & 1)
                        for _, group in groups)
        lo, hi = actual.setdefault(heights, ([None]*len(x), [None]*len(x)))
        for i, value in enumerate(word):
            lo[i] = value if lo[i] is None else min(lo[i], value)
            hi[i] = value if hi[i] is None else max(hi[i], value)
        native_nonzero |= any(word) and dot(roots, word) % p == 0
        work["audit_subsets"] += 1
    assert actual.keys() == prices.keys()
    for heights, (lo, hi) in actual.items():
        assert (tuple(lo), tuple(hi)) == prices[heights][:2]
    assert bool(witnesses) == bool(native_nonzero)
    work["families"] += 1
    work["max_groups"] = max(work["max_groups"], len(groups))
    work["native_families"] += bool(witnesses)
    pivot_count = sum(any(values[j] for j in group) for _, group in groups)
    return pivot_count, tuple(len(group) for _, group in groups)


def check_group_menus():
    work = Counter()
    # Controls force multiple pivots, neutral moves and an assigned-group hole.
    for x, y, roots, p, bound in (((0, 0), (2, -1), (1, 2), 5, 5),
                                  ((0, 0, 0), (1, 1, 1), (1, 4, 7), 17, 3),
                                  ((0, 0), (1, 1), (0, 1), 5, 2),
                                  ((0,)*5, (1,)*5, (27, 22, 9, 6, 29), 31, 5)):
        moves, _ = check_moves(x, y, bound)
        audit_group_menu(x, y, bound, roots, p, moves, work)
    control_native = work["native_families"]
    acquisition, multi = Counter(), None
    for x, y, bound, roots, p, moves in overflow_seeds(acquisition):
        count, sizes = audit_group_menu(x, y, bound, roots, p, moves, work)
        if count > 1 and multi is None:
            multi = (bound, x, y, sizes)
    work["overflow_native_families"] = work["native_families"]-control_native
    assert multi and work["height_holes"] and work["native_families"]
    return work, acquisition, multi


def offset_control():
    """A tiny legal slot chain has both zero and nonzero native decodings."""
    x, y, roots, p, bound = (0, 0), (2, -1), (1, 2), 5, 5
    moves, _ = check_moves(x, y, bound)
    base, available = x, []
    for move in moves:
        value = dot(roots, move) % p
        if value > p//2:
            base, move, value = add(base, move), negative(move), p-value
        if value:
            available.append((value, move))
    chain, total = [], 0
    for value, move in sorted(available):
        assert value <= total+1
        chain.append((value, move, total))
        total += value
    work = Counter()
    verify_layers(tuple(value for value, _, _ in chain), p, work,
                  physical=(base, chain, 1, roots, bound), brute=True)
    assert work["nonzero_native_targets"] and work["zero_native_targets"]
    return work


def main():
    started, work = perf_counter(), Counter()
    points = list(ball(2, 5))
    subset_checks = 0
    for x in points:
        for y in points:
            _, count = check_moves(x, y, 5, exhaustive=True)
            subset_checks += count
    for values, p in (((1,), 3), ((1, 1), 5), ((1, 2, 3), 5), ((1, 2, 4, 4), 7)):
        verify_layers(values, p, work, brute=True)
    print(f"PASS slots: {len(points)**2} pairs, {subset_checks} block subsets; "
          "opposite signs, unequal levels and padding included")
    synthetic = dict(work)
    control = offset_control()
    work = Counter()
    for values, p, physical in actual_chains(work):
        verify_layers(values, p, work, physical=physical)
    assert work["holes"]
    print(f"PASS synthetic tail maps: {synthetic}")
    print(f"PASS offset/sign control: {dict(control)}")
    print(f"PASS actual overflow chains: {dict(work)}")
    print("  all inverse tests exhaustive on [0,H); ambient-field density keeps the H/p factor")
    menus, acquisition, multi = check_group_menus()
    print(f"PASS complete-group menus: {dict(menus)}")
    print(f"  overflow acquisition: {dict(acquisition)}; first multi-pivot seed: {multi}")
    print("  subset enumeration audits only; DP heights, holes, roots and tuples are charged")
    print(f"  runtime {perf_counter()-started:.3f}s")


if __name__ == "__main__":
    main()
