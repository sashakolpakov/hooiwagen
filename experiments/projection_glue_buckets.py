"""Instrument exact two-lane tests using marginal buckets and projection glue."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations

import affine_residual_carry_search as replay
from flint import fmpz_mat


def pivot_rows(rows):
    return tuple((next(j for j, x in enumerate(row) if x), row) for row in rows)


def chain(lifts, sites, stats):
    lattices = [()] * (len(lifts) + 1)
    for i in reversed(range(len(lifts))):
        row = tuple(lifts[i][j] for j in sites)
        hnf = fmpz_mat([row, *lattices[i + 1]]).hnf().tolist()
        lattices[i] = tuple(tuple(map(int, row)) for row in hnf if any(row))
        stats["projection_hnfs"] += 1
    return lattices


def direct_sum(left, right, degree):
    zero = (0,) * degree
    return tuple(row + zero for row in left) + tuple(zero + row for row in right)


def coordinates(word, pivot):
    res = list(word)
    coeffs = []
    for j, row in pivot:
        q, r = divmod(res[j], row[j])
        assert r == 0
        coeffs.append(q)
        if q:
            for k in range(j, len(row)):
                res[k] -= q * row[k]
    assert not any(res)
    return coeffs


def index(parent, child):
    assert len(parent) == len(child)
    if parent == child:
        return 1
    pr = pivot_rows(parent)
    return abs(int(fmpz_mat([coordinates(row, pr) for row in child]).det()))


def marginal_buckets(words, pair_pivots, lane_pivots, zero, is_left):
    result = defaultdict(set)
    for word in words:
        key = replay.quotient_remainder(word, lane_pivots)
        padded = word + zero if is_left else zero + word
        result[key].add(replay.quotient_remainder(padded, pair_pivots))
    return dict(result)


def install(classify=True):
    glue_counts = Counter()

    def guards(lifts, grades, degree, stats, use_pairs=False, limit=4096):
        out = [[] for _ in range(len(lifts) + 1)]
        lane_words = [replay.small_grade_words(degree, e, limit) for e in grades]
        active = [j for j, words in enumerate(lane_words) if words is not None]
        lane_sites = [
            tuple(range(j * degree, (j + 1) * degree)) for j in range(len(grades))
        ]
        lanes = {j: chain(lifts, lane_sites[j], stats) for j in active}
        for j, lattice in lanes.items():
            for i, basis in enumerate(lattice):
                if i and basis == lattice[i - 1]:
                    continue
                pivots = pivot_rows(basis)
                if len(pivots) == degree and all(row[k] == 1 for k, row in pivots):
                    continue
                vals = {
                    replay.quotient_remainder(word, pivots) for word in lane_words[j]
                }
                stats["projection_entries"] += len(vals)
                out[i].append((lane_sites[j], pivots, vals, None, None))
        if not use_pairs:
            return out
        for a, b in combinations(active, 2):
            words_a, words_b = lane_words[a], lane_words[b]
            if len(words_a) * len(words_b) > limit:
                continue
            sites = lane_sites[a] + lane_sites[b]
            lattice = chain(lifts, sites, stats)
            ga = lanes[a]
            gb = lanes[b]
            last = None
            for i, lab in enumerate(lattice):
                la, lb = ga[i], gb[i]
                if i and lab == lattice[i - 1]:
                    continue
                uncoupled = direct_sum(la, lb, degree)
                stats["changed_pair_depths"] += 1
                if classify:
                    gamma = index(uncoupled, lab) if len(uncoupled) == len(lab) else 0
                    glue_counts[gamma] += 1
                    if last is not None and gamma and len(lattice[last[0]]) == len(lab):
                        j, prior = last
                        if prior:
                            da, db = index(ga[j], la), index(gb[j], lb)
                            dpair = index(lattice[j], lab)
                            assert dpair % da == dpair % db == 0
                            assert gamma * da * db == prior * dpair
                            stats["glue_recurrence_checks"] += 1
                    last = (i, gamma)
                if lab == uncoupled:
                    stats["structurally_redundant_pairs"] += 1
                    continue
                pp, pa, pb = pivot_rows(lab), pivot_rows(la), pivot_rows(lb)
                zero = (0,) * degree
                ma = marginal_buckets(words_a, pp, pa, zero, True)
                mb = marginal_buckets(words_b, pp, pb, zero, False)
                stats["projection_entries"] += sum(map(len, ma.values()))
                stats["projection_entries"] += sum(map(len, mb.values()))
                stats["marginal_bucket_entries"] += len(ma) + len(mb)
                out[i].append((sites, pp, (degree, pa, ma), (pb, mb), {}))
        return out

    def projected_membership(target, pp, left, right, memo, stats):
        if right is None:
            return target in left
        if target in memo:
            return memo[target]
        degree, pa, words_a = left
        pb, words_b = right
        key_a = replay.quotient_remainder(target[:degree], pa)
        key_b = replay.quotient_remainder(target[degree:], pb)
        a, b = words_a.get(key_a, ()), words_b.get(key_b, ())
        if len(a) > len(b):
            a, b = b, a
        cost = 0
        good = False
        for z in a:
            cost += 1
            diff = tuple(t - x for t, x in zip(target, z))
            if replay.quotient_remainder(diff, pp) in b:
                good = True
                break
        memo[target] = good
        stats["pair_memo_entries"] += 1
        stats["pair_lookup_steps"] += cost
        return good

    replay.projection_guards = guards
    replay.projected_membership = projected_membership
    return glue_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-classification", action="store_true")
    args = parser.parse_args()
    glue = install(not args.skip_classification)
    replay.run(64, 67073, 1266, 8, parity=True, signed=False, projection=2)
    if glue:
        assert glue[1] == 9949 and glue[0] == 7183 and sum(glue.values()) == 18204
        print("Pair glue profile (0 denotes positive rank):", glue)


if __name__ == "__main__":
    main()
