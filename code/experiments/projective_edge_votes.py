"""Exact finite replays for joint recovery from noisy projective pair readings."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt
from random import Random

from foreign_pair_field_line import N, P, ball, residue

ZERO = (0, 0, 1)
ONE = (1, 0, 1)
NO_LABEL = (-1, ZERO)


def reduced(a, b, denominator=1):
    if denominator < 0:
        a, b, denominator = -a, -b, -denominator
    divisor = gcd(a, b, denominator)
    return a // divisor, b // divisor, denominator // divisor


def times(left, right):
    a, b, u = left
    c, d, v = right
    return reduced(a * c - b * d, a * d + b * c, u * v)


def inverse(value):
    a, b, u = value
    assert a or b
    return reduced(a * u, -b * u, a * a + b * b)


def divide(left, right):
    return times(left, inverse(right))


def slots(word):
    return tuple((a, b, 1) for a, b in zip(word[: N // 2], word[N // 2 :]))


def gaussians(cap):
    for a in range(-isqrt(cap), isqrt(cap) + 1):
        radius = isqrt(cap - a * a)
        for b in range(-radius, radius + 1):
            yield a, b, 1


def sparse_components(graph, active, edge_set):
    """Use only the guessed edges to normalize within each unknown component."""
    neighbors = {i: [] for i in active}
    for i, j in edge_set:
        neighbors[i].append(j)
        neighbors[j].append(i)
    labels = [NO_LABEL] * len(graph)
    components = 0
    for root in active:
        if labels[root] != NO_LABEL:
            continue
        components += 1
        if components > 2:
            return None
        labels[root] = root, ONE
        work = [root]
        size = 0
        while work:
            i = work.pop()
            size += 1
            for j in neighbors[i]:
                expected = root, times(graph[j][i], labels[i][1])
                if labels[j] == NO_LABEL:
                    labels[j] = expected
                    work.append(j)
                elif labels[j] != expected:
                    return None
        if size < 2:
            return None
    return tuple(labels)


def vote_counts(graph, i, labels, sample):
    counts = Counter()
    for j in sample:
        gain = graph[i].get(j)
        if gain is None:
            continue
        tag, value = labels[j]
        vote = NO_LABEL if tag == -1 else (tag, times(gain, value))
        counts[vote] += 1
    return counts


def dominates(counts, expected, minimum):
    correct = counts.pop(expected, 0)
    return correct >= minimum and correct > max(counts.values(), default=0)


def supported_flats(graph):
    """Take all four vertices as the small replay's sampling set."""
    sites = tuple(range(len(graph)))
    possible = set()
    histories = 0
    for size in range(2, len(graph) + 1):
        for active in combinations(sites, size):
            edges = [(i, j) for i, j in combinations(active, 2) if j in graph[i]]
            for edge_count in range(size - min(2, size // 2), size):
                for edge_set in combinations(edges, edge_count):
                    histories += 1
                    labels = sparse_components(graph, active, edge_set)
                    if labels is not None:
                        possible.add(labels)
    live = {
        labels
        for labels in possible
        if all(
            dominates(vote_counts(graph, i, labels, sites), labels[i], 2) for i in sites
        )
    }
    return histories, live


def price_flat(labels, cap):
    """Pivot value in each component is an actual coordinate of the full word."""
    roots = sorted({tag for tag, _ in labels if tag != -1})
    per_component = []
    probes = 0
    for root in roots:
        choices = []
        for pivot in gaussians(cap):
            probes += 1
            if pivot == ZERO:
                continue
            values = tuple(
                times(weight, pivot) if tag == root else ZERO for tag, weight in labels
            )
            if any(c != 1 for _, _, c in values):
                continue
            used = sum(a * a + b * b for a, b, _ in values)
            if used <= cap:
                choices.append((used, values))
        per_component.append(choices)
    hits = set()
    tuples = 0
    for choices in product(*per_component):
        tuples += 1
        if sum(used for used, _ in choices) > cap:
            continue
        coordinate_lists = [values for _, values in choices]
        values = [
            (sum(v[0] for v in row), sum(v[1] for v in row))
            for row in zip(*coordinate_lists)
        ]
        word = tuple(a for a, _ in values) + tuple(b for _, b in values)
        if not residue(word):
            hits.add(word)
    return hits, probes, tuples


def random_graph(donors, seed):
    size = len(donors[0])
    graph = [{i: ONE} for i in range(size)]
    gen = Random(seed)
    for i, j in combinations(range(size), 2):
        donor = gen.choice(donors)
        if donor[i] != ZERO and donor[j] != ZERO:
            graph[i][j] = divide(donor[i], donor[j])
            graph[j][i] = inverse(graph[i][j])
    return graph


def native_replay():
    # The native source uses only oracle calls at the stated higher energy.
    # The generator traverses a ball, and native membership is queried only on grade 16.
    visited = tested = 0
    donors = []
    for used, word in ball(16):
        visited += 1
        if used == 16:
            tested += 1
            if not residue(word):
                donors.append(slots(word))
    seen = set()
    recovered = set()
    histories = pivots = tuples = successes = 0
    for seed in range(512):
        graph = random_graph(donors, seed)
        attempts, flats = supported_flats(graph)
        histories += attempts
        live = set()
        for flat in flats:
            if flat not in seen:
                new, count, cost = price_flat(flat, 7)
                pivots += count
                tuples += cost
                recovered.update(new)
                seen.add(flat)
        if flats:
            for word in recovered:
                actual = tuple((0, z) if z != ZERO else NO_LABEL for z in slots(word))
                if all(
                    dominates(vote_counts(graph, i, actual, range(4)), actual[i], 2)
                    for i in range(4)
                ):
                    live.add(word)
            successes += bool(live)

    # Independent verification after source construction and child pricing.
    native = set()
    audit_count = 0
    for used, word in ball(7):
        audit_count += 1
        if used and not residue(word):
            assert used == 7
            native.add(word)
    assert len(native) == 16 and len(recovered) == 4 and recovered <= native
    assert (visited, tested, len(donors), audit_count) == (306049, 74864, 144, 12369)
    assert (histories, len(seen), pivots, tuples, successes) == (
        24160,
        7769,
        185472,
        11960,
        1,
    )
    direct = {
        tuple(divide(z, next(w for w in donor if w != ZERO)) for z in donor)
        for donor in donors
    }
    assert all(
        tuple(divide(z, next(w for w in slots(word) if w != ZERO)) for z in slots(word))
        not in direct
        for word in native
    )
    print(
        f"n={N} p={P}, 512 fixed tables from {len(donors)} donors at 16; "
        f"{visited} coefficient records, {tested} exact-grade residue queries"
    )
    print(
        f"{histories} candidate forests, {len(seen)} different supported flats, "
        f"{pivots} Gaussian pivot trials, {tuples} completion tuples"
    )
    print(
        f"{len(recovered)} native minima found; {successes} tables with an actual "
        f"plurality-covered word. Full audit: {audit_count} words, {len(native)} at minimum 7."
    )


def planted_replay():
    # This graph is constructed from the test word to exercise high noise and zero slots.
    true = (0, 1, 2, 1, 2, 0, 2, 1, 1, 2, 0, 2, 1, 2, 1, 2, 1, 2, 1, 2)
    side = (2, 0, 1, 1, 0, 2, 0, 1, 0, 1, 2, 1, 0, 1, 0, 1, 0, 1, 0, 0)
    n = len(true)
    graph = [{i: ONE} for i in range(n)]
    for index, (i, j) in enumerate(combinations(range(n), 2)):
        if side[i] == side[j]:
            gain = reduced(true[i], 0, true[j]) if true[j] else ONE
        else:
            gain = reduced(1000 + 10 * index, 0)
        graph[i][j], graph[j][i] = gain, inverse(gain)
    truth = tuple(NO_LABEL if x == 0 else (0, (x, 0, 1)) for x in true)
    good = [vote_counts(graph, i, truth, range(n))[truth[i]] for i in range(n)]
    assert all(
        dominates(vote_counts(graph, i, truth, range(n)), truth[i], 1) for i in range(n)
    )
    assert max(good) < n / 2
    sample = tuple(range(8))
    found = set()
    attempts = 0
    for seed_values in product(range(3), repeat=len(sample)):
        attempts += 1
        labels = tuple(NO_LABEL if x == 0 else (0, (x, 0, 1)) for x in seed_values)
        full = []
        for i in range(n):
            counts = vote_counts(graph, i, labels, sample)
            maximum = max(counts.values())
            winners = [label for label, count in counts.items() if count == maximum]
            if len(winners) != 1 or (
                winners[0] != NO_LABEL and winners[0][1] not in ((1, 0, 1), (2, 0, 1))
            ):
                break
            full.append(winners[0])
        if len(full) == n and all(full[j] == labels[j] for j in sample):
            found.add(tuple(full))
    assert truth in found and (min(good), max(good), attempts, len(found)) == (
        3,
        9,
        6561,
        4,
    )
    print(
        f"Constructed submajority case: {n} sites, correct votes {min(good)}..{max(good)}, "
        f"8 named sites, {attempts} alphabet assignments, {len(found)} survivors; planted word recovered."
    )


if __name__ == "__main__":
    native_replay()
    planted_replay()
