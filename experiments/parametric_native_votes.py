"""Find all finite-alphabet strata of one shared Gaussian voting parameter.

The two RNG seeds were chosen by exploration on this previously studied example.
The search itself uses only the written source and energy bound; the native
minimum and its successful parameter are checked after the search.
"""

from collections import Counter
from itertools import combinations, product
from random import Random

from projective_edge_votes import (
    ONE,
    ZERO,
    ball,
    divide,
    gaussians,
    inverse,
    reduced,
    residue,
    slots,
    sparse_components,
    times,
)

CAP = 7
EDGES = tuple(combinations(range(4), 2))
DIGITS = tuple(gaussians(CAP))
DIGIT_SET = set(DIGITS)
NONZERO_RATIOS = {
    divide(u, v) for u in DIGITS for v in DIGITS if u != ZERO and v != ZERO
}


def add(x, y):
    a, b, c = x
    d, e, f = y
    return reduced(a * f + d * c, b * f + e * c, c * f)


def subtract(x, y):
    a, b, c = y
    return add(x, (-a, -b, c))


def affine_value(law, parameter):
    constant, linear = law
    return add(constant, times(linear, parameter))


def root(law):
    constant, linear = law
    if linear == ZERO:
        return None
    return divide(subtract(ZERO, constant), linear)


def sources():
    tested = 0
    visited = 0
    donors = []
    for used, word in ball(16):
        visited += 1
        if used == 16:
            tested += 1
            if not residue(word):
                donors.append(slots(word))
    first, second = Random(1), Random(19)
    laws = {}
    for i, j in EDGES:
        a, b = first.choice(donors), second.choice(donors)
        laws[i, j] = (a[i], b[i]), (a[j], b[j])
    return laws, (visited, tested, len(donors))


def strata(laws):
    points = set()
    comparisons = 0
    for numerator, denominator in laws.values():
        forms = [numerator, denominator]
        for ratio in NONZERO_RATIOS:
            forms.append(
                tuple(
                    subtract(x, times(ratio, y)) for x, y in zip(numerator, denominator)
                )
            )
        for form in forms:
            comparisons += 1
            t = root(form)
            if t is not None:
                points.add(t)
    generic = ZERO
    while generic in points:
        generic = add(generic, ONE)
    return points, generic, comparisons


def graphs(laws, parameter):
    # A nonzero gain can still cast a zero vote from zero even if no nonzero
    # alphabet entry maps into the alphabet. Zero numerator or denominator
    # disables the pair in both directions, by the written supplier convention.
    all_edges = [{i: ONE} for i in range(4)]
    usable = [{i: ONE} for i in range(4)]
    for (i, j), (first, second) in laws.items():
        a = affine_value(first, parameter)
        b = affine_value(second, parameter)
        if a == ZERO or b == ZERO:
            continue
        gain = divide(a, b)
        all_edges[i][j], all_edges[j][i] = gain, inverse(gain)
        if gain in NONZERO_RATIOS:
            usable[i][j], usable[j][i] = gain, inverse(gain)
    return all_edges, usable


def fits_votes(graph, actual):
    for i, neighbors in enumerate(graph):
        counts = Counter()
        for j, gain in neighbors.items():
            vote = times(gain, actual[j])
            if vote in DIGIT_SET:
                counts[vote] += 1
        correct = counts.pop(actual[i], 0)
        if correct < 2 or correct <= max(counts.values(), default=0):
            return False
    return True


def candidate_flats(usable):
    sites = tuple(range(4))
    histories = 0
    flats = set()
    for size in range(2, 5):
        for active in combinations(sites, size):
            edges = [(i, j) for i, j in combinations(active, 2) if j in usable[i]]
            for count in range(size - min(2, size // 2), size):
                for forest in combinations(edges, count):
                    histories += 1
                    labels = sparse_components(usable, active, forest)
                    if labels is not None:
                        flats.add(labels)
    return histories, flats


def price(labels):
    choices = []
    pivots = 0
    for tag in sorted({tag for tag, _ in labels if tag != -1}):
        feasible = []
        for pivot in DIGITS:
            pivots += 1
            if pivot == ZERO:
                continue
            row = tuple(
                times(value, pivot) if tag == group else ZERO for group, value in labels
            )
            if all(value in DIGIT_SET for value in row):
                feasible.append(row)
        choices.append(feasible)
    native = set()
    tuples = 0
    for rows in product(*choices):
        tuples += 1
        coordinates = [
            next((value for value in values if value != ZERO), ZERO)
            for values in zip(*rows)
        ]
        word = tuple(v[0] for v in coordinates) + tuple(v[1] for v in coordinates)
        if 0 < sum(a * a for a in word) <= CAP and not residue(word):
            native.add(word)
    return pivots, tuples, native


def main():
    laws, source_cost = sources()
    points, generic, comparisons = strata(laws)
    # Include the two controls even when they are not singular alphabet points.
    parameters = sorted(points | {generic, ZERO, ONE})
    cached = {}
    answers = {}
    stats = Counter()
    for parameter in parameters:
        graph, usable = graphs(laws, parameter)
        histories, flats = candidate_flats(usable)
        stats["forests"] += histories
        here = set()
        for flat in flats:
            if flat not in cached:
                pivots, tuples, words = price(flat)
                cached[flat] = words
                stats["pivots"] += pivots
                stats["tuples"] += tuples
            here.update(word for word in cached[flat] if fits_votes(graph, slots(word)))
        answers[parameter] = here
    recovered = set().union(*answers.values())
    # Validate only after all parameter strata and native fibers have been priced.
    native = set()
    audited = 0
    for used, word in ball(CAP):
        audited += 1
        if used and not residue(word):
            assert used == CAP
            native.add(word)
    for parameter, words in answers.items():
        graph, _ = graphs(laws, parameter)
        assert words == {word for word in native if fits_votes(graph, slots(word))}
    successful = {
        parameter: len(words) for parameter, words in answers.items() if words
    }
    assert not answers[ZERO] and not answers[ONE] and not answers[generic]
    assert len(native) == 16 and recovered <= native
    winner = (1, -2, 5)
    assert successful == {winner: 4} and len(recovered) == 4
    assert source_cost == (306049, 74864, 144) and audited == 12369
    assert (
        len(DIGITS),
        len(NONZERO_RATIOS),
        comparisons,
        len(points),
        len(parameters),
    ) == (21, 76, 468, 414, 415)
    assert (stats["forests"], len(cached), stats["pivots"], stats["tuples"]) == (
        555,
        521,
        11466,
        3484,
    )
    for word in answers[winner]:
        coord = slots(word)
        assert all(value != ZERO for value in coord)
        for (i, j), (a, b) in laws.items():
            ratio = divide(coord[i], coord[j])
            assert any(x != times(ratio, y) for x, y in zip(a, b))
    print(f"Source: {source_cost} ball records, grade-16 checks, native donors")
    print(
        f"{len(DIGITS)} digits, {len(NONZERO_RATIOS)} nonzero ratios, {comparisons} linear forms; "
        f"{len(points)} special Gaussian parameters and generic representative {generic}"
    )
    print(
        f"{len(parameters)} control/stratum representatives, {stats['forests']} forest trials, "
        f"{len(cached)} distinct flats, {stats['pivots']} pivots, {stats['tuples']} tuples"
    )
    print(
        f"Successful parameters: {successful}; {len(recovered)} distinct original minima. "
        f"Reference: {audited} original records and {len(native)} minima. Endpoints both empty."
    )


if __name__ == "__main__":
    main()
