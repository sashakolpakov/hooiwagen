"""Exact degree-eight replay of Gaussian residue-class measurements.

For a true minimum f of energy B and a native row g of energy B+2 in the
same class modulo 1+i, the four nonzero native words (f +/- g)/(1+i)
and (f +/- ig)/(1+i) have energy at least B. Hence both inner products
lie in {-1,0,1}. Their sum is B modulo 2 by the common class.

The positive replay enumerates the entire ambient shell B+2 to acquire its
rows and selects the least observed class before looking at the reference
minima. At Gaussian rank K this direct measurement search tries at most
5^K (2 floor(sqrt(B))+1)^(n-2K) rational systems (4^K for B odd).
The replay prints the actual counts. It does not implement the spectral
flat method or give a polynomial bound for obtaining enough near rows.
"""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from sympy import Matrix

from folded_anchor_windows import energy, evaluate
from skew_product_path_basis import direct_ball


def times_i(word):
    m = len(word) // 2
    return tuple(-a for a in word[m:]) + word[:m]


def gaussian_tag(word):
    m = len(word) // 2
    return sum(((a + b) % 2) << j for j, (a, b) in enumerate(zip(word, word[m:])))


def shell(dimension, budget):
    """Enumerate exact energy by removing one coefficient at a time."""
    if dimension == 1:
        last = isqrt(budget)
        if last * last == budget:
            yield (last,)
            if last:
                yield (-last,)
        return
    bound = isqrt(budget)
    for value in range(-bound, bound + 1):
        for tail in shell(dimension - 1, budget - value * value):
            yield (value,) + tail


def acquire(n, p, root, budget):
    assert n >= 2 and n & (n - 1) == 0 and pow(root, n, p) == p - 1
    classes = defaultdict(set)
    tested = native = 0
    for word in shell(n, budget + 2):
        tested += 1
        if evaluate(word, root, p):
            continue
        native += 1
        iw = times_i(word)
        representative = min(word, iw, tuple(-x for x in word), tuple(-x for x in iw))
        classes[gaussian_tag(word)].add(representative)
    assert 4 * sum(map(len, classes.values())) == native
    return classes, tested


def independent_rows(representatives):
    rows = []
    for word in sorted(representatives):
        trial = rows + [word, times_i(word)]
        rank = Matrix(trial).rank()
        if rank != len(rows):
            assert rank == len(trial)
            rows = trial
    return rows


def measure(rows, tag, p, root, budget):
    """Try all permissible pair readings and all free physical coordinates."""
    n = len(rows[0])
    matrix = Matrix(rows)
    pivots = matrix.rref()[1]
    free = [i for i in range(n) if i not in pivots]
    fixed = matrix[:, pivots]
    denominator = int(fixed.det())
    inverse_numerator = fixed.adjugate()
    free_columns = matrix[:, free]
    allowed = [v for v in product((-1, 0, 1), repeat=2) if (sum(v) - budget) % 2 == 0]
    values = range(-isqrt(budget), isqrt(budget) + 1)
    found = set()
    tested = 0
    for pairs in product(allowed, repeat=len(rows) // 2):
        readings = Matrix([x for pair in pairs for x in pair])
        for guess in product(values, repeat=len(free)):
            tested += 1
            rhs = readings - free_columns * Matrix(len(free), 1, guess)
            numerator = inverse_numerator * rhs
            if any(int(x) % denominator for x in numerator):
                continue
            word = [0] * n
            for j, num in zip(pivots, numerator):
                word[j] = int(num) // denominator
            for j, x in zip(free, guess):
                word[j] = x
            if energy(word) == budget and gaussian_tag(word) == tag and not evaluate(word, root, p):
                found.add(tuple(word))
    return found, tested


def independent_check(n, p, root, budget, classes):
    """Independent meet-in-the-middle ball join, executed after row selection."""
    ref = direct_ball(n, p, root, budget + 2)
    assert min(map(energy, ref)) == budget
    near = {x for x in ref if energy(x) == budget + 2}
    counts = Counter(map(gaussian_tag, near))
    assert counts == {t: 4 * len(rows) for t, rows in classes.items()}
    return {x for x in ref if energy(x) == budget}


def replay():
    # Order 16 excludes energies one and two. The first remaining budget is 3.
    n, p, root, budget = 8, 17, 3, 3
    classes, tested = acquire(n, p, root, budget)
    tag = min(classes)
    rows = independent_rows(classes[tag])
    found, systems = measure(rows, tag, p, root, budget)
    winners = independent_check(n, p, root, budget, classes)
    ranks = {t: len(independent_rows(words)) // 2 for t, words in classes.items()}
    assert tested == 2016 and len(classes) == 8 and set(ranks.values()) == {3}
    assert sum(map(len, classes.values())) * 4 == 112
    assert tag == 1 and len(classes[tag]) == 3 and systems == 576
    assert len(winners) == 32 and set(map(gaussian_tag, winners)) == set(classes)
    assert found == {f for f in winners if gaussian_tag(f) == tag} and len(found) == 4
    print("PASS p=17, root=3, B=3:", tested, "ambient norm-five words;",
          "112 native rows in eight Gaussian classes of rank three")
    print("least observed class", tag, "tested", systems, "systems;",
          "recovered four of 32 minima, including", min(found))

    # Fixed comparison input. The independent join checks B before using the
    # winning classes to assess whether any near row could have supplied one.
    n, p, root, budget = 8, 241, 111, 5
    classes, tested = acquire(n, p, root, budget)
    winners = independent_check(n, p, root, budget, classes)
    winning_classes = set(map(gaussian_tag, winners))
    assert tested == 5504 and len(winners) == 16 and len(winning_classes) == 4
    assert len(classes) == 4 and all(len(words) == 1 for words in classes.values())
    assert winning_classes.isdisjoint(classes)
    print("PASS p=241, root=111, B=5:", tested, "ambient norm-seven words;",
          "16 native rows in four classes, disjoint from the four classes of 16 minima")


if __name__ == "__main__":
    replay()
