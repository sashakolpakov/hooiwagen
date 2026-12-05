"""Test a polynomial lower bound on redundant balanced-child overlap."""

import argparse
from collections import defaultdict
from itertools import product
from math import isqrt

from congruence_dither_anchors import SplitBall, energy
from flint import fmpq
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_vector_source import polynomial_fit, trace


def legal_splits(word, cap):
    for left in product(*(range(min(0, digit), max(0, digit) + 1) for digit in word)):
        right = tuple(x - y for x, y in zip(word, left))
        if (
            sum(a != 0 and b != 0 for a, b in zip(left, right)) <= 1
            and energy(left) <= cap
            and energy(right) <= cap
        ):
            yield left, right


def written_charts(edges, split, prime, scale, cap):
    """Explicit small-fixture path audit of the graded marginal transfer."""
    targets = defaultdict(list)
    for terminal, target in terminal_targets(edges, prime, scale):
        targets[terminal].append(target)
    forward = []
    for row in edges:
        outgoing = defaultdict(list)
        for source, dest, digit, error in row:
            outgoing[source].append((dest, digit, error))
        forward.append(outgoing)
    charts = defaultdict(list)
    records = {}
    work = 0

    def visit(state, site, word, raw, bridge):
        nonlocal work
        work += 1
        if site == len(edges):
            if not targets[state]:
                return
            splits = tuple(legal_splits(word, cap))
            assert splits and word not in records
            gaps = tuple((raw - target) // scale for target in targets[state])
            assert all((raw - target) % scale == 0 for target in targets[state])
            records[word] = splits, gaps
            for target, gap in zip(targets[state], gaps):
                charts[bridge, state, target].append((word, len(splits), gap))
            return
        if site == split:
            bridge = state
        for dest, digit, delta in forward[site].get(state, ()):
            visit(dest, site + 1, word + (digit,), raw + delta, bridge)

    visit((0, 0), 0, (), 0, None)
    return charts, records, work


def chart_fit(rows, degree, grade):
    n = len(rows[0][0])
    size = n + 1
    joint = [[[0] * size for _ in range(size)] for _ in range(2 * degree + 1)]
    for word, mult, delta in rows:
        features = word + (1,)
        live = [i for i, digit in enumerate(features) if digit]
        for k, moment in enumerate(joint):
            scale = mult * delta**k
            for i in live:
                for j in live:
                    moment[i][j] += scale * features[i] * features[j]
    fit, cov = polynomial_fit(joint, degree, list(range(n)))

    def prices(word, delta):
        output = []
        live = [(i, v) for i, v in enumerate(word + (1,)) if v]
        for j in range(n):
            value = fmpq(0)
            for k in reversed(range(degree + 1)):
                value *= delta
                value += sum(v * fit[j, k * size + i] for i, v in live)
            output.append(value)
        return sum(value * value for value in output) / grade

    return prices, trace(cov) / grade


def first_primes(count):
    primes = []
    candidate = 2
    while len(primes) < count:
        if all(candidate % p for p in primes if p <= isqrt(candidate)):
            primes.append(candidate)
        candidate += 1
    return primes


def prime_error(primes, bound, carry_count):
    product = 1
    possible = 0
    for prime in primes:
        product *= prime
        if product > bound:
            break
        possible += 1
    return fmpq(carry_count * possible, len(primes))


def price_overlap(records, marginal, pair_price, primes):
    """Literal finite audit of the three- and four-copy contractions."""
    n0 = n_mask = h_mask = fmpq(0)
    stats = {}
    work = 0
    for word, (splits, gaps) in records.items():
        ell = high = alpha = fmpq(0)
        for left, right in splits:
            a, b = marginal[left], marginal[right]
            shared = pair_price[word]
            assert 0 <= shared <= min(a, b)
            ell += a * b
            high += a * b * (a + b - shared)
            alpha += min(a, b)
        work += len(splits)
        mark = fmpq(sum(g % p == 0 for g in gaps for p in primes), len(primes))
        ell2 = ell * ell
        n0 += ell2
        n_mask += mark * ell2
        h_mask += mark * high
        stats[word] = (ell2, high, alpha, mark)
    bound = max(abs(g) for _, gaps in records.values() for g in gaps)
    carries = max(len(gaps) for _, gaps in records.values())
    epsilon = prime_error(primes, bound, carries)
    return (n0, n_mask, h_mask, epsilon), stats, work


def replay(n, prime, root, grade, width, degree, prime_count):
    w = tuple((pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n))
    scale, live, edges, _, _ = first_overflow(w, prime, grade, width)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    charts, records, path_work = written_charts(
        edges, layer, prime, scale, (grade + 1) // 2
    )
    marginal = defaultdict(fmpq)
    pair_price = defaultdict(fmpq)
    normalizer = fmpq(0)
    fit_updates = 0
    for rows in charts.values():
        price, mass = chart_fit(rows, degree, grade)
        normalizer += mass
        fit_updates += len(rows)
        if not mass:
            continue
        total = fmpq(0)
        for word, multiplicity, gap in rows:
            weight = price(word, gap)
            total += multiplicity * weight
            if weight:
                pair_price[word] += weight
                for left, _ in records[word][0]:
                    marginal[left] += weight
        assert total == mass
    assert sum(marginal.values()) == normalizer > 0
    primes = first_primes(prime_count)
    vals, outputs, split_work = price_overlap(records, marginal, pair_price, primes)
    n0, n_mask, h_mask, epsilon = vals
    native = {word for word in SplitBall(prime, w, grade).fiber(0, grade) if any(word)}
    assert native <= outputs.keys() and all(energy(word) == grade for word in native)
    exact_n = sum(outputs[word][0] for word in native)
    exact_h = sum(outputs[word][1] for word in native)
    assert n_mask - epsilon * n0 <= exact_n <= n_mask and exact_h <= h_mask
    max_alpha = max(outputs[word][2] for word in native) / normalizer
    direct = max(len(records[word][0]) for word in native) / normalizer
    moment = exact_n / (normalizer * exact_h)
    approx = max(fmpq(0), n_mask - epsilon * n0) / (normalizer * h_mask)
    assert direct <= max_alpha and approx <= moment <= max_alpha
    accepted_mask = sum(outputs[word][0] * outputs[word][3] for word in native)
    masked_floor = max(fmpq(0), 1 - epsilon * n0 / n_mask)
    assert masked_floor <= accepted_mask / n_mask <= 1
    blanket = min(len(records[word][0]) for word in records) ** 2
    assert all(outputs[word][0] >= blanket for word in native)
    uniform_size = len(
        set(marginal) - {word for word in marginal if not marginal[word]}
    )
    print(
        f"native p={prime} B={grade} scale={scale} degree={degree} "
        f"charts={len(charts)} path steps={path_work} fit records={fit_updates} "
        f"valid split scans={split_work} marginal keys={uniform_size}",
        flush=True,
    )
    print(
        f"masked collision mass {float(accepted_mask / n_mask):.9g}, "
        f"certified {float(masked_floor):.9g}, "
        f"uniform lower clip mass {float(len(native) * blanket / n_mask):.9g}",
        flush=True,
    )
    print(
        f"normalizer {float(normalizer):.9g}, native words {len(native)}, "
        f"max overlap {float(max_alpha):.9g}, multiplicity floor {float(direct):.9g}, "
        f"exact moment floor {float(moment):.9g}, {prime_count}-prime floor "
        f"{float(approx):.9g}, mark error {float(epsilon):.6g}, "
        f"numerator purity {float(exact_n / n0):.6g}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", choices=("337", "641"), default="337")
    parser.add_argument("--degree", type=int, default=2)
    parser.add_argument("--primes", type=int, default=128)
    args = parser.parse_args()
    fixtures = {"337": (8, 337, 191, 6, 45), "641": (16, 641, 160, 4, 100)}
    replay(*fixtures[args.fixture], args.degree, args.primes)
