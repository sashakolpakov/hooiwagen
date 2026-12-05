"""Read a native word from signed polynomial moments of prime-pass counts."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt, prod

from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_localized_vector_source import solve_weighted_mark
from overflow_regression_cuts import first_overflow, terminal_targets


def word_records(edges, prime, scale):
    targets = defaultdict(list)
    for terminal, raw in terminal_targets(edges, prime, scale):
        targets[terminal].append(raw)
    forward = []
    for row in edges:
        outgoing = defaultdict(list)
        for source, dest, digit, error in row:
            outgoing[source].append((dest, digit, error))
        forward.append(outgoing)

    def visit(site, node, word, raw):
        if site == len(edges):
            gaps = tuple((raw - shift) // scale for shift in targets[node])
            assert all((raw - shift) % scale == 0 for shift in targets[node])
            if gaps:
                yield word, gaps
            return
        for dest, digit, change in forward[site].get(node, ()):
            yield from visit(site + 1, dest, word + (digit,), raw + change)

    yield from visit(0, (0, 0), (), 0)


def left_allocations(word, cap, places):
    support = [(abs(a), p if a > 0 else -p) for a, p in zip(word, places) if a]
    if all(magnitude == 1 for magnitude, _ in support):
        active = [p for _, p in support]
        for size in range(max(0, len(active) - cap), min(cap, len(active)) + 1):
            for selected in combinations(active, size):
                yield sum(selected)
        return

    def visit(j, ql, qr, shared, packed):
        if j == len(support):
            yield packed
            return
        a, place = support[j]
        for k in (0, a) if shared else range(a + 1):
            lp, rp = ql + k * k, qr + (a - k) ** 2
            if lp <= cap and rp <= cap:
                yield from visit(j + 1, lp, rp, shared or 0 < k < a, packed + place * k)

    yield from visit(0, 0, 0, False, 0)


def evaluate(coefficients, z):
    out = fmpq(0)
    for a in reversed(coefficients):
        out = out * z + a
    return out


def polynomial_envelope(histogram, label, r, degree, upper=False):
    """Exact small LP by vertex enumeration, only for the finite test."""
    opt = None
    for roots in combinations(range(r + 1), degree):
        denominator = prod(label - j for j in roots)
        values = [
            fmpq(prod(z - j for j in roots), denominator) for z in range(label + 1)
        ]
        if any(((-1 if upper else 1) * values[z]) > 0 for z in range(r + 1)):
            continue
        price = sum(mass * values[z] for z, mass in histogram.items())
        if opt is None or (price < opt[0] if upper else price > opt[0]):
            opt = price, values, roots
    assert opt is not None
    return opt


def square_envelope(histogram, label, r, degree):
    moments = [
        sum(mass * z**d for z, mass in histogram.items()) for d in range(2 * degree + 2)
    ]
    gram = fmpq_mat(
        [
            [label * moments[i + j] - moments[i + j + 1] for j in range(degree + 1)]
            for i in range(degree + 1)
        ]
    )
    coeff, defect = solve_weighted_mark(gram, [label**j for j in range(degree + 1)])
    weights = [evaluate(coeff, z) ** 2 for z in range(label + 1)]
    total = sum(mass * weights[z] for z, mass in histogram.items())
    return total, defect, total - defect / (label - r)


def signed_descent(records, values):
    layer = records
    output = ()
    work = 0
    while len(output) < len(layer[0][0]):
        bins = defaultdict(list)
        totals = defaultdict(fmpq)
        for record in layer:
            word, z, weight = record
            digit = word[len(output)]
            bins[digit].append(record)
            totals[digit] += weight * values[z]
        work += len(totals)
        digit = max(totals, key=totals.get)
        assert totals[digit] > 0
        output += (digit,)
        layer = bins[digit]
    assert all(word == output for word, _, _ in layer)
    assert any(values[z] > 0 and weight for _, z, weight in layer)
    return output, work


def replay(n, prime, root, grade, cap, primes):
    w = tuple((pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n))
    scale, _, edges, _, width = first_overflow(w, prime, grade, cap)
    records = list(word_records(edges, prime, scale))
    radius = max(abs(raw) for _, raws in records for raw in raws)
    assert prod(primes) > radius
    label, r = len(primes), 0
    product = 1
    for p in primes:
        product *= p
        if product > radius:
            break
        r += 1
    marginal = Counter()
    places = [(2 * isqrt(grade) + 1) ** i for i in range(n)]
    allocations = 0
    for word, raws in records:
        for left in left_allocations(word, (grade + 1) // 2, places):
            marginal[left] += len(raws)
            allocations += 1
    weight_records = []
    histogram = Counter()
    counter_check = 0
    for word, raws in records:
        ell = 0
        parent = sum(a * p for a, p in zip(word, places))
        for left in left_allocations(word, (grade + 1) // 2, places):
            ell += marginal[left] * marginal[parent - left]
            counter_check += 1
        mass = ell * ell
        for raw in raws:
            z = sum(raw % p == 0 for p in primes)
            assert z <= r or z == label
            histogram[z] += mass
            weight_records.append((word, z, mass))
    assert counter_check == allocations
    U = sum(histogram.values())
    mask = fmpq(sum(z * mass for z, mass in histogram.items()), label)
    low_linear = (label * mask - r * U) / ((label - r) * U)
    print(
        f"p={prime}, B={grade}, scale={scale}, width={width}, "
        f"physical reaches={len(records)}, allocation scans per pass={allocations}, "
        f"marginal keys={len(marginal)}, raw H={radius}, bank size={label}, r={r}, "
        f"first moment floor {float(low_linear):.8g}",
        flush=True,
    )
    word = None
    for d in range(1, r + 2):
        price, values, roots = polynomial_envelope(histogram, label, r, d)
        upper, _, upper_roots = polynomial_envelope(histogram, label, r, d, upper=True)
        print(
            f"degree={d}, lower/root={float(price / U):.8g}, roots={roots}, "
            f"upper/root={float(upper / U):.8g}, roots={upper_roots}",
            flush=True,
        )
        if price > 0:
            word, queries = signed_descent(weight_records, values)
            assert (
                energy(word) == grade
                and sum(a * b for a, b in zip(w, word)) % prime == 0
            )
            print(
                f"verified first target at {queries} exact prefix prices, "
                f"same-degree positive source floor {float(price / upper):.8g}",
                flush=True,
            )
            break
    assert word is not None
    for d in range(r + 1):
        total, defect, lower = square_envelope(histogram, label, r, d)
        ratio = float(lower / total) if total else 0
        print(
            f"square degree={d}, signed purity floor={ratio:.8g}, zero defect={not defect}",
            flush=True,
        )
        if lower > 0 and ratio >= 0.95:
            break
    reference = {v for v in SplitBall(prime, w, grade).fiber(0, grade) if any(v)}
    assert word in reference and all(energy(v) == grade for v in reference)
    independent = sum(
        weight for v, z, weight in weight_records if v in reference and z == label
    )
    assert independent == histogram[label]
    print(
        f"independent shortest words={len(reference)}, "
        f"ambient purity {float(histogram[label] / U):.9g}, "
        f"linear mask observed purity {float(histogram[label] / mask):.9g}, "
        f"fitted observed purity {float(histogram[label] / total):.9g}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", choices=("1153", "4993", "47809"), default="1153")
    args = parser.parse_args()
    fixtures = {
        "1153": (16, 1153, 194, 4, 24),
        "4993": (16, 4993, 469, 4, 32),
        "47809": (16, 47809, 21588, 8, 500),
    }
    replay(*fixtures[args.fixture], (2, 3, 5, 7, 11, 13, 17))
