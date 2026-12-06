"""Recover all finite physical prefix counts with squared AP character probes."""

from collections import Counter, defaultdict
from math import comb, factorial
from random import Random

from congruence_dither_anchors import ball, dot, energy, native_rows
from flint import acb, acb_poly, acb_series, arb, ctx, fmpq


def power_sums(length, degree):
    sums = []
    for k in range(degree + 1):
        value = length ** (k + 1) - sum(comb(k + 1, j) * sums[j] for j in range(k))
        assert value % (k + 1) == 0
        sums.append(value // (k + 1))
    return sums


def squared_bank(prime, length, degree):
    """Finite moment oracle, implemented by evaluating each priced bin literally."""
    ctx.cap = degree + 1
    ctx.prec = 384
    phase = acb(0, 2 * arb.pi() / prime)
    middle = min(prime // length, prime // 2)
    radius = fmpq(prime, length)
    powers = power_sums(length, degree)
    central = acb_poly(
        [
            (phase * radius) ** k * powers[k] / (length * factorial(k))
            for k in range(degree + 1)
        ]
    )
    weights = [None] * (prime // 2 + 1)
    for z in range(middle + 1):
        weights[z] = abs(central(acb(z / arb(radius)))) ** 2
    bins = 1
    lower = middle + 1
    while lower <= prime // 2:
        upper = min(2 * lower - 1, prime // 2)
        center = fmpq(lower + upper, 2)
        radius = fmpq(3 * lower, 4)
        u = acb_series([phase * center, phase * radius]).exp()
        reciprocals = 1 / ((1 - u) * (1 - 1 / u) * length**2)
        denominator = acb_poly([reciprocals[k] for k in range(degree + 1)])
        for z in range(lower, upper + 1):
            numerator = 2 - 2 * (phase * ((length * z) % prime)).exp().real
            weights[z] = (denominator(acb((z - center) / radius)) * numerator).real
        bins += 2
        lower = upper + 1
    return weights, bins, middle, phase


def verify_bank(weights, length, phase):
    """Audit only. Check pointwise error independently by literal character sums."""
    errors = []
    for z, approx in enumerate(weights):
        root = (phase * z).exp()
        direct = sum(root**k for k in range(length)) / length
        errors.append(abs(abs(direct) ** 2 - approx).abs_upper())
    error = max(errors)
    assert error < arb(2) ** -32
    return error


def least_probe_length(records, copies, prime):
    low, high = 2, prime
    assert high**copies >= 16 * records
    while low < high:
        middle = (low + high) // 2
        if middle**copies >= 16 * records:
            high = middle
        else:
            low = middle + 1
    return low


def run(n=8, prime=337, root=191, copies=3, draws=9):
    assert pow(root, n, prime) == prime - 1 and draws % 2 == 1
    row = tuple(pow(root, j, prime) for j in range(n))
    cap = min(map(energy, native_rows(prime, row)))
    records = [(e, word, dot(row, word) % prime) for e, word in ball(n, cap) if e]
    length = least_probe_length(len(records), copies, prime)
    weights, bins, central, phase = squared_bank(prime, length, 110)
    error = verify_bank(weights, length, phase)
    rng = Random(91)
    masks = [tuple(rng.randrange(prime) for _ in range(copies)) for _ in range(draws)]
    scale = 1 << 40
    strength = []
    for mask in masks:
        readings = []
        for s in range(prime):
            value = arb(1)
            for t in mask:
                r = t * s % prime
                value *= weights[min(r, prime - r)]
            rounded = round(scale * float(value))
            assert abs(value - arb(fmpq(rounded, scale))).abs_upper() < arb(2) ** -39
            readings.append(rounded)
        strength.append(readings)

    moments = defaultdict(lambda: [0] * draws)
    for grade, word, s in records:
        for i in range(n + 1):
            accum = moments[grade, word[:i]]
            for j, sample in enumerate(strength):
                accum[j] += sample[s]
    mid = draws // 2
    counts = {
        key: sorted((v + scale // 2) // scale for v in totals)[mid]
        for key, totals in moments.items()
    }
    minimum = min(e for e in range(1, cap + 1) if counts.get((e, ()), 0))
    recovered = {
        word
        for (e, word), value in counts.items()
        if len(word) == n and e == minimum and value
    }

    # Independent audit of every physical prefix after the median has run.
    reference = Counter(
        (e, word[:i]) for e, word, s in records if s == 0 for i in range(n + 1)
    )
    truth = {
        word
        for (e, word), value in reference.items()
        if e == minimum and len(word) == n and value
    }
    assert counts == {key: reference[key] for key in counts} and recovered == truth
    leakages = [sum(sample[s] for _, _, s in records if s != 0) for sample in strength]
    assert (
        len(recovered) == 16
        and minimum == 6
        and sum(v < scale // 4 for v in leakages) > mid
    )
    print(
        f"n={n}, p={prime}: {len(records)} records, {len(counts)} grade-prefix counts"
    )
    print(
        f"Probe length {length}, {copies} copies, {bins} bins, center radius {central}, {draws} draws"
    )
    print(
        f"Pointwise audit error {error.str(4)}, leakage range {min(leakages) / scale:.7g}..{max(leakages) / scale:.7g}"
    )
    print(
        f"All counts agree with the independent audit, minimum {minimum}, {len(recovered)} words"
    )


if __name__ == "__main__":
    run()
