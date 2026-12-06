"""Exact field-weighted prefix source from incomparable measured fits."""

from collections import Counter
from functools import cmp_to_key

from congruence_dither_anchors import SplitBall
from determinant_slack_profile import embeds, mul_matrix, vec, vector_poly
from flint import ctx, fmpq, fmpq_mat, fmpq_poly
from normalized_spectral_prefix_source import chart_fits, lift
from spectral_chart_priority import InputCharts, real_gram


def embedding_word(polynomial, exponent, n):
    coefficients = [fmpq(0)] * n
    for j, value in enumerate(polynomial.coeffs()):
        d = (j * exponent) % (2 * n)
        coefficients[d % n] += -value if d >= n else value
    return fmpq_poly(coefficients)


def run():
    n, p, omega, grade, cap = 8, 337, 191, 6, 45
    data = InputCharts(n, p, omega, grade, cap, 2, 2)
    coarse = InputCharts(n, p, omega, grade, cap, 0, 0)
    cy = data.cyclotomic
    exponents = range(1, n, 2)
    good_caps = [embedding_word(data.current, r, n) for r in exponents]
    raw_caps = [embedding_word(coarse.current, r, n) for r in exponents]

    def compare(left, right):
        delta = left - right
        if not delta:
            return 0
        value = embeds(delta, n)[0]
        assert value > 0 or value < 0
        return 1 if value > 0 else -1

    def inverse(value):
        return vector_poly(mul_matrix(value, cy).inv() * vec(fmpq_poly([1]), n))

    # Leave only the largest measured degree-two embedding unrefined. The
    # other three use actual degree-two covariance from the same charts.
    omitted = max(
        range(n // 2), key=cmp_to_key(lambda a, b: compare(good_caps[a], good_caps[b]))
    )
    caps = good_caps.copy()
    caps[omitted] = raw_caps[omitted]

    def waterfill(scale):
        limit = sorted((r * scale for r in caps), key=cmp_to_key(compare))
        right = fmpq_poly([n // 2 * grade])
        if compare(sum(limit, fmpq_poly()), right) < 0:
            return None
        fraction = len(limit)
        for upper in limit:
            candidate = right / fraction
            if compare(candidate, upper) <= 0:
                break
            right -= upper
            fraction -= 1
        positions = [
            min((scale * value, candidate), key=cmp_to_key(compare)) for value in caps
        ]
        log_bound = fmpq_poly([1])
        for z in positions:
            log_bound = log_bound * z % cy
        return log_bound, positions, candidate

    assert compare(waterfill(fmpq(1))[0], fmpq_poly([p])) >= 0
    lo, hi = 0, 4096
    while hi - lo > 1:
        mid = (lo + hi) // 2
        result = waterfill(fmpq(mid, 4096))
        if result is None or compare(result[0], fmpq_poly([p])) < 0:
            lo = mid
        else:
            hi = mid
    t = fmpq(lo, 4096)
    maximum, filled, level = waterfill(t)
    assert compare(maximum, fmpq_poly([p])) < 0
    weights = [inverse(q) - inverse(level) for q in filled]
    assert not weights[omitted]
    assert any(weights)
    assert all(compare(weight, fmpq_poly()) >= 0 for weight in weights)
    normalization = sum((a * w % cy for a, w in zip(weights, caps)), fmpq_poly()) / (
        n // 2
    )
    renorm = inverse(normalization)
    weights = [a * renorm % cy for a in weights]

    def weight(matrix):
        real = real_gram(matrix)
        return 4 * sum(
            (
                a * embedding_word(real, r, n) % cy
                for a, r in zip(weights, exponents)
                if a
            ),
            fmpq_poly(),
        )

    def allowed(actual):
        return compare(actual, fmpq_poly([t])) >= 0

    tape_work = Counter()
    marks = chart_fits(data, set(), tape_work)
    total = sum((row[-1] for row in marks), fmpq_mat(n, n))
    assert weight(total) == fmpq_poly([2 * n])
    routes = []
    for arcs in data.edges:
        route = {}
        for start, end, digit, error in arcs:
            route.setdefault(start, []).append((end, digit, error))
        routes.append(route)
    read_work = Counter()
    words = lift(
        data, marks, routes, None, t, read_work, weight=weight, allowed=allowed
    )
    # Only after prefix descent, inspect independent physical matches.
    truth = {w for w in SplitBall(p, data.weights, grade).fiber(0, grade) if any(w)}
    assert words == truth and len(words) == 16

    values = [float(embeds(a, n)[0]) for a in caps]
    trace = grade / (sum(values) / (n // 2))
    prod = 1
    for x in values:
        prod *= x
    determinant = (p / prod) ** (2 / n)
    print(f"caps={values}, degree0 place={omitted}")
    print(
        f"Cert lower thresholds trace={trace:.9f} det={determinant:.9f} water={float(t):.9f}"
    )
    print(f"Normalized field-weight total={2 * n}, original words={len(words)}")
    print(f"tape_work={dict(tape_work)}, exact_prefix_work={dict(read_work)}")


if __name__ == "__main__":
    ctx.prec = 230
    run()
