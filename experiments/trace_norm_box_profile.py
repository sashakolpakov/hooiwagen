"""A massively inflated upper Gram with a thin trace-and-norm box."""

from fractions import Fraction
from math import prod

from determinant_slack_profile import (
    embeds,
    evaluate,
    exact_sqrt,
    gram,
    ideal_basis,
    mul_matrix,
    nearest_plane,
    vec,
    vector_poly,
)
from flint import arb, ctx, fmpq, fmpq_poly


def fq(x):
    return fmpq(x.numerator, x.denominator)


def outward_dyadic(value, bits, upper):
    scaled = value * (1 << bits)
    outer = scaled.upper() if upper else scaled.lower()
    integer = (outer.ceil() if upper else outer.floor()).unique_fmpz()
    assert integer is not None
    result = Fraction(int(integer), 1 << bits)
    assert arb(fq(result)) >= value if upper else arb(fq(result)) <= value
    return result


def rational_profile(values, bits):
    m = len(values)
    n = 2 * m
    indices = range(1, n, 2)
    coefficients = [fmpq(0)] * n
    coefficients[0] = fq(sum(values) / m)
    for j in range(1, m):
        entry = (
            sum(
                arb(fq(v)) * arb.cos_pi_fmpq(fmpq(r * j, n))
                for v, r in zip(values, indices)
            )
            / m
        )
        value = fq(outward_dyadic(entry, bits, True))
        coefficients[j], coefficients[n - j] = value, -value
    return fmpq_poly(coefficients)


def maximizing_tuple(caps, total):
    if total <= 0 or sum(caps) < total:
        return None
    order = sorted(range(len(caps)), key=caps.__getitem__)
    remaining = total
    output = [None] * len(order)
    for consumed, site in enumerate(order):
        target = remaining / (len(order) - consumed)
        if target <= caps[site]:
            for future in order[consumed:]:
                output[future] = target
            return output
        output[site] = caps[site]
        remaining -= caps[site]
    raise AssertionError


def feasible_brackets(caps, total, norm):
    center = maximizing_tuple(caps, total)
    assert center is not None and prod(center) >= norm
    brackets = []
    for i in range(len(caps)):
        others = caps[:i] + caps[i + 1 :]

        def feasible(value, others=others):
            remaining = maximizing_tuple(others, total - value)
            return remaining is not None and value * prod(remaining) >= norm

        lo, hi = Fraction(0), center[i]
        for _ in range(80):
            mid = (lo + hi) / 2
            if feasible(mid):
                hi = mid
            else:
                lo = mid
        lower = lo

        lo, hi = center[i], min(total, caps[i])
        for _ in range(80):
            mid = (lo + hi) / 2
            if feasible(mid):
                lo = mid
            else:
                hi = mid
        brackets.append((lower, hi))
    return brackets


def run():
    n, p, omega, grade = 16, 11763130845074473217, 11760921391497905837, 243
    m = n // 2
    cy = fmpq_poly([1] + [0] * (n - 1) + [1])
    # Setup only: produce a rational envelope with one inflated embedding.
    control = fmpq_poly([243, 0, 0, -11, 0, -11, 0, 0, 0, 0, 0, 11, 0, 11])
    values = [Fraction(1, 1 << 12)] * m
    values[-1] += 1 << 40
    w = control + rational_profile(values, 110)
    assert all(a > 0 for a in embeds(w - control, n))
    print(f"controlled input trace slack={w[0] - grade}")
    # Decoder inputs: W, p, omega, grade. No use of the original h.
    det_ratio = exact_sqrt(cy.resultant(w)) / p
    assert det_ratio > 2**m
    caps = [outward_dyadic(value, 100, True) for value in embeds(w, n)]
    brackets = feasible_brackets(caps, Fraction(m * grade), p)
    midpoint = rational_profile([(lo + hi) / 2 for lo, hi in brackets], 100)
    buffer = Fraction(1, 1 << 80)
    width = rational_profile([hi - lo + buffer for lo, hi in brackets], 100)
    midpoint_embeds = embeds(midpoint, n)
    width_embeds = embeds(width, n)
    for (lo, hi), mid, d in zip(brackets, midpoint_embeds, width_embeds):
        assert d > 0
        assert mid - d / 2 < arb(fq(lo)) and mid + d / 2 > arb(fq(hi))
    width_norm = exact_sqrt(cy.resultant(width))
    assert width_norm < p * fmpq(5, 3) ** m
    inverse = mul_matrix(width, cy).inv()
    metric = inverse.transpose() * inverse
    center = vec(midpoint, n)
    lift = nearest_plane(ideal_basis(omega, p, n, real=True), metric, center)
    h = vector_poly(lift)
    error = arb(gram(center - lift, metric)[0, 0]).sqrt()
    assert error <= fmpq(1, 2)
    assert h[0] == grade and evaluate(h, omega, p) == 0
    assert all(a > 0 for a in embeds(w - h, n))
    print(f"determinant ratio of original W/p: {arb(det_ratio).str(10)}")
    print(f"determinant ratio of joint box widths/p: {arb(width_norm / p).str(10)}")
    print(f"max box width: {float(max(hi - lo for lo, hi in brackets)):.8f}")
    print(f"recovered profile: {h.coeffs()}, distance={error.str(10)}")
    assert h == control


if __name__ == "__main__":
    ctx.prec = 256
    run()
