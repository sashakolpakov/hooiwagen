#!/usr/bin/env python3
"""Exact theta coefficients and Arb intervals for two radial observations.

Compare (E8^3)^b and Leech^b, using a common register labelled by squared
length 2j. Width means S=w^2, with vector weight exp(-pi*2j/S).
Theta identities: de Laat–Vallentin, p. 187,
https://ir.cwi.nl/pub/24759/24759D.pdf#page=4
Requires python-flint. Running the script prints certified numerical intervals.
"""
from flint import arb, ctx, fmpz_poly

BLOCKS = (1, 8, 32)
WIDTHS = (2, 4, 6, 8)
TAIL_BITS = 320
ctx.prec = 448


def grade_cap(dimension, width):
    # For each even unimodular lattice the mass beyond j=J is at most
    # exp(-pi*J/S) * Theta(2S)/Theta(S) <= exp(-pi*J/S)*2^(D/2).
    # Poisson gives the last inequality and pi/4 > log(2).
    return (width * (dimension // 2 + TAIL_BITS) + 3) // 4


def base_series(terms):
    e4, e6 = [1] + [0] * (terms - 1), [1] + [0] * (terms - 1)
    for divisor in range(1, terms):
        d4, d6 = 240 * divisor**3, -504 * divisor**5
        for index in range(divisor, terms, divisor):
            e4[index] += d4
            e6[index] += d6
    e8_cubed = fmpz_poly(e4).pow_trunc(3, terms)
    e6_squared = fmpz_poly(e6).pow_trunc(2, terms)
    numerator = e8_cubed - e6_squared
    assert all(coefficient % 1728 == 0 for coefficient in numerator)
    leech = e8_cubed - (numerator // 1728) * 720
    assert list(e8_cubed)[:4] == [1, 720, 179280, 16954560]
    assert list(leech)[:4] == [1, 0, 196560, 16773120]
    return e8_cubed, leech


def probabilities(series, powers):
    weights = [series[j] * power for j, power in enumerate(powers)]
    normalizer = sum(weights)
    return [weight / normalizer for weight in weights]


def two_copy_check(roots_p, roots_q, affinity):
    # Form the normalized positive-amplitude product states explicitly.
    # The ordered grades are kept separate. Measuring only their sum
    # would discard part of the information in two independent grades.
    h2 = sum((a * b - c * d)**2 for a, c in zip(roots_p, roots_q)
             for b, d in zip(roots_p, roots_q)) / 2
    assert h2.overlaps(1 - affinity**2)


def evaluate(series_p, series_q, dimension, width, explicit_product):
    cap = grade_cap(dimension, width)
    ratio = (-2 * arb.pi() / width).exp()
    powers = [ratio**j for j in range(cap + 1)]
    p, q = probabilities(series_p, powers), probabilities(series_q, powers)
    roots_p, roots_q = [v.sqrt() for v in p], [v.sqrt() for v in q]
    affinity = sum(a * b for a, b in zip(roots_p, roots_q))
    h2 = sum((a - b)**2 for a, b in zip(roots_p, roots_q)) / 2
    assert h2.overlaps(1 - affinity)
    if explicit_product:
        two_copy_check(roots_p, roots_q, affinity)

    tail_bound = 2**(dimension // 2) * (-arb.pi() * cap / width).exp()
    assert tail_bound < arb(2)**(-TAIL_BITS)
    # In the full affinity the prefix has multiplier sqrt((1-t1)(1-t2))
    # in [1-eps,1], and the omitted affinity is <= sqrt(t1*t2) <= eps.
    h2 += arb(0, tail_bound.upper())
    assert 0 < h2 < 1
    tv = sum(abs(a - b) for a, b in zip(p, q)) / 2
    tv += arb(0, (2 * tail_bound).upper())
    assert h2 <= tv <= (h2 * (2 - h2)).sqrt()

    # The pure state overlap in the common grade basis is 1-H^2.
    # Angle and iid exponent are stable even when that overlap is near one.
    angle = 2 * (h2 / 2).sqrt().asin()
    iid_scale = -1 / (-h2).log1p()  # copies where affinity falls to exp(-1)
    return tv, h2, angle, iid_scale


def main():
    max_terms = grade_cap(24 * max(BLOCKS), max(WIDTHS)) + 1
    base_p, base_q = base_series(max_terms)
    print("D    S      TV             H^2=1-overlap    angle (rad)    iid 1/e scale")
    for blocks in BLOCKS:
        dimension = 24 * blocks
        terms = grade_cap(dimension, max(WIDTHS)) + 1
        p, q = base_p.pow_trunc(blocks, terms), base_q.pow_trunc(blocks, terms)
        assert p[1] == 720 * blocks and q[1] == 0
        for width in WIDTHS:
            vals = evaluate(p, q, dimension, width, blocks == 1 and width == 2)
            print(f"{dimension:3d} {width:4d}  " +
                  "  ".join(value.str(7) for value in vals))
    print(f"Per-law tail <2^-{TAIL_BITS}; explicit two-copy check passed.")


if __name__ == "__main__":
    main()
