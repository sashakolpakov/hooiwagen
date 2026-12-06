#!/usr/bin/env python3
"""Signed trellis for (5,z^4-2)(17,z-3)/(17,z-5) in Z[z]/(z^8+1)."""

from fractions import Fraction


ORDER = (0, 4, 2, 6, 1, 5, 3, 7)
PERIOD = 17**2 * 5


def offset_numerator():
    # Modulo 17, h=(X^8+1)/(X-5) vanishes at every root other than 5.
    # (X-3)h has two factors in (17,z-3), and is a unit at (17,z-5).
    # Its image divided by 17 generates the quotient of order 17.
    h = [pow(5, 7-i, 17) for i in range(8)]
    times_x = [-h[-1], *h[:-1]]
    return tuple(a - 3*b for a, b in zip(times_x, h))


def nearest_lifts(residue, twice_target, svp):
    lower = residue + PERIOD * ((twice_target-2*residue) // (2*PERIOD))
    best = min((lower, lower + PERIOD), key=lambda v: abs(2*v - twice_target))
    if svp and best == 0:
        return (0, -PERIOD, PERIOD)
    return (best,)


def decode(target_numerators, *, svp):
    """The target is given over 34 and output coefficients over 17."""
    assert len(target_numerators) == 8
    assert not svp or not any(target_numerators)
    offset = offset_numerator()
    optimum = None
    for coset in range(17):
        # A prefix holds the mod-17 syndrome, active mod-5 syndrome, and flag.
        layer = {(0, 0, False): (0, ())}
        for step, i in enumerate(ORDER):
            choices = []
            for z in range(17*5):
                residue = 17*z + coset*offset[i]
                for value in nearest_lifts(residue, target_numerators[i], svp):
                    cost = (2*value - target_numerators[i])**2
                    choices.append((z, value, cost))

            next_layer = {}
            weight_17 = pow(3, i, 17)
            weight_5 = 1 if i < 4 else 2
            for (s17, s5, used), (cost, prefix) in layer.items():
                for z, value, extra in choices:
                    u5 = (s5 + weight_5*value) % 5
                    if step % 2 == 1 and u5:
                        continue
                    u17 = (s17 + weight_17*z) % 17
                    state = (u17, u5, svp and (used or value != 0))
                    total = cost + extra
                    if state not in next_layer or total < next_layer[state][0]:
                        next_layer[state] = (total, prefix + (value,))
            layer = next_layer

        cost, prefix = layer[(0, 0, svp)]
        if optimum is None or cost < optimum[0]:
            word = tuple(prefix[ORDER.index(i)] for i in range(8))
            optimum = cost, word, coset
    return optimum


def check_word(word, coset):
    """Check the offset, the signed syndrome, and all four 5-blocks."""
    residual = [y - coset*v for y, v in zip(word, offset_numerator())]
    assert all(u % 17 == 0 for u in residual)
    assert sum((u // 17) * 3**i for i, u in enumerate(residual)) % 17 == 0
    assert all((word[j] + 2*word[j+4]) % 5 == 0 for j in range(4))

    # Independent membership test at 17 for the numerator polynomial.
    # The scaled ideal 17I has valuation 2 at the root 3, 0 at the
    # root 5, and 1 at every other root of X^8+1 modulo 17.
    def evaluate(root):
        return sum(y * root**i for i, y in enumerate(word))

    roots = [r for r in range(17) if (r**8 + 1) % 17 == 0]
    assert len(roots) == 8
    assert all(evaluate(r) % 17 == 0 for r in roots if r != 5)
    lift_3, = (r for r in range(3, 17**2, 17) if (r**8 + 1) % 17**2 == 0)
    assert evaluate(lift_3) % 17**2 == 0


def replay(target, svp, expected):
    score, word, coset = decode(target, svp=svp)
    check_word(word, coset)
    assert not svp or any(word)
    squared = sum((Fraction(y, 17) - Fraction(t, 34))**2
                  for y, t in zip(word, target))
    assert squared == Fraction(score, 34**2) == expected
    print(f"{'SVP' if svp else 'CVP'} squared_distance={squared} "
          f"coset={coset} vector_numerators_over_17={word}")
    return coset


if __name__ == "__main__":
    replay((0,)*8, True, Fraction(115, 17))
    coset = replay((41, -19, 34, 22, -37, 20, -36, 44), False, Fraction(4447, 1156))
    assert coset != 0
