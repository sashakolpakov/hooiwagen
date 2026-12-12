"""An engineered cubic conductor curve. Requires python-flint and SymPy."""

from math import gcd

from flint import fmpq, fmpq_poly, nmod_mat
from isometric_intersection_fold import line_basis
from rational_control_line_cuts import audit, energy, evaluate, wedge
from rotated_subline_lll import ONE, U, interlace, shortest
from sympy import I, Poly, Rational, expand, interpolate, resultant, symbols, symmetrize


def symmetric_coordinates(expression, t, s, pair_sum, pair_product):
    polynomial, remainder, variables = symmetrize(
        expand(expression), [t, s], formal=True
    )
    assert not remainder
    return polynomial.subs({variables[0][0]: pair_sum, variables[1][0]: pair_product})


def field_element(value):
    """Embed Q(i) into F with i=U^2."""
    real, imag = value.expand(complex=True).as_real_imag()
    return fmpq_poly(
        [fmpq(int(real.p), int(real.q)), 0, fmpq(int(imag.p), int(imag.q))]
    )


def native_line(slope, prime, omega, degree):
    polynomial = interlace(slope, ONE)
    denominator = int(polynomial.denom())
    coordinates = [int(denominator * polynomial[j]) for j in range(degree)]
    content = gcd(*coordinates)
    generator = [c // content for c in coordinates]
    word = tuple(shortest(line_basis(generator, prime, omega)))
    assert not evaluate(word, omega, prime) and not any(wedge(generator, word))
    return word


def run():
    n, prime = 8, 257
    omega = next(w for w in range(2, prime) if pow(w, n, prime) == prime - 1)
    # These are nonminimum native records selected on a constructed curve.
    records = []
    for k in range(1, 20):
        word = (16 * prime * k, 16 * prime, -prime * (k**3 + 8), 0, 0, 0, 0, 0)
        assert not evaluate(word, omega, prime)
        records.append(word)

    # Normalize each genuine physical record to its slope u+Y*v.
    controls = [(Rational(w[0], w[1]), Rational(w[2], w[1])) for w in records]
    t, s, pair_sum, pair_product = symbols("t s P Q")
    cubic = interpolate(controls[:4], t).expand()
    assert Poly(cubic, t).degree() == 3 and all(
        cubic.subs(t, u) == v for u, v in controls
    )

    # A split specialization certifies rank over F. The cubic graph equation
    # provides the upper bound 15 at bidegree (3,3).
    modulus, y = 65537, 16
    assert pow(y, 4, modulus) == modulus - 1
    ranks = []
    for degree in (1, 3):
        rows = []
        for u, v in controls:
            j = int(u) % modulus
            k = int(v.p) * pow(int(v.q), -1, modulus) % modulus
            z, conjugate = (j + y * k) % modulus, (j - y * k) % modulus
            rows.append(
                [
                    pow(z, a, modulus) * pow(conjugate, b, modulus) % modulus
                    for a in range(degree + 1)
                    for b in range(degree + 1)
                ]
            )
        ranks.append(nmod_mat(rows, modulus).rank())
    assert ranks == [4, 15]

    # Price each source line for comparison, without running unrestricted SVP.
    source_words = [
        native_line(field_element(u) + U * field_element(v), prime, omega, n)
        for u, v in controls
    ]
    # Full label acquisition for R(t)R(s)=Y. At infinity R has a pole, and
    # zero cannot be a physical value since u=0 and cubic(0) is nonzero.
    assert cubic.subs(t, 0)
    other = cubic.subs(t, s)
    even = symmetric_coordinates(
        t * s + I * cubic * other, t, s, pair_sum, pair_product
    )
    odd = symmetric_coordinates(t * other + s * cubic - 1, t, s, pair_sum, pair_product)
    sum_polynomial = Poly(resultant(even, odd, pair_product), pair_sum, extension=I)
    assert not sum_polynomial.is_zero
    pairs = set()
    for u in sum_polynomial.ground_roots():
        specialized = [
            Poly(eq.subs(pair_sum, u), pair_product, extension=I) for eq in (even, odd)
        ]
        for v in specialized[0].gcd(specialized[1]).ground_roots():
            for x in Poly(t**2 - u * t + v, t, extension=I).ground_roots():
                pairs.add((x, u - x))
    prices = {}
    for x, partner in sorted(pairs, key=str):
        z = field_element(x) + U * field_element(cubic.subs(t, x))
        w = field_element(partner) + U * field_element(cubic.subs(t, partner))
        assert z * w % (U**4 + 1) == U
        prices[x] = native_line(z, prime, omega, n)
    assert prices
    best = min(energy(w) for w in prices.values())
    # The independent unrestricted native search is last; its cap is an output.
    ground = audit(n, prime, omega, best)
    assert all(w in ground for w in prices.values())
    assert best == 5 < min(map(energy, source_words))
    print(
        f"n={n} p={prime} omega={omega} source records and line prices={len(records)}"
    )
    print(
        f"Hermitian tape ranks={ranks} cheapest source line={min(map(energy, source_words))}"
    )
    print(f"recovered curve v={cubic} resultant degree={sum_polynomial.degree()}")
    print(
        f"ordered parameter pairs={sorted(pairs, key=str)} candidate line prices={len(prices)}"
    )
    print(
        f"original child words={list(prices.values())} minimum={best} ground words={len(ground)}"
    )


if __name__ == "__main__":
    run()
