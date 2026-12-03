"""Discriminant packet tries and rational binary-form interpolation.

Uses python-flint. Integer factorization is FLINT's ordinary classical factor()
in this implementation. No claim of classical polynomial-time factoring.
Run without arguments for exhaustive small checks; --coeffs 1,2,... accepts
coefficients constant first. No CLI command enumerates the large-height box.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from math import comb, gcd, inf, prod
from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly


@dataclass(frozen=True)
class Packet:
    prime: int
    reciprocal: bool
    depth: int
    center: int
    multiplicity: int
    weight: int


def valuation(x, p):
    x = abs(int(x))
    if x == 0:
        return inf
    if p == 2:
        return (x & -x).bit_length() - 1
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def mod_poly(ctx, P):
    return ctx([int(a) for a in P.coeffs()])


def build_trie(F, p, disc_valuation):
    """A local polynomial is primitive at p in the current disc coordinates."""
    ctx = fmpz_mod_poly_ctx(p)

    def digits(P):
        return sorted(int(r) for r, _ in mod_poly(ctx, P).roots())

    # Finite root chart is unrestricted. The reciprocal chart gets only
    # digit zero at depth one, avoiding any duplicate projective points.
    reverse = fmpz_poly(F.coeffs()[::-1])
    stack = [(False, 0, 1, 0, F, t) for t in reversed(digits(F))]
    if reverse[0] % p == 0:
        stack.append((True, 0, 1, 0, reverse, 0))
    packets = []
    while stack:
        reciprocal, center, modulus, prior_weight, local, digit = stack.pop()
        child = local(fmpz_poly([digit, p]))
        v = valuation(child.content(), p)
        normalized = child // (p**v)
        multiplicity = mod_poly(ctx, normalized).degree()
        if multiplicity < 2:
            continue
        child_center = center + modulus * digit
        depth = valuation(modulus, p) + 1
        if 2 * depth > disc_valuation:
            raise ArithmeticError("retained packet outside the discriminant bound")
        weight = prior_weight + multiplicity
        packets.append(Packet(p, reciprocal, depth, child_center, multiplicity, weight))
        for t in reversed(digits(normalized)):
            stack.append((reciprocal, child_center, modulus * p, weight, normalized, t))
    return packets


def identity(n):
    return fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])


def impose(B, row, modulus):
    """Exact row lattice {b in rowspan_Z B : dot(b,row)=0 mod modulus}."""
    order = B.nrows()
    residues = [
        sum(int(B[i, j]) * row[j] for j in range(order)) % modulus for i in range(order)
    ]
    index = modulus // gcd(modulus, *residues)
    if index == 1:
        return B
    augmented = fmpz_mat(
        [[r] + [int(i == j) for j in range(order)] for i, r in enumerate(residues)]
        + [[modulus] + [0] * order]
    )
    tri = augmented.hnf()
    change = fmpz_mat(
        [[int(tri[i + 1, j + 1]) for j in range(order)] for i in range(order)]
    )
    if change.det() != index or any(tri[i, 0] for i in range(1, order + 1)):
        raise ArithmeticError("kernel HNF failed")
    return (change * B).hnf()


def constraints(node, k):
    """Coordinates of Q are constant through top power in the finite chart."""
    for j in range(k + 1):
        exponent = node.weight - node.depth * j
        if exponent <= 0:
            break
        modulus = node.prime**exponent
        row = [
            comb(i, j) * pow(node.center, i - j, modulus) % modulus if i >= j else 0
            for i in range(k + 1)
        ]
        if node.reciprocal:
            row.reverse()
        yield row, modulus


def projective_roots(q, k):
    P = fmpz_poly(list(q))
    if P == 0:
        raise ArithmeticError("interpolant must be nonzero")
    result = {(1, 0)} if P.degree() < k else set()
    if P.degree() > 0:
        for f, _ in P.factor()[1]:
            if f.degree() == 1:
                x, y = -int(f[0]), int(f[1])
                if y < 0:
                    x, y = -x, -y
                assert gcd(x, y) == 1
                result.add((x, y))
    return tuple(sorted(result))


def primitive_slopes(height):
    """Canonical signs (y positive) plus (1,0), lazily. O(height^2) trials."""
    if height < 0 or int(height) != height:
        raise ValueError("height must be a nonnegative integer")
    height = int(height)
    if height == 0:
        return
    yield (1, 0)
    for y in range(1, height + 1):
        for x in range(-height, height + 1):
            if gcd(x, y) == 1:
                yield x, y


def evaluate_homogeneous(q, x, y):
    k = len(q) - 1
    return sum(c * x**j * y ** (k - j) for j, c in enumerate(q))


@dataclass(frozen=True)
class Selection:
    degree: int
    discriminant: int
    prime_factorization: tuple
    nodes: tuple
    index: int
    q: tuple
    rational_roots: tuple

    def small_slopes(self, height):
        return primitive_slopes(height)

    def divisor(self, x, y):
        if gcd(x, y) != 1:
            raise ValueError("primitive pair required")
        value = 1
        for v in self.nodes:
            p = v.prime
            if v.reciprocal != (y % p == 0):
                continue
            a, b = (y, x) if v.reciprocal else (x, y)
            if (a - b * v.center) % p**v.depth == 0:
                value *= p**v.multiplicity
        return value

    def pencil_height_bounds(self, n, G):
        """Requires the cyclotomic pencil hypotheses and inequality (4).

        This does not infer n, G, or the pencil hypotheses from general F.
        The first bound caps height exceptions to Q=0, the second caps all
        qualifying heights. Neither computation traverses the height box.
        """
        G = Fraction(G)
        d = self.degree
        if d < 1 or n < d or n % d or G < 1 or int(n) != n:
            raise ValueError("need d>=1 dividing integer n and actual rational G>=1")
        n = int(n)
        k = len(self.q) - 1
        common = 16**d * n**d * G ** (2 * d)
        form_bound = common * sum(abs(z) for z in self.q) ** 4
        form_cut = int(
            fmpz(form_bound.numerator // form_bound.denominator).root(2 * d - 4 * k)
        )
        # A slope visits at most one terminal path at each p. This yields an
        # independent absolute cap for all qualifying slopes, even roots of Q.
        maxima = {}
        for v in self.nodes:
            maxima[v.prime] = max(maxima.get(v.prime, 0), v.weight)
        Dmax = prod(p**w for p, w in maxima.items())
        absolute_bound = common * Dmax**4
        absolute_cut = int(
            fmpz(absolute_bound.numerator // absolute_bound.denominator).root(2 * d)
        )
        return form_cut, absolute_cut

    def pencil_height_cutoff(self, n, G):
        return min(self.pencil_height_bounds(n, G))

    def pencil_candidates(self, n, G):
        form_cut, absolute_cut = self.pencil_height_bounds(n, G)
        bound = min(form_cut, absolute_cut)
        yield from primitive_slopes(bound)
        for pair in self.rational_roots:
            if bound < max(map(abs, pair)) <= absolute_cut:
                yield pair


def packet_form_selector(coefficients):
    """Input a nonzero primitive squarefree integer polynomial, constant first.

    Returns every retained projective disc, its HNF interpolation index, a
    nonzero homogeneous Q of degree floor(deg F/8), and Q's rational roots.
    """
    F = (
        coefficients
        if isinstance(coefficients, fmpz_poly)
        else fmpz_poly(list(coefficients))
    )
    if F == 0 or abs(F.content()) != 1:
        raise ValueError("F must be a nonzero primitive integral polynomial")
    d = F.degree()
    if d and F.gcd(F.derivative()).degree() != 0:
        raise ValueError("F must be squarefree")
    disc = abs(int(F.discriminant())) if d else 1
    factors = tuple((int(p), int(v)) for p, v in fmpz(disc).factor())
    nodes = tuple(v for p, e in factors for v in build_trie(F, p, e))
    if prod(v.prime ** (v.multiplicity**2) for v in nodes) > disc**2:
        raise ArithmeticError("packet discriminant budget exceeded")
    k = d // 8
    B = identity(k + 1)
    for node in nodes:
        for row, mod in constraints(node, k):
            B = impose(B, row, mod)
    index = abs(int(B.det()))
    if index > prod(
        v.prime ** (v.multiplicity * (v.multiplicity + 1) // 2) for v in nodes
    ):
        raise ArithmeticError("interpolation index budget exceeded")
    reduced = B.lll(gram="exact")
    q = tuple(int(reduced[0, i]) for i in range(k + 1))
    norm_squared = sum(c * c for c in q)
    if norm_squared ** (k + 1) > 2 ** (k * (k + 1)) * index**2:
        raise ArithmeticError("LLL length guarantee failed")
    for node in nodes:
        for row, mod in constraints(node, k):
            if sum(a * b for a, b in zip(q, row)) % mod:
                raise ArithmeticError("returned row fails a local constraint")
    return Selection(d, disc, factors, nodes, index, q, projective_roots(q, k))


# Independent fixture oracle. Only these checks know a supplied factorization
# into linear/quadratic pieces. The production selector uses none of it.
def v_fraction(a, p):
    if not a:
        return inf
    return valuation(a.numerator, p) - valuation(a.denominator, p)


def closed_contacts(piece, x, y, p):
    """Root valuations of shifted piece using quadratic sum/product identities."""
    reverse = y % p == 0
    z = Fraction(y, x) if reverse else Fraction(x, y)
    coeff = list(reversed(piece)) if reverse else list(piece)
    while coeff and not coeff[-1]:
        coeff.pop()
    if len(coeff) <= 1:
        return []  # the removed projective infinity cannot enter this disc
    constant = sum(a * z**i for i, a in enumerate(coeff))
    if len(coeff) == 2:
        return [v_fraction(constant / coeff[1], p)]
    if len(coeff) != 3:
        raise AssertionError("independent test uses degree <=2 factors")
    A, B = coeff[2], coeff[1] + 2 * coeff[2] * z
    small = v_fraction(B / A, p)
    total = v_fraction(constant / A, p)
    if total == inf:
        return [inf, small]
    if 2 * small < total:
        return [small, total - small]
    return [Fraction(total, 2)] * 2


def direct_divisor(pieces, x, y, factors):
    value = 1
    for p, _ in factors:
        contacts = sorted(
            (v for f in pieces for v in closed_contacts(f, x, y, p)), reverse=True
        )
        if len(contacts) >= 2:
            assert contacts[1] != inf
            for h in range(1, int(contacts[1] // 1) + 1):
                m = sum(v >= h for v in contacts)
                value *= p**m
    return value


def checks():
    X = fmpz_poly([0, 1])
    # At p=2 the third factor has two conjugate roots with contact 3/2;
    # at p=3 the fourth has a nonsplit residual quadratic after one division.
    # The first two give common depth 2 in the reciprocal 3-adic chart.
    pieces = [9 * X - 1, 18 * X - 1, (X - 2) ** 2 - 8, (X - 1) ** 2 - 18, X - 2, X - 8]
    F = prod(pieces, start=fmpz_poly([1]))
    result = packet_form_selector(F)
    pieces = [list(map(int, f.coeffs())) for f in pieces]
    assert any(v.prime == 3 and v.reciprocal and v.depth == 2 for v in result.nodes)
    assert closed_contacts(pieces[2], 2, 1, 2) == [Fraction(3, 2)] * 2
    assert closed_contacts(pieces[3], 4, 1, 3) == [1, 1]
    count = 0
    for x, y in result.small_slopes(28):
        D = direct_divisor(pieces, x, y, result.prime_factorization)
        assert D == result.divisor(x, y)
        assert evaluate_homogeneous(result.q, x, y) % D == 0
        count += 1
    for coeff in ([1], [-1], [-2, 3], [1, 0, 1], [-1, 0, 1]):
        trivial = packet_form_selector(coeff)
        assert (
            len(trivial.q) == 1 and trivial.q[0] != 0 and trivial.rational_roots == ()
        )
    for coeff in ([0], [2, 4], [1, 2, 1]):
        try:
            packet_form_selector(coeff)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    # Infinite projective root in an actual fitted Q, not just in F's trie.
    # All eight finite roots are distinct. Modulo 2 they share reciprocal 0.
    reciprocal_F = prod([1 - (8 * j) * X for j in range(1, 9)], start=fmpz_poly([1]))
    inf_result = packet_form_selector(reciprocal_F)
    assert (1, 0) in inf_result.rational_roots
    assert projective_roots((2, 4, 0), 2) == ((-1, 2), (1, 0))
    print(
        "direct primitive pairs",
        count,
        "fixture degree",
        result.degree,
        "factorized discriminant",
        result.prime_factorization,
    )
    print(
        "packets",
        len(result.nodes),
        "index",
        result.index,
        "form",
        result.q,
        "projective roots",
        result.rational_roots,
    )
    print("infinity fixture roots", inf_result.rational_roots)
    # This checks exact cutoff arithmetic only; no cyclotomic assumptions
    # are asserted for the two arbitrary reducible test polynomials.
    form_cut, absolute_cut = result.pencil_height_bounds(8, Fraction(5, 4))
    threshold = (
        Fraction(sum(abs(q) for q in result.q) ** 4 * 16**8 * 8**8)
        * Fraction(5, 4) ** 16
    )
    assert form_cut**12 <= threshold < (form_cut + 1) ** 12
    assert result.pencil_height_cutoff(8, Fraction(5, 4)) == min(form_cut, absolute_cut)
    for prime, poly, center in ((2, (X - 2) ** 2 - 8, 0), (3, (X - 1) ** 2 - 18, 1)):
        local = [z for z in packet_form_selector(poly).nodes if z.prime == prime]
        assert [(v.depth, v.center, v.multiplicity) for v in local] == [(1, center, 2)]
    # Genuine cyclotomic pencil a=1,b=1+2*zeta, integral coefficient metric,
    # row-energy cap G=5. Pricing the reported cut does not run its height scan.
    true_pencil = packet_form_selector((X + 1) ** 8 + 2**8)
    form_cut, absolute_cut = true_pencil.pencil_height_bounds(8, 5)
    assert true_pencil.rational_roots == ((-1, 1),) and absolute_cut < form_cut
    print(
        "actual native pencil a=1, b=1+2*zeta, G=5",
        "form",
        true_pencil.q,
        "form cutoff",
        form_cut,
        "absolute packet cap",
        absolute_cut,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--coeffs", help="integer coefficients constant first, separated by commas"
    )
    args = parser.parse_args()
    if args.coeffs is None:
        checks()
    else:
        selection = packet_form_selector([int(c) for c in args.coeffs.split(",")])
        print(
            "degree",
            selection.degree,
            "discriminant factors",
            selection.prime_factorization,
        )
        print("node count", len(selection.nodes), "HNF index", selection.index)
        print(
            "homogeneous form",
            selection.q,
            "projective rational roots",
            selection.rational_roots,
        )
