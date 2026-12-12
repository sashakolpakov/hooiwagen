"""Weighted discriminant trie for several rational binary forms.

Requires python-flint and the companion packet_form_selector.py on PYTHONPATH.
All integer discriminant/resultant factors are found by FLINT's classical
factor(). A root of type i has weight n/deg(F_i). No analytic energy promise
is an input to construction. The replay certifies actual integer divisors and
the interpolation bound; a covering theorem for a specified optimization
problem requires its separate hypotheses.
"""

from dataclasses import dataclass
from math import gcd, inf, prod
from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly
from packet_form_selector import (
    constraints,
    evaluate_homogeneous,
    identity,
    impose,
    mod_poly,
    primitive_slopes,
    projective_roots,
    valuation,
)


def ceil_ratio(a, b):
    return (a + b - 1) // b


@dataclass(frozen=True)
class JointNode:
    prime: int
    reciprocal: bool
    depth: int
    center: int
    counts: tuple
    deadlines: tuple
    charge: int
    weight: int  # sum of the charges from the root, for the Hasse conditions


@dataclass(frozen=True)
class JointSelection:
    n: int
    root_weights: tuple
    prime_factorization: tuple
    weighted_discriminant: int
    nodes: tuple
    index: int
    q: tuple
    rational_roots: tuple

    def divisor(self, x, y):
        if gcd(x, y) != 1:
            raise ValueError("primitive pair required")
        result = 1
        for node in self.nodes:
            p = node.prime
            if node.reciprocal != (y % p == 0):
                continue
            a, b = (y, x) if node.reciprocal else (x, y)
            if (a - b * node.center) % p**node.depth == 0:
                result *= p**node.charge
        return result


def poly_data(polynomials, n):
    if n < 1 or int(n) != n or not polynomials:
        raise ValueError("expected n>=1 and at least one polynomial")
    forms = []
    weights = []
    disc = 1
    weighted = 1
    for coeff in polynomials:
        F = coeff if isinstance(coeff, fmpz_poly) else fmpz_poly(list(coeff))
        d = F.degree()
        if d <= 0 or n % d or abs(F.content()) != 1:
            raise ValueError(
                "every F must be primitive with positive degree dividing n"
            )
        D = abs(int(F.discriminant()))
        if D == 0:
            raise ValueError("each F must be squarefree")
        s = n // d
        disc *= D
        weighted *= D ** (s * s)
        for previous, t in zip(forms, weights):
            R = abs(int(F.resultant(previous)))
            if R == 0:
                raise ValueError("the input forms must be pairwise coprime")
            disc *= R**2
            weighted *= R ** (2 * s * t)
        forms.append(F)
        weights.append(s)
    return forms, tuple(weights), disc, weighted


def advance(local, digit, p, ctx):
    if local is None:
        return None, 0
    child = local(fmpz_poly([digit, p]))
    normalized = child // (p ** valuation(child.content(), p))
    count = mod_poly(ctx, normalized).degree()
    return (normalized if count else None), count


def next_digits(local_polys, ctx):
    result = set()
    for poly in local_polys:
        if poly is not None:
            result.update(int(r) for r, _ in mod_poly(ctx, poly).roots())
    return sorted(result)


def local_nodes(forms, weights, p, disc_exp):
    ctx = fmpz_mod_poly_ctx(p)
    # Stack state is the parent chart followed by a prospective child digit.
    initial = (0, 0, 1, (0,) * len(forms), 0)
    stack = [
        (False, *initial, forms, digit) for digit in reversed(next_digits(forms, ctx))
    ]
    reversed_forms = [fmpz_poly(F.coeffs()[::-1]) for F in forms]
    if any(R[0] % p == 0 for R in reversed_forms):
        stack.append((True, *initial, reversed_forms, 0))
    nodes = []
    while stack:
        is_rev, h, center, mod, prior_deadlines, prior_charge, locals_, digit = (
            stack.pop()
        )
        h += 1
        center += digit * mod
        new_mod = mod * p
        children, counts = zip(*(advance(f, digit, p, ctx) for f in locals_))
        # One root can have a residue digit but not reach the next *integral*
        # depth due to ramification; count the normalized polynomial afresh.
        if sum(counts) == 0:
            continue
        deadlines = []
        for i, (m, s) in enumerate(zip(counts, weights)):
            if not m:
                deadlines.append(0)
                continue
            eligible = (
                t
                for j, (other, t) in enumerate(zip(counts, weights))
                if other and t >= s and (i != j or m >= 2)
            )
            heaviest = max(eligible, default=0)
            deadlines.append(max(prior_deadlines[i], ceil_ratio(h * heaviest, s)))
        charge = sum(m * s for m, s, end in zip(counts, weights, deadlines) if end >= h)
        if not charge:
            continue
        if h > ceil_ratio((disc_exp // 2) * max(weights), min(weights)):
            raise ArithmeticError(
                "singleton extension outlived every possible deadline"
            )
        total = prior_charge + charge
        nodes.append(
            JointNode(p, is_rev, h, center, counts, tuple(deadlines), charge, total)
        )
        if sum(counts) >= 2 or max(deadlines) > h:
            for next_digit in reversed(next_digits(children, ctx)):
                stack.append(
                    (
                        is_rev,
                        h,
                        center,
                        new_mod,
                        tuple(deadlines),
                        total,
                        children,
                        next_digit,
                    )
                )
    return nodes


def joint_packet_selector(polynomials, n):
    polynomials = list(polynomials)
    if not isinstance(n, int):
        raise ValueError("n must be a positive integer")
    forms, weights, disc, weighted = poly_data(polynomials, n)
    factors = tuple((int(p), int(e)) for p, e in fmpz(disc).factor())
    nodes = tuple(
        node for p, e in factors for node in local_nodes(forms, weights, p, e)
    )
    # The off-diagonal charges use actual common levels. Each diagonal charge
    # u^2 lasts <=ceil(L v/u) for a witnessing neighbor of weight v>=u.
    if prod(v.prime ** (v.charge**2) for v in nodes) > weighted**2:
        raise ArithmeticError("weighted discriminant budget exceeded")
    k = n // 8
    lattice = identity(k + 1)
    for node in nodes:
        for row, mod in constraints(node, k):
            lattice = impose(lattice, row, mod)
    index = abs(int(lattice.det()))
    if index > prod(v.prime ** (v.charge * (v.charge + 1) // 2) for v in nodes):
        raise ArithmeticError("Hermite index exceeds its local budget")
    reduced = lattice.lll(gram="exact")
    q = tuple(int(reduced[0, i]) for i in range(k + 1))
    if sum(t * t for t in q) ** (k + 1) > 2 ** (k * (k + 1)) * index**2:
        raise ArithmeticError("LLL length exceeds its certificate")
    for node in nodes:
        for row, mod in constraints(node, k):
            if sum(t * v for t, v in zip(row, q)) % mod:
                raise ArithmeticError("interpolant fails a required congruence")
    return JointSelection(
        n, weights, factors, weighted, nodes, index, q, projective_roots(q, k)
    )


def from_roots(types):
    """Only for the independent direct-valuation tests."""
    X = fmpz_poly([0, 1])
    return [
        prod((b * X - a for a, b in roots), start=fmpz_poly([1])) for roots in types
    ]


def direct_prime_cost(types, weights, x, y, p):
    """Use primitive root determinants directly, with no trie or modular polynomials."""
    entries = [
        (valuation(x * b - y * a, p), w)
        for roots, w in zip(types, weights)
        for a, b in roots
    ]
    value = 0
    for i, (contact, w) in enumerate(entries):
        longest = 0
        for j, (other, v) in enumerate(entries):
            if i == j or v < w:
                continue
            shared = min(contact, other)
            assert shared != inf  # distinct rational projective roots
            longest = max(longest, ceil_ratio(shared * v, w))
        value += int(w * min(contact, longest))
    return value


def check_rational_fixture(n, types, witness, p, expected):
    result = joint_packet_selector(from_roots(types), n)
    checked = 0
    for x, y in primitive_slopes(20):
        literal = prod(
            prime ** direct_prime_cost(types, result.root_weights, x, y, prime)
            for prime, _ in result.prime_factorization
        )
        assert literal == result.divisor(x, y)
        assert evaluate_homogeneous(result.q, x, y) % literal == 0
        checked += 1
    x, y = witness
    tail = [
        v
        for v in result.nodes
        if v.prime == p
        and sum(v.counts) == 1
        and v.reciprocal == (y % p == 0)
        and ((y - x * v.center) if v.reciprocal else (x - y * v.center)) % p**v.depth
        == 0
    ]
    assert tail and valuation(result.divisor(x, y), p) == expected
    print(
        "degrees",
        [len(t) for t in types],
        "weights",
        result.root_weights,
        "all canonical pairs tested",
        checked,
        "nodes",
        len(result.nodes),
        "prime",
        p,
        "witness",
        witness,
        "singleton depths",
        (tail[0].depth, tail[-1].depth),
        "literal exponent",
        expected,
        "Q",
        result.q,
    )
    return result


def checks():
    # At p=2 a light degree-8 root and a heavy linear root share two levels.
    # The light root remains charged all the way through depth 16.
    A = [(j, 1) for j in (16, 1, 3, 5, 7, 9, 11, 13)]
    B = [(4, 1)]
    check_rational_fixture(8, [A, B], (16, 1), 2, 16)
    inverse = [[(b, a) for a, b in t] for t in (A, B)]
    check_rational_fixture(8, inverse, (1, 16), 2, 16)
    # Nonintegral weight ratio 6/4 produces ceil(1*6/4)=2 levels,
    # so the light root's contribution doubles from four to eight.
    check_rational_fixture(
        12, [[(0, 1), (1, 1), (3, 1)], [(2, 1), (5, 1)]], (0, 1), 2, 8
    )
    # Irreducible cyclotomic and linear forms. Lift one 17-adic root; the
    # heavy rational root 3 shares precisely the first 17-adic digit.
    X = fmpz_poly([0, 1])
    result = joint_packet_selector([X**8 + 1, X - 3], 8)
    root, mod = 3, 17
    for _ in range(1, 8):
        root += mod * ((-(root**8 + 1) // mod) * pow(8 * root**7, -1, 17) % 17)
        mod *= 17
    assert (root**8 + 1) % mod == 0 and valuation(root - 3, 17) == 1
    assert valuation(result.divisor(root, 1), 17) == 8
    assert evaluate_homogeneous(result.q, root, 1) % result.divisor(root, 1) == 0
    print(
        "irreducible example: root lift",
        root,
        "satisfies shared depth 1; full exponent 8",
    )
    for bad, n in (([X, X], 8), ([(X - 1) ** 2], 8), ([X**3 + 1], 8), ([2 * X + 2], 8)):
        try:
            joint_packet_selector(bad, n)
        except ValueError:
            continue
        raise AssertionError("an invalid input was accepted")


if __name__ == "__main__":
    checks()
