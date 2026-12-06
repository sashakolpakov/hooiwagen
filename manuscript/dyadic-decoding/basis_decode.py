#!/usr/bin/env python3
"""Exact Euclidean lattice decoding from a rational column basis. Requires SymPy."""

from fractions import Fraction
from itertools import product
from math import lcm

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form


def cut_states(basis, inverse, quotient, modulus):
    """Yield the distinct extendable prefix syndromes at each coordinate cut."""
    n = basis.rows
    # The first i columns of the upper triangular HNF span all lattice
    # vectors supported on the prefix. Reversal gives the suffix analogue.
    prefix = hermite_normal_form(basis)
    suffix = hermite_normal_form(basis[::-1, :])[::-1, ::-1]
    for i in range(n+1):
        separated = prefix[:, :i].row_join(suffix[:, i:])
        # Work in lattice-basis coordinates to enumerate Lambda/(past+future).
        coordinates = inverse * separated
        assert all(x.is_Integer for x in coordinates)
        normal = hermite_normal_form(coordinates.applyfunc(int))
        radices = [int(normal[j, j]) for j in range(n)]
        # For upper triangular column HNF the rectangular digit box is a
        # transversal. Map a word B*u to the syndrome of its prefix.
        projection = (quotient[:, :i] * basis[:i, :]).tolist()
        rows = [[int(x) % modulus for x in row] for row in projection]
        states = []
        for digits in product(*(range(r) for r in radices)):
            states.append(tuple(sum(c*u for c, u in zip(row, digits)) % modulus
                                for row in rows))
        yield states


def cycle_labels(generator, modulus, left, right):
    """Group states by coset and find scalar positions along the generator."""
    # Bezout gives weights whose dot product with g equals h modulo d,
    # where h=gcd(d,g_1,...,g_n). Moving by g advances the position by 1.
    h = modulus
    weights = []
    for entry in generator:
        a, b, h = map(int, ZZ.gcdex(h, entry))
        weights = [(a*w) % modulus for w in weights] + [b % modulus]
    period = modulus // h

    def group(states):
        groups = {}
        for state in states:
            phase = sum(w*s for w, s in zip(weights, state)) % modulus
            position = phase // h
            label = tuple((s - position*g) % modulus for s, g in zip(state, generator))
            groups.setdefault(label, []).append((state, position))
        return groups

    return period, group(left), group(right)


def nearest(residue, period, numerator, denominator):
    """One closest integer in residue+period*Z to numerator/denominator."""
    lower = residue + period*((numerator-denominator*residue) // (denominator*period))
    if 2*(numerator-denominator*lower) > denominator*period:
        return lower + period
    return lower


def cycle_envelope(sources, outputs, period, goal, denominator):
    """Yield a minimizing (source, output, integer lift) for each sparse query."""
    # For z=(denominator*b-goal) mod (denominator*period), the transition
    # cost from position a is (z-denominator*(a+u*period))^2 for u=-1,0,1.
    # Subtracting the common z^2 leaves intercept-2*center*z.
    sources = sorted(sources, key=lambda source: source[1])
    if not sources:
        return
    hull = []
    for copy in (-1, 0, 1):
        for state, position, cost in sources:
            center = denominator*(position + copy*period)
            intercept = cost + center**2
            while hull:
                start, last_center, last_intercept, _ = hull[-1]
                crossing = Fraction(intercept-last_intercept, 2*(center-last_center))
                if start is None or crossing > start:
                    break
                hull.pop()
            hull.append((crossing if hull else None, center, intercept, state))

    queries = sorted(((denominator*pos-goal) % (denominator*period), state)
                     for state, pos in outputs)
    active = 0
    for z, new in queries:
        while active+1 < len(hull) and hull[active+1][0] <= z:
            active += 1
        _, center, _, old = hull[active]
        value, remainder = divmod(goal + z - center, denominator)
        assert remainder == 0
        yield old, new, value


def advance(before, after, period, goal, denominator, costs, zero, svp, method):
    following, parents = {}, {}

    def record(old, flag, new, value):
        previous = (old, flag)
        state = (new, svp and (flag or value != 0))
        cost = costs[previous] + (denominator*value-goal)**2
        if state not in following or cost < following[state]:
            following[state] = cost
            parents[state] = previous, value

    for label, outputs in after.items():
        sources = before.get(label, ())
        # Unrestricted prefixes for CVP, already nonzero prefixes for SVP.
        finite = [(old, a, costs[(old, svp)]) for old, a in sources if (old, svp) in costs]
        if method == "envelope":
            for old, new, value in cycle_envelope(finite, outputs, period, goal, denominator):
                record(old, svp, new, value)
        else:
            for old, a, _ in finite:
                for new, b in outputs:
                    record(old, svp, new, nearest(b-a, period, goal, denominator))

        # The unique zero prefix has label zero and cyclic position zero.
        if svp and label == zero:
            for new, b in outputs:
                value = nearest(b, period, 0, denominator)
                if value == 0:
                    record(zero, False, new, 0)
                    value = period
                record(zero, False, new, value)
    return following, parents


def decode(basis, target=None, order=None, *, method="envelope"):
    """Return (witness, squared distance, cut widths). target=None requests SVP.

    Columns of the square rational matrix generate the lattice. The witness
    is returned in the original Euclidean coordinate order. Coefficients of
    the basis and target must be exact rationals. The default sparse cyclic
    envelope takes O(n W) operations up to polynomial bit factors, where
    W=max(widths). Set method="pairwise" for the O(n W^2) reference update.
    Neither method enumerates the ambient quotient or the lift period.
    """
    basis = Matrix(basis)
    n = basis.rows
    if n == 0 or basis.cols != n or any(not x.is_Rational for x in basis):
        raise ValueError("a nonempty square rational column basis is required")
    if not basis.det():
        raise ValueError("the column basis must have full rank")
    if method not in ("envelope", "pairwise"):
        raise ValueError("method must be envelope or pairwise")
    order = tuple(range(n) if order is None else order)
    if sorted(order) != list(range(n)):
        raise ValueError("order must be a permutation of the coordinate indices")
    svp = target is None
    target = Matrix([0]*n if svp else target)
    if len(target) != n or min(target.shape) != 1 or any(not x.is_Rational for x in target):
        raise ValueError("the target must be a rational vector of the lattice dimension")

    scale = lcm(*(int(x.q) for x in basis))
    integral = (scale*basis).extract(order, range(n)).applyfunc(int)
    inverse = integral.inv()
    # x mod Lambda is represented injectively by d*B^-1*x mod d.
    modulus = lcm(*(int(x.q) for x in inverse))
    quotient = modulus * inverse
    denominator = lcm(*(int(x.q) for x in target))
    goal = [int(denominator*scale*target[i]) for i in order]
    cuts = cut_states(integral, inverse, quotient, modulus)
    left = next(cuts)
    zero = (0,)*n
    costs = {(zero, False): 0}
    widths = [len(left)]
    history = []
    for i, right in enumerate(cuts):
        generator = tuple(int(x) % modulus for x in quotient[:, i])
        period, before, after = cycle_labels(generator, modulus, left, right)
        following, parents = advance(before, after, period, goal[i], denominator,
                                     costs, zero, svp, method)
        widths.append(len(right))
        history.append(parents)
        costs, left = following, right

    state = (zero, svp)
    squared = Fraction(costs[state], (denominator*scale)**2)
    word = [None]*n
    for i, parents in zip(reversed(order), reversed(history)):
        state, value = parents[state]
        word[i] = Fraction(value, scale)
    assert state == (zero, False)
    assert all(x.is_Integer for x in basis.inv()*Matrix(word))
    assert squared == sum((a-Fraction(b))**2 for a, b in zip(word, target))
    assert not svp or any(word)
    return tuple(word), squared, tuple(widths)


def examples():
    def compare(basis, goal, order=None):
        fast = decode(basis, goal, order)
        reference = decode(basis, goal, order, method="pairwise")
        assert fast[1:] == reference[1:]
        return fast

    skew = Matrix([[3, 5], [0, 4]]) / 6
    target = (Fraction(-1, 5), Fraction(9, 7))
    for goal in (None, target):
        _, squared, widths = compare(skew, goal, order=(1, 0))
        # Any competitor lies in this coefficient box: the cap is <=1
        # and each row of skew^-1 has l1 norm below 5.
        assert squared <= 1
        center = (0, 0) if goal is None else goal
        center_coords = skew.inv()*Matrix(center)
        assert max(abs(x) for x in center_coords) < 4
        scores = []
        for coordinates in product(range(-9, 10), repeat=2):
            if goal is None and not any(coordinates):
                continue
            point = skew*Matrix(coordinates)
            scores.append(sum((x-y)**2 for x, y in zip(point, center)))
        assert squared == min(scores)
        print(f"skew {'SVP' if goal is None else 'CVP'}: {squared}, widths={widths}")

    huge = 10**100 + 37
    line = Matrix([[huge]]) / 7
    for goal, expected in ((None, Fraction(huge**2, 49)),
                           ((Fraction(huge, 14),), Fraction(huge**2, 196))):
        _, squared, widths = compare(line, goal)
        assert squared == expected and widths == (1, 1)
    print("101-digit coordinate period: SVP and midpoint CVP checked, widths=(1, 1)")

    # Column HNF of 17 I for I=(5,z^4-2)(17,z-3)/(17,z-5) in Z[z]/(z^8+1).
    mixed = Matrix([
        [1445,1190,680,595,646,340,1020,758], [0,85,0,0,0,51,0,19],
        [0,0,85,0,0,0,51,65], [0,0,0,85,0,0,0,13],
        [0,0,0,0,17,0,0,6], [0,0,0,0,0,17,0,8],
        [0,0,0,0,0,0,17,5], [0,0,0,0,0,0,0,1],
    ]) / 17
    target = tuple(Fraction(x, 34) for x in (41,-19,34,22,-37,20,-36,44))
    for goal, expected in ((None, Fraction(115, 17)), (target, Fraction(4447, 1156))):
        _, squared, widths = compare(mixed, goal, (0,4,2,6,1,5,3,7))
        assert squared == expected
        print(f"mixed signed {'SVP' if goal is None else 'CVP'}: {squared}, widths={widths}")


if __name__ == "__main__":
    examples()
