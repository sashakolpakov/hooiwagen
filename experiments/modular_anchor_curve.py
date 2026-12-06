"""Search all bounded scalar multiples on a curve through native lattice words.

The solver splits sets of parameter values by polynomial gcd. Only the tiny
independent fixture checks enumerate field elements. Requires SymPy.
"""

from itertools import permutations, product
from math import comb, isqrt

from sympy import Poly, symbols

from chart_candidate_basis import Ring, candidate_basis
from modular_symmetry_search import root_values


T = symbols("T")


def interpolate(values, prime):
    """Interpolate at 0,...,len(values)-1 over the prime field."""
    result = Poly(0, T, modulus=prime)
    for i, value in enumerate(values):
        if not value:
            continue
        term = Poly(value, T, modulus=prime)
        denominator = 1
        for j in range(len(values)):
            if i != j:
                term *= Poly(T - j, T, modulus=prime)
                denominator = denominator * (i - j) % prime
        result += term.mul_ground(pow(denominator, -1, prime))
    return result


def anchor_curve(anchors, roots, prime):
    """Return coefficient polynomials. A common nonzero scalar is free."""
    if not 0 < len(anchors) < prime:
        raise ValueError("choose fewer anchors than field elements")
    spectra = [root_values(word, roots, prime) for word in anchors]
    if any(row[0] or not any(row) for row in spectra):
        raise ValueError("anchors must be nonzero modulo p and vanish at the first root")
    # A shared scale at root 1 gives the normalized +1 recurrence when
    # that root is nonzero. Other zero positions use a direct affine update.
    normalized = []
    for row in spectra:
        scale = next(value for value in row if value)
        normalized.append([value * pow(scale, -1, prime) % prime for value in row])

    values = [Poly(0, T, modulus=prime)]
    for j in range(len(roots) - 1):
        slopes = []
        offsets = []
        for row in normalized:
            if row[j]:
                slopes.append((row[j + 1] - 1) * pow(row[j], -1, prime) % prime)
                offsets.append(1)
            else:
                slopes.append(0)
                offsets.append(row[j + 1])
        values.append(interpolate(slopes, prime) * values[-1] + interpolate(offsets, prime))

    inv_n = pow(len(roots), -1, prime)
    return [sum((v.mul_ground(inv_n * pow(root, -i, prime)) for v, root in zip(values, roots)),
                Poly(0, T, modulus=prime)) for i in range(len(roots))]


def field_root_factor(polynomial, prime):
    """Product of the distinct linear factors, via T^p-T modulo polynomial."""
    if polynomial.degree() <= 0:
        return polynomial.one
    base = polynomial.gen
    t = Poly(base, base, modulus=prime)
    power = t.rem(polynomial)
    result = polynomial.one
    exponent = prime
    while exponent:
        if exponent % 2:
            result = (result * power).rem(polynomial)
        power = (power * power).rem(polynomial)
        exponent //= 2
    return polynomial.gcd(result - t)


def bounded_words(curve, prime, budget):
    bound = isqrt(budget)
    if 2 * bound >= prime:
        raise ValueError("bounded coefficients must have distinct residues")
    dimension = len(curve)
    found = set()
    for pivot, denominator in enumerate(curve):
        if denominator.is_zero:
            continue
        if denominator.degree() >= prime and field_root_factor(denominator, prime).degree() == prime:
            continue
        for pivot_value in range(-bound, bound + 1):
            if pivot_value == 0:
                continue

            def visit(index, domain, word, energy):
                if index == dimension:
                    found.add(tuple(word))
                    return
                if index < pivot:
                    labels = (0,)
                elif index == pivot:
                    labels = (pivot_value,)
                else:
                    radius = isqrt(budget - energy)
                    labels = range(-radius, radius + 1)
                for label in labels:
                    next_energy = energy + label * label
                    if next_energy > budget:
                        continue
                    equation = curve[index].mul_ground(pivot_value) - denominator.mul_ground(label)
                    child = domain
                    if not equation.is_zero:
                        if domain is None:
                            child = field_root_factor(equation, prime)
                            child = child.exquo(child.gcd(denominator))
                        else:
                            child = domain.gcd(equation)
                        if child.degree() <= 0:
                            continue
                    visit(index + 1, child, word + [label], next_energy)

            visit(0, None, [], 0)
    return found


def centered(value, prime):
    value %= prime
    return value if 2 * value < prime else value - prime


def path_chart(seed, updates, roots, prime):
    """Construct the joint coefficient chart, or return None for an empty regular path.

    Each update supplies a companion, a normalizing root index and depth-one
    or depth-two edges in parent-before-child order. Index zero is the prime check.
    """
    ring = Ring(prime, len(updates) + 1)  # one additional scalar at the output
    variables = [{tuple(int(i == j) for j in range(ring.n)): 1} for i in range(ring.n)]
    initial = root_values(seed, roots, prime)
    if initial[0]:
        raise ValueError("seed violates the prime check")
    one = ring.one
    values = [(ring.scale(one, value), one) for value in initial]
    for t, (companion, base, edges) in zip(variables, updates):
        fixed = root_values(companion, roots, prime)
        if base == 0 or fixed[0] or not fixed[base]:
            raise ValueError("invalid normalization or companion")
        base_num, base_den = values[base]
        if not base_num:
            return None
        new = {0: ({}, one), base: (one, one)}
        depth = {base: 0}
        for parent, child in edges:
            if child in new or parent not in depth or depth[parent] >= 2 or not fixed[parent]:
                raise ValueError("expected a regular rooted tree of depth at most two")
            parent_num, parent_den = values[parent]
            if not parent_num:
                return None
            num, den = values[child]
            difference = ring.add(ring.mul(num, base_den), ring.scale(ring.mul(base_num, den), -1))
            slope_num = ring.mul(difference, parent_den)
            slope_den = ring.mul(ring.mul(den, base_den), parent_num)
            beta = (fixed[child] - fixed[base]) * pow(fixed[parent], -1, prime)
            mixed = ring.add(slope_num, ring.mul(t, ring.add(ring.scale(slope_den, beta),
                                                            ring.scale(slope_num, -1))))
            current_num, current_den = new[parent]
            next_den = ring.mul(slope_den, current_den)
            new[child] = (ring.add(next_den, ring.mul(mixed, current_num)), next_den)
            depth[child] = depth[parent] + 1
        if len(new) != len(roots):
            raise ValueError("tree does not reach every non-anchor evaluation")
        values = [new[j] for j in range(len(roots))]

    # Clear denominators across different roots only at the final transform.
    prefix = [one]
    for _, den in values:
        prefix.append(ring.mul(prefix[-1], den))
    scaled = [None] * len(roots)
    suffix = one
    for j in reversed(range(len(roots))):
        num, den = values[j]
        scaled[j] = ring.mul(num, ring.mul(prefix[j], suffix))
        suffix = ring.mul(den, suffix)
    images = []
    for i in range(len(roots)):
        coefficient = {}
        for root, poly in zip(roots, scaled):
            coefficient = ring.add(coefficient, ring.scale(poly, pow(root, -i, prime)))
        # A free scalar absorbs both 1/n and the common denominator on regular paths.
        images.append((ring.mul(variables[-1], coefficient), one))
    return ring, images


def path_candidates(chart, roots, prime, budget):
    """Keep every bounded regular-path word, permitting extra original words."""
    if chart is None:
        return set()
    ring, images = chart
    alphabet = tuple(range(-isqrt(budget), isqrt(budget) + 1))
    if len(alphabet) > prime:
        raise ValueError("bounded coefficients must have distinct labels")
    degree = max((sum(exponent) for num, _ in images for exponent in num), default=0)
    capacity = comb(ring.n + len(roots) * (len(alphabet) - 1) * degree, ring.n)
    if len(alphabet)**len(roots) <= capacity:
        # On tiny examples every word fits in the proved candidate budget.
        words = product(alphabet, repeat=len(roots))
    else:
        words = (word for _, word in candidate_basis(ring, images, [alphabet] * len(roots)))
    return {word for word in words if 0 < sum(x*x for x in word) <= budget
            and root_values(word, roots, prime)[0] == 0}


def reaches_second_path(first_curve, companion, target, roots, prime):
    """Exact two-step membership via univariate gcd; require a regular intermediate."""
    y = root_values(target, roots, prime)
    h = root_values(companion, roots, prime)
    if y[0] or not y[1] or not all(h[1:-1]):
        return False
    spect = [sum((poly.mul_ground(pow(root, i, prime)) for i, poly in enumerate(first_curve)),
                 Poly(0, T, modulus=prime)) for root in roots]
    left = []
    right = []
    for j in range(1, len(roots) - 1):
        beta = (h[j+1] - h[1]) * pow(h[j], -1, prime) % prime
        left.append(spect[j].mul_ground(y[j+1] - y[1] - beta*y[j]))
        right.append((spect[j+1] - spect[1] - spect[j].mul_ground(beta)).mul_ground(y[j]))
    # left[j](T) = U * right[j](T) for one shared second parameter U.
    guard = Poly(1, T, modulus=prime)
    for poly in spect[1:-1]:
        guard *= poly
    common_constraint = None
    index = next((i for i, poly in enumerate(left) if not poly.is_zero), None)
    if index is not None:
        guard *= right[index]
        for a, b in zip(left, right):
            minor = a * right[index] - b * left[index]
            if not minor.is_zero:
                common_constraint = minor if common_constraint is None else common_constraint.gcd(minor)
    if guard.is_zero:
        return False
    if common_constraint is None:
        return guard.degree() < prime or field_root_factor(guard, prime).degree() < prime
    roots_allowed = field_root_factor(common_constraint, prime)
    return roots_allowed.exquo(roots_allowed.gcd(guard)).degree() > 0


def repeated_replay(roots, native, prime):
    g, h = (-3, 1, 0, 0), (14, 0, 0, 1)
    for ordered in permutations(roots[1:]):
        single = anchor_curve((g, h), (roots[0],) + ordered, prime)
        assert not bounded_words(single, prime, 9)
    first = anchor_curve((g, h), roots, prime)
    second_roots = (roots[0], roots[1], roots[3], roots[2])
    updates = [(h, 1, [(1, 2), (2, 3)]), (h, 1, [(1, 3), (3, 2)])]
    chart = path_chart(g, updates, roots, prime)
    candidates = path_candidates(chart, roots, prime, 10)
    # A greedy bound of ten at the intermediate excludes all successful paths.
    for word in bounded_words(first, prime, 10):
        assert not bounded_words(anchor_curve((word, h), second_roots, prime), prime, 7)
    intermediate = tuple(int(poly.eval(18)) for poly in first)
    best_intermediate = min(sum(centered(scale*x, prime)**2 for x in intermediate)
                            for scale in range(1, prime))
    assert best_intermediate == 219
    second = anchor_curve((intermediate, h), second_roots, prime)
    target = tuple(centered(2 * int(poly.eval(22)), prime) for poly in second)
    assert target == (1, 1, -2, -1)
    from_joint_chart = [sum(c * pow(18, e[0], prime) * pow(22, e[1], prime)
                            for e, c in numerator.items()) % prime for numerator, _ in chart[1]]
    scale = pow(from_joint_chart[0], -1, prime)  # target[0] is one
    assert tuple(centered(scale * x, prime) for x in from_joint_chart) == target
    accepted = {word for word in candidates if reaches_second_path(first, h, word, second_roots, prime)}
    assert target in accepted
    assert candidates <= set(native)
    exhaustive = set()
    successful_middle_energies = []
    for t in range(prime):
        middle = tuple(int(poly.eval(t)) for poly in first)
        if all(root_values(middle, second_roots, prime)[1:-1]):
            next_curve = anchor_curve((middle, h), second_roots, prime)
            final_words = bounded_words(next_curve, prime, 10)
            exhaustive.update(final_words)
            if any(sum(x*x for x in w) == 7 for w in final_words):
                successful_middle_energies.append(
                    min(sum(centered(z*x, prime)**2 for x in middle) for z in range(1, prime)))
    assert accepted == exhaustive
    assert min(successful_middle_energies) == 65
    print(f"PASS, all six single paths miss energy 7, two steps reach {target}, "
          f"cheapest successful intermediate ray={min(successful_middle_energies)}")


def replay():
    n, prime, omega = 4, 41, 3
    roots = tuple(pow(omega, 2*j + 1, prime) for j in range(n))
    anchors = ((-1, 0, 0, -3), (2, -5, 0, 2))
    budget = 10
    curve = anchor_curve(anchors, roots, prime)
    found = bounded_words(curve, prime, budget)

    # Only the independent small-fixture checks enumerate field elements.
    expected = set()
    for t in range(prime):
        evaluated = [int(polynomial.eval(t)) for polynomial in curve]
        for scale in range(1, prime):
            word = tuple(centered(scale * value, prime) for value in evaluated)
            if 0 < sum(x*x for x in word) <= budget:
                expected.add(word)
    assert found == expected
    native = [word for word in product(range(-3, 4), repeat=n)
              if 0 < sum(x*x for x in word) <= budget and root_values(word, roots, prime)[0] == 0]
    native_min = min(sum(x*x for x in word) for word in native)
    span_min = min(sum(centered(i*x + j*y, prime)**2 for x, y in zip(*anchors))
                   for i, j in product(range(prime), repeat=2) if i or j)
    assert found <= set(native)
    assert native_min == min(sum(x*x for x in word) for word in found) == 7
    assert span_min == 10
    assert (-1, -1, 2, 1) in found

    # An extra zero at an intermediate root uses the direct offset branch.
    extra_zero = (roots[0] * roots[2], -(roots[0] + roots[2]), 1, 0)
    extended = (anchors[0], extra_zero, anchors[1])
    longer = anchor_curve(extended, roots, prime)
    for t, word in enumerate(extended):
        scale = next(value for value in root_values(word, roots, prime) if value)
        assert all((scale * int(poly.eval(t)) - val) % prime == 0
                   for poly, val in zip(longer, word))
    assert bounded_words([Poly(0, T, modulus=prime)] * n, prime, budget) == set()
    assert bounded_words([Poly(1, T, modulus=prime), Poly(T**prime - T, T, modulus=prime)],
                         prime, 1) == {(-1, 0), (1, 0)}
    repeated_replay(roots, native, prime)
    print(f"PASS, anchor energies={[sum(x*x for x in word) for word in anchors]}, "
          f"modular span minimum={span_min}, curve and native minimum={native_min}, "
          f"bounded curve words={len(found)}")


if __name__ == "__main__":
    replay()
