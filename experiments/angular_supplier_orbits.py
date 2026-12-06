"""Compare an affine supplier orbit trie with direct enumeration in small dyadic rings.

Run with python-flint: python experiments/angular_supplier_orbits.py
The supplier rows are specified additive test panels in the local operator ring.
"""

import json
from collections import deque
from functools import lru_cache
from itertools import product

from flint import fmpz_mat, fmpz_poly


def entries(matrix):
    return [tuple(map(int, row)) for row in matrix.tolist()]


def basis(rows):
    return [row for row in entries(fmpz_mat(rows).hnf()) if any(row)]


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b))


class LocalRing:
    """Coordinates in powers of delta = 1-Z, reduced modulo delta^depth."""

    def __init__(self, degree, depth):
        assert degree >= 4 and degree.bit_count() == 1 and depth >= 1
        self.d = degree
        self.depth = depth
        self.relation = fmpz_poly([1, -1])**degree + 1
        self.widths = self.periods(depth)
        self.one = (1,) + (0,) * (degree - 1)
        self.zero = (0,) * degree
        self.z = self.reduce((1, -1) + (0,) * (degree - 2))
        # Z^{-1} = -Z^{d-1}.
        self.star_delta = 1 + fmpz_poly([1, -1])**(degree - 1)

    def periods(self, depth):
        return tuple(1 << max(0, (depth + self.d - 1 - i) // self.d)
                     for i in range(self.d))

    def ideal(self, depth):
        widths = self.periods(depth)
        return [tuple(w * int(i == j) for j in range(self.d))
                for i, w in enumerate(widths)]

    def reduce(self, word, depth=None):
        widths = self.widths if depth is None else self.periods(depth)
        return tuple(v % w for v, w in zip(word, widths))

    def polynomial(self, poly):
        reduced = poly % self.relation
        return self.reduce(tuple(int(reduced[i]) for i in range(self.d)))

    def add(self, a, b):
        return self.reduce(tuple(x + y for x, y in zip(a, b)))

    @lru_cache(maxsize=16384)
    def multiply(self, a, b):
        return self.polynomial(fmpz_poly(list(a)) * fmpz_poly(list(b)))

    @lru_cache(maxsize=2048)
    def star(self, a):
        return self.polynomial(fmpz_poly(list(a))(self.star_delta))

    def delta_power(self, j):
        return self.polynomial(fmpz_poly([0, 1])**j)


def impose(domain, linear_map, target, target_basis):
    """Intersect z0+M with the inverse image of target+target_basis by row HNF."""
    if domain is None:
        return None
    origin, rows = domain
    d = len(rows)
    image_rows = [linear_map(row) for row in rows]
    matrix = fmpz_mat(image_rows + target_basis)
    hermite, change = matrix.hnf(transform=True)
    width = len(target_basis)
    coeff = (fmpz_mat([difference(target, linear_map(origin))])
             * fmpz_mat(entries(hermite)[:width]).inv())
    if any(x.denominator != 1 for x in coeff.entries()):
        return None
    combination = fmpz_mat([[int(x) for x in coeff.entries()]]) * fmpz_mat(entries(change)[:width])
    translation = fmpz_mat([entries(combination)[0][:d]]) * fmpz_mat(rows)
    translated = tuple(x + y for x, y in zip(origin, entries(translation)[0]))
    domain_kernel = fmpz_mat([row[:d] for row in entries(change)[width:]]) * fmpz_mat(rows)
    return translated, basis(entries(domain_kernel))


def affine_problem(local, full, u, suppliers, tau, coarse, fine):
    """Multiply by delta^u into the longer supplier quotient, preserving fractional depth."""
    d = local.d
    identity = lambda x: x
    factor = full.delta_power(u)
    lift = lambda x: full.multiply(full.reduce(x), factor)
    coarse_relation = lambda x: difference(local.reduce(x), local.multiply(tau, local.star(x)))
    domain = (local.zero, local.ideal(0))
    domain = impose(domain, identity, local.one, local.ideal(1))
    domain = impose(domain, lift, full.zero, basis(suppliers + full.ideal(full.depth)))
    domain = impose(domain, coarse_relation, local.zero, local.ideal(coarse))
    if domain is None:
        return None, None
    origin, rows = domain
    changes = (local.zero, local.ideal(1))
    changes = impose(changes, lambda s: difference(s, local.star(s)),
                     local.zero, local.ideal(fine))
    for multiplier in [origin] + rows:
        changes = impose(changes, lambda s: local.multiply(local.reduce(s),
                                                           local.reduce(multiplier)),
                         local.zero, rows)
    assert changes is not None and local.reduce(changes[0]) == local.zero
    assert len(rows) == len(changes[1]) == d
    return domain, changes[1]


def transversal(local, domain, changes):
    """At a pivot depth the two prefix extensions are equivalent under 1+I."""
    retained = [local.one]
    pivot_units = {}
    for j in range(1, local.depth):
        _, deeper = impose((local.zero, changes), lambda x: x,
                           local.zero, local.ideal(j))
        witness = next((row for row in deeper if any(local.reduce(row, j + 1))), None)
        if witness is not None:
            pivot_units[j] = local.add(local.one, witness)
    checks = 0
    for j in range(1, local.depth):
        children = []
        step = local.delta_power(j)
        for prefix in retained:
            for candidate in (prefix, local.add(prefix, step)):
                checks += 1
                feasible = impose(domain, lambda x: x, candidate, local.ideal(j + 1))
                if feasible is not None:
                    children.append(local.reduce(candidate, j + 1))
                    if j in pivot_units:
                        break
        retained = children
    return retained, pivot_units, checks


def additive_span(local, generators):
    """Independent exhaustive supplier construction."""
    points = {local.zero}
    for generator in generators:
        current = local.zero
        multiples = []
        while not multiples or current != local.zero:
            multiples.append(current)
            current = local.add(current, generator)
        points = {local.add(p, q) for p in points for q in multiples}
    return points


def supplier_rows(full, supplier_powers):
    # Each input list gives one sum of powers of delta in the full quotient.
    generators = []
    for powers in supplier_powers:
        element = full.zero
        for j in powers:
            element = full.add(element, full.delta_power(j))
        generators.append(element)
    return generators


def check(name, degree, full_depth, u, supplier_powers, root_exponent, coarse, fine):
    local = LocalRing(degree, full_depth - u)
    full = LocalRing(degree, full_depth)
    assert 1 <= coarse <= fine <= local.depth
    generators = supplier_rows(full, supplier_powers)
    tau = local.polynomial(fmpz_poly([1, -1])**root_exponent)
    domain, changes = affine_problem(local, full, u, generators, tau, coarse, fine)

    supplier_points = additive_span(full, generators)
    units = [x for x in product(*(range(w) for w in local.widths)) if x[0] % 2]
    allowed = {x for x in units
               if full.multiply(full.reduce(x), full.delta_power(u)) in supplier_points
               and not any(local.reduce(difference(x, local.multiply(tau, local.star(x))), coarse))}
    if not allowed:
        assert domain is None
        return {'case': name, 'domain': 0}
    assert domain is not None
    domain_count = (1 << local.depth) // abs(int(fmpz_mat(domain[1]).det()))
    orbit_size = (1 << local.depth) // abs(int(fmpz_mat(changes).det()))
    assert domain_count == len(allowed)
    brute_group = [e for e in units
                   if not any(local.reduce(difference(e, local.star(e)), fine))
                   and {local.multiply(e, x) for x in allowed} == allowed]
    assert len(brute_group) == orbit_size
    representatives, pivot_units, checks = transversal(local, domain, changes)
    assert len(representatives) * orbit_size == domain_count
    stabilizer = {local.one}
    for unit in pivot_units.values():
        stabilizer |= {local.multiply(e, unit) for e in stabilizer}
    assert stabilizer == set(brute_group)
    covered = set()
    for x in representatives:
        orbit = {local.multiply(e, x) for e in brute_group}
        assert len(orbit) == orbit_size and covered.isdisjoint(orbit)
        assert all(not any(local.reduce(difference(local.multiply(z, local.star(x)),
                                                   local.multiply(x, local.star(z))), fine))
                   for z in orbit)
        covered.update(orbit)
    assert covered == allowed
    return {'case': name, 'domain': domain_count, 'stabilizer': orbit_size,
            'orbits': len(representatives), 'pivot_depths': list(pivot_units),
            'prefix_checks': checks,
            'conjugation_stable_domain': {local.star(z) for z in allowed} == allowed}


def normalized_angular_states(full, angles):
    """Exhaust the reachable (valuation remainder, normalized unit) pairs."""
    delta = fmpz_poly([0, 1])
    z = 1 - delta
    d = full.d
    wrapped = (delta**d) % full.relation
    assert all(int(wrapped[i]) % 2 == 0 for i in range(d))
    carry = full.polynomial(wrapped // 2)
    steps = []
    for angle in angles:
        assert 0 < angle < 2*d
        valuation = angle & -angle
        quotient = (1 - z**angle) % full.relation
        for _ in range(valuation):
            # If w = delta g, then w_0 = -2 g_{d-1} in the delta basis.
            assert int(quotient[0]) % 2 == 0
            last = -int(quotient[0]) // 2
            digits = [int(quotient[i] + full.relation[i] * last) for i in range(1, d)]
            quotient = fmpz_poly(digits + [last])
        assert (quotient * delta**valuation + z**angle - 1) % full.relation == 0
        unit = full.polynomial(quotient)
        assert unit[0] % 2
        steps.append((valuation, unit))
    seen = {(0, full.one)}
    queue = deque(seen)
    while queue:
        u, unit = queue.popleft()
        for weight, factor in steps:
            wrap, remainder = divmod(u + weight, d)
            updated = full.multiply(unit, factor)
            if wrap:
                updated = full.multiply(updated, carry)
            state = (remainder, updated)
            if state not in seen:
                seen.add(state)
                queue.append(state)
    return seen


def check_dual(name, degree, full_depth, u, supplier_powers, angles):
    full = LocalRing(degree, full_depth)
    local = LocalRing(degree, full_depth - u)
    generators = supplier_rows(full, supplier_powers)
    # Congruence modulo delta is automatic on every unit and every multiplier.
    domain, changes = affine_problem(local, full, u, generators, local.one, 1, 1)
    states = normalized_angular_states(full, angles)
    subgroup = {local.reduce(a) for v, a in states if v == 0}
    reached = {local.reduce(a) for v, a in states if v == u}
    supplied = additive_span(full, generators)
    factor = full.delta_power(u)
    elements = list(product(*(range(w) for w in local.widths)))
    units = {x for x in elements if x[0] % 2}
    if domain is None or not reached:
        assert all(full.multiply(factor, full.reduce(local.multiply(g, x))) not in supplied
                   for g in reached for x in units)
        return {'case': name, 'angles': angles, 'remainder': u, 'distinct_inverse_windows': 0,
                'accepted_units': 0}
    representative = min(reached)
    assert reached == {local.multiply(representative, e) for e in subgroup}

    origin, rows = domain
    def in_lattice(word, inverse):
        return all(x.denominator == 1 for x in (fmpz_mat([word]) * inverse).entries())
    row_inverse = fmpz_mat(rows).inv()
    change_inverse = fmpz_mat(changes).inv()
    eligible = {x for x in units if in_lattice(difference(x, origin), row_inverse)}
    stabilizer = {e for e in units if in_lattice(difference(e, local.one), change_inverse)}
    assert stabilizer == {e for e in units
                          if {local.multiply(e, x) for x in eligible} == eligible}
    common = subgroup & stabilizer
    pending = set(reached)
    windows = []
    while pending:
        g = min(pending)
        pending.difference_update(local.multiply(g, e) for e in common)
        windows.append(frozenset(x for x in units if local.multiply(g, x) in eligible))
    distinct = {frozenset(x for x in units if local.multiply(g, x) in eligible)
                for g in reached}
    assert len(windows) == len(subgroup) // len(common) == len(distinct)
    assert set(windows) == distinct

    # Check the original undivided supplier for each possible input. Zero is
    # always in the additive supplier and must be rejected as a nonunit tag.
    exact = set()
    rejected = 0
    full_actions = [full.multiply(factor, a) for v, a in states if v == u]
    for x in elements:
        if any(full.multiply(a, full.reduce(x)) in supplied for a in full_actions):
            if x in units:
                exact.add(x)
            else:
                rejected += 1
    assert exact == set().union(*windows) and rejected > 0
    return {'case': name, 'angles': angles, 'remainder': u, 'supplied_units': len(eligible),
            'angular_states': len(states), 'normalized_actions': len(reached),
            'slice_stabilizer': len(stabilizer), 'intersection': len(common),
            'distinct_inverse_windows': len(windows), 'accepted_units': len(exact),
            'excluded_nonunits_in_supplier': rejected}


def check_high_digit_reduction():
    """Compare grouped high digits with every angular action at the residual precision."""
    full = LocalRing(4, 12)
    remainder = 1
    local = LocalRing(4, full.depth - remainder)
    states = normalized_angular_states(full, [1, 3])
    reached = {local.reduce(a) for v, a in states if v == remainder}
    kernel = {local.reduce(a) for v, a in states if v == 0}
    tag = local.multiply(local.z, local.z)
    tag_step = local.reduce((2, 0, 0, 0))
    high = {e for e in kernel
            if local.multiply(difference(e, local.one), tag_step) == local.zero}
    # A singleton supplier has trivial multiplicative stabilizer. This tests
    # absorption of high angular digits into an additive congruence.
    supplier = local.multiply(min(reached), tag)
    tags = {local.add(tag, local.multiply(tag_step, y))
            for y in product(*(range(w) for w in local.widths))}
    literal = {x for x in tags if any(local.multiply(g, x) == supplier for g in reached)}
    pending = set(reached)
    accepted = set()
    grouped = 0
    while pending:
        g = min(pending)
        pending.difference_update(local.multiply(g, e) for e in high)
        gtag = local.multiply(g, tag)
        affine = {local.add(supplier, local.multiply(gtag, difference(e, local.one)))
                  for e in high}
        accepted.update(x for x in tags if local.multiply(g, x) in affine)
        grouped += 1
    assert accepted == literal
    assert (len(reached), len(high), grouped, len(tags), len(accepted)) == (16, 2, 8, 128, 4)
    return {'raw_windows': len(reached), 'high_unit_subgroup': len(high),
            'grouped_windows': grouped, 'tags': len(tags), 'accepted_tags': len(accepted)}


def replay():
    fixed_supplier = [[1, 2, 3], [2], [4]]
    cases = [
        check('full', 4, 8, 0, [[j] for j in range(4)], 0, 2, 7),
        check('fixed_supplier_depth_one', 4, 8, 1, fixed_supplier, 2, 3, 6),
        check('fixed_supplier_depth_two', 4, 8, 2, fixed_supplier, 0, 3, 6),
        check('empty_root_condition', 4, 8, 1, fixed_supplier, 1, 3, 6),
        check('empty_unit_condition', 4, 8, 0, fixed_supplier, 0, 3, 6),
        check('degree_eight', 8, 10, 2, [[2, 3], [4], [5], [6, 8]], 0, 2, 7),
    ]
    assert [(c['domain'], c.get('stabilizer'), c.get('orbits')) for c in cases] == [
        (128, 16, 8), (8, 4, 2), (8, 2, 4), (0, None, None),
        (0, None, None), (8, 1, 8),
    ]
    assert not cases[1]['conjugation_stable_domain']
    dual = [
        check_dual('full', 4, 8, 0, [[j] for j in range(4)], [1, 2]),
        check_dual('fractional_overlapping_windows', 4, 8, 2, fixed_supplier, [1, 3]),
        check_dual('unreachable_remainder', 4, 8, 1, fixed_supplier, [2]),
    ]
    assert [(c['distinct_inverse_windows'], c['accepted_units']) for c in dual] == [
        (1, 128), (4, 24), (0, 0),
    ]
    return {'primal': cases, 'dual': dual, 'high_digit_reduction': check_high_digit_reduction()}


if __name__ == '__main__':
    print(json.dumps(replay(), indent=2))
