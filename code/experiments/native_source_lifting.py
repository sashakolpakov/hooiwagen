"""Compare nonlinear source lifting with literal native phase powers. Requires python-flint."""

import json
from fractions import Fraction
from itertools import product

from native_angular_filters import (
    AngularChart, add, automorphism, centered, combine, evaluate, invmod, monomial,
    mulmod, multiply, power, reduce_mod, scale, sub, valuation,
)


def affine(offset, rows, parameters):
    return combine((1, offset), *zip(parameters, rows))


def real_powers(n, index, degree):
    base = add(monomial(n, 2 * index), monomial(n, -2 * index))
    return [power(base, j) for j in range(degree)]


def source_log(chart, word, bits, source_scale=2):
    modulus = 1 << bits
    argument = reduce_mod(scale(pow(chart.p, -1, modulus), word), modulus)
    term = monomial(chart.n, 0)
    total = scale(0, term)
    for exponent in range(1, bits + 1):
        term = mulmod(term, argument, modulus)
        twos = (exponent & -exponent).bit_length() - 1
        shift = source_scale * (exponent - 1) - twos
        if shift < bits:
            weight = (1 << shift) * pow(exponent >> twos, -1, modulus)
            total = add(total, scale(weight if exponent % 2 else -weight, term))
    return reduce_mod(scale(chart.q0, chart.skew_cycle(total)), modulus)


def direct_supplier(chart, word, bits, source_scale=2, extra_depth=0):
    """Form h=s*tau(bar s)/(bar s*tau(s)), then its actual normalized power."""
    assert evaluate(word, chart.omega, chart.p) == 0
    depth = max(bits + 1, source_scale + 1) + extra_depth
    modulus = 1 << (depth + bits)
    source = add(scale(chart.p, monomial(chart.n, 0)), scale(1 << source_scale, word))
    bar = automorphism(source, -1)
    numerator = mulmod(source, automorphism(bar, chart.n + 1), modulus)
    denominator = mulmod(bar, automorphism(source, chart.n + 1), modulus)
    unit = mulmod(numerator, invmod(denominator, modulus), modulus)
    raised = power(unit, 1 << (depth - source_scale - 1), modulus)
    delta = sub(raised, monomial(chart.n, 0))
    assert all(coefficient % (1 << depth) == 0 for coefficient in delta)
    increment = tuple(coefficient // (1 << depth) for coefficient in delta)
    assert not any(increment[::2])
    return reduce_mod(scale(chart.q0, chart.cycle(increment)), 1 << bits)


def linear_reading(chart, row, bits):
    modulus = 1 << bits
    return reduce_mod(scale(chart.q0 * pow(chart.p, -1, modulus), chart.skew_cycle(row)), modulus)


def derivative(chart, row, directions, bits, source_scale=2):
    modulus = 1 << bits
    center = add(scale(chart.p, monomial(chart.n, 0)), scale(1 << source_scale, row))
    inverse = invmod(center, modulus)
    return [reduce_mod(scale(chart.q0, chart.skew_cycle(mulmod(v, inverse, modulus))), modulus)
            for v in directions]


def guard(value, phase, modulus):
    return reduce_mod(sub(value, mulmod(phase, automorphism(value, -1), modulus)), modulus)


def hensel_guard(chart, offset, rows, phase, depth):
    columns = [guard(linear_reading(chart, row, 1), phase, 2) for row in rows]
    zero = scale(0, chart.one)
    corrections = {}
    for delta in product(range(2), repeat=len(rows)):
        image = reduce_mod(affine(zero, columns, delta), 2)
        corrections.setdefault(image, []).append(delta)
    survivors = {(0,) * len(rows)}
    for j in range(depth):
        children = set()
        for z in survivors:
            value = source_log(chart, affine(offset, rows, z), j + 1)
            error = guard(value, phase, 2 << j)
            assert all(c % (1 << j) == 0 for c in error)
            rhs = tuple(c >> j for c in error)
            for delta in corrections.get(rhs, []):
                child = tuple(l + (r << j) for l, r in zip(z, delta))
                if j or any(source_log(chart, affine(offset, rows, child), 1)):
                    children.add(child)
        survivors = children
    return survivors


def pencil_fixture(chart):
    n = chart.n
    native = [sub(monomial(n, i), scale(pow(chart.omega, i, chart.p), monomial(n, 0)))
              for i in range(7)]
    offset = add(native[1], native[2])
    rows = [add(native[3], native[2]), add(native[5], native[4])]
    # Every full-precision source in this two-parameter reduced-precision test.
    bits = 5
    D, modulus = 4, 1 << bits
    direct = {}
    for z in product(range(modulus), repeat=2):
        word = affine(offset, rows, z)
        expected = direct_supplier(chart, word, bits)
        assert source_log(chart, word, bits) == expected
        direct[z] = expected
    retained = {}
    nonlinear_changes = {}
    for s in (2, 3):
        small = 1 << s
        base = mulmod(chart.G, invmod(automorphism(chart.G, -1), small), small)
        points = list(product(range(small), repeat=2))
        good_any = set()
        differences = 0
        for angle in range(2 * chart.d):
            phase = mulmod(monomial(chart.d, angle), base, small)
            literal = {z for z in points if any(reduce_mod(direct[z], 2))
                       and not any(guard(direct[z], phase, small))}
            linear = {z for z in points if any(reduce_mod(direct[z], 2))
                      and not any(guard(linear_reading(chart, affine(offset, rows, z), s),
                                        phase, small))}
            assert hensel_guard(chart, offset, rows, phase, s) == literal
            differences += len(linear ^ literal)
            good_any.update(literal)
        retained[s] = good_any
        nonlinear_changes[s] = differences
    assert retained[2] and nonlinear_changes[3]
    for z0 in retained[2]:
        deriv = derivative(chart, affine(offset, rows, z0), rows, bits)
        true_scaled, affine_scaled = set(), set()
        for h in product(range(modulus // D), repeat=2):
            z = tuple(c + D * v for c, v in zip(z0, h))
            shift = scale(D, affine(scale(0, chart.one), deriv, h))
            assert direct[z] == reduce_mod(add(direct[z0], shift), modulus)
            for scalar in range(1, modulus, 2):
                true_scaled.add(reduce_mod(scale(scalar, direct[z]), modulus))
                affine_scaled.add(reduce_mod(add(scale(scalar, direct[z0]), shift), modulus))
        assert true_scaled == affine_scaled
    return dict(direct_sources=len(direct), roots=2 * chart.d,
                coarse_balls={s: len(balls) for s, balls in retained.items()},
                linear_guard_disagreements=nonlinear_changes, affine_panels=len(retained[2]))


def invert_full_scalar(chart, offset, columns, target, bits):
    """Invert a full-rank native source one binary layer at a time."""
    d = chart.d
    zero = scale(0, chart.one)
    binary_columns = [linear_reading(chart, row, 1) for row in columns]
    decoder = {reduce_mod(affine(zero, binary_columns, delta), 2): delta
               for delta in product(range(2), repeat=d)}
    assert len(decoder) == 2**d
    z = (0,) * d
    for j in range(bits):
        current = source_log(chart, affine(offset, columns, z), j + 1)
        error = reduce_mod(sub(target, current), 2 << j)
        assert not any(c % (1 << j) for c in error)
        delta = decoder[tuple(c >> j for c in error)]
        z = tuple(a + (v << j) for a, v in zip(z, delta))
    return z


def full_scalar_fixture(chart):
    n, d = chart.n, chart.d
    direction = sub(monomial(n, 1), scale(chart.omega, monomial(n, 0)))
    offset = sub(monomial(n, 2), scale(chart.omega**2, monomial(n, 0)))
    columns = [multiply(direction, a) for a in real_powers(n, 1, d)]
    small = {direct_supplier(chart, affine(offset, columns, z), 2)
             for z in product(range(4), repeat=d)}
    assert len(small) == 4**d
    # Plant one genuine target, ask for its (unknown) full-scalar parameter.
    word = multiply(monomial(n, 5), direction)
    target = chart.physical_phase(word, 1, 0)
    assert valuation(target, d * chart.k) == 1
    z = invert_full_scalar(chart, offset, columns, target, chart.k)
    source = affine(offset, columns, z)
    assert any(z) and evaluate(source, chart.omega, chart.p) == 0
    assert direct_supplier(chart, source, chart.k) == target
    assert direct_supplier(chart, source, chart.k, extra_depth=2) == target
    assert chart.decode_phase(target) == {word}
    return dict(full_scalar_dimension=d, literal_images_mod_four=len(small),
                target_precision=chart.k, target_energy=sum(v*v for v in word),
                angular_valuation=1, recovered_parameters=list(z))


def smith_fixture(chart):
    # At the signed root -1 the needed guard is 1 modulo eight.
    n, source_scale, coarse, bits = chart.n, 4, 3, 7
    base = sub(monomial(n, 1), scale(chart.omega, monomial(n, 0)))
    row = scale(2, sub(monomial(n, 5), scale(chart.omega**5, monomial(n, 0))))
    offset = sub(base, scale(3, row))
    mod = 1 << bits
    phase = mulmod(scale(-1, chart.G), invmod(automorphism(chart.G, -1), mod), mod)
    slope = guard(linear_reading(chart, row, bits), phase, mod)
    e = min((abs(c) & -abs(c)).bit_length() - 1 for c in slope if c)
    assert e == 1
    pivot = next(i for i, c in enumerate(slope) if c % 4 == 2)
    scale_free_mod = 1 << (coarse - e)
    z = 0
    for _ in range(coarse - e):
        current = affine(offset, [row], [z])
        actual = guard(source_log(chart, current, bits, source_scale), phase, mod)
        divided = (actual[pivot] - slope[pivot]*z) >> e
        z = -divided * pow(slope[pivot] >> e, -1, scale_free_mod) % scale_free_mod
    literal, orbit = set(), set()
    first = direct_supplier(chart, affine(offset, [row], [z]), bits, source_scale)
    col, = derivative(chart, affine(offset, [row], [z]), [row], bits, source_scale)
    for v in range(mod):
        current = affine(offset, [row], [v])
        actual = direct_supplier(chart, current, bits, source_scale)
        if not any(guard(actual, phase, 1 << coarse)):
            literal.add(v % (1 << coarse))
            assert v % scale_free_mod == z
        if v % scale_free_mod == z:
            predicted = reduce_mod(add(first, scale(v-z, col)), mod)
            assert predicted == actual
            orbit.add(actual)
    assert literal and z == 3
    return dict(smith_exponent=e, surviving_coarse_offsets=sorted(literal),
                contracted_residue_mod_four=z, verified_ball_images=len(orbit))


def lower_field_controls(chart):
    n, d = chart.n, chart.d
    cols = real_powers(n, 1, d)
    delta = sub(monomial(n, 1), monomial(n, -1))
    zero = scale(0, delta)
    units = []
    for digits in product(range(2), repeat=d):
        scalar = reduce_mod(affine(zero, cols, digits), 2)
        reading = reduce_mod(chart.cycle(multiply(delta, scalar)), 2)
        order = next((j for j, bit in enumerate(digits) if bit), d)
        assert valuation(reading, d) == order
        if order == 0:
            units.append(scalar)
    reports = {}
    for index in (2, 4):
        e = d // index
        subfield = real_powers(n, index, e)
        totals = [0] * (2*d)
        maxima = []
        for xi in units:
            # xi*(X-omega) is an actual native direction, with odd skew Delta*xi.
            row = multiply(xi, sub(monomial(n, 1), scale(chart.omega, monomial(n, 0))))
            assert evaluate(row, chart.omega, chart.p) == 0
            images = [linear_reading(chart, multiply(row, a), 1) for a in subfield]
            elements = [reduce_mod(affine(scale(0, chart.one), images, z), 2)
                        for z in product(range(2), repeat=e)]
            assert len(set(elements)) == 2**e
            kernel_sizes = [sum(not any(guard(element, monomial(d, ell), 2))
                                for element in elements) for ell in range(2*d)]
            totals = [a + b for a, b in zip(totals, kernel_sizes)]
            maxima.append(max(kernel_sizes))
        bound = 1 + 2*sum(Fraction(1, 2**((index//2-1)*i)) for i in range(1, e+1))
        assert all(Fraction(v, len(units)) <= bound for v in totals)
        assert 2*sum(v <= 4*d*(1+2*e) for v in maxima) >= len(units)
        reports[index] = dict(scalar_dimension=e, unit_directions=len(units),
                              largest_mean_kernel=str(Fraction(max(totals), len(units))),
                              worst_kernel=max(maxima))
    return dict(valuation_classes_tested=2**d, proper_subfields=reports)



def offset_coverage(chart):
    """Exhaust every physical offset and every index-two parameter at k=3."""
    bits = 3
    mod = 1 << bits
    n, d = chart.n, chart.d
    assert n == 16 and d == 4
    full_basis = real_powers(n, 1, d)
    subfield = real_powers(n, 2, d // 2)
    zero = scale(0, monomial(n, 0))
    native = sub(monomial(n, 1), scale(chart.omega, monomial(n, 0)))
    # A dyadic unit in the full real field, chosen before looking at the target.
    direction = multiply(add(full_basis[0], full_basis[1]), native)
    # The residue of the native word enters a small local tag. Its radix is
    # deliberately reduced for exhaustive counting, not for whole-word decoding.
    fixed_word = multiply(monomial(n, 5), native)
    assert evaluate(fixed_word, chart.omega, chart.p) == 0
    G = add(scale(2, chart.one), chart.I)
    y = chart.skew_cycle(multiply(chart.U, fixed_word))
    target = reduce_mod(add(G, scale(2, y)), mod)
    phase = mulmod(target, invmod(automorphism(target, -1), mod), mod)
    base_phase = mulmod(G, invmod(automorphism(G, -1), mod), mod)
    assert reduce_mod(phase, 2) == reduce_mod(base_phase, 2)
    assert valuation(target, bits*d) == 0

    # O^+ has basis 1, Z+Z^-1 in this degree. Form the exact unit orbit, a
    # subset of the loose phase guard, before counting any source incidences.
    real_generator = add(monomial(d, 1), monomial(d, -1))
    real_units = {reduce_mod(add(scale(a, chart.one), scale(b, real_generator)), mod)
                  for a in range(1, mod, 2) for b in range(mod)}
    orbit = {mulmod(target, u, mod) for u in real_units}
    assert len(orbit) == mod**2 // 2

    # Embed a+b*(X^4+X^-4) as (a-2b)+b*Y^2, with Y=X^2+X^-2.
    low_params = []
    for a, b in product(range(mod), repeat=2):
        coords = ((a-2*b) % mod, 0, b, 0)
        actual = reduce_mod(affine(zero, subfield, (a, b)), mod)
        assert actual == reduce_mod(affine(zero, full_basis, coords), mod)
        low_params.append(coords)
    binary_images = [linear_reading(chart, multiply(direction, h), 1) for h in subfield]
    kernel = sum(not any(guard(affine(scale(0, chart.one), binary_images, z), base_phase, 2))
                 for z in product(range(2), repeat=2))
    nullity = kernel.bit_length()-1
    assert kernel == 2**nullity

    # Cache the literal multiplicative computation at each beta+alpha once.
    offsets = list(product(range(mod), repeat=d))
    accepted = set()
    phase_pass = set()
    observed = set()
    for z in offsets:
        row = multiply(direction, affine(zero, full_basis, z))
        reading = direct_supplier(chart, row, bits)
        observed.add(reading)
        if not any(guard(reading, phase, mod)):
            phase_pass.add(z)
        if reading in orbit:
            accepted.add(z)
    assert len(observed) == len(offsets) and len(accepted) == len(orbit)
    hits = 0
    total = 0
    max_count = 0
    max_guard = 0
    for beta in offsets:
        translated = [tuple((v+w) % mod for v, w in zip(beta, alpha))
                      for alpha in low_params]
        count = sum(z in accepted for z in translated)
        guard_count = sum(z in phase_pass for z in translated)
        assert count <= guard_count <= kernel**bits
        hits += int(count != 0)
        total += count
        max_count = max(max_count, count)
        max_guard = max(max_guard, guard_count)
    mean = Fraction(total, len(offsets))
    rate = Fraction(hits, len(offsets))
    bound = Fraction(1, 2*kernel**bits)
    assert mean == Fraction(1, 2) and rate >= bound
    return dict(precision=bits, fixed_native_energy=sum(v*v for v in fixed_word),
                target=list(target), offsets=len(offsets), parameters_per_offset=len(low_params),
                summed_hits=total, exact_mean=str(mean), hit_offsets=hits,
                exact_hit_probability=str(rate), guard_nullity=nullity,
                proved_lower_bound=str(bound), max_orbit_count=max_count,
                max_phase_guard_count=max_guard)



def quotient_real(word):
    """Integral quotient coordinates for O/O^+, including the middle coefficient."""
    d = len(word)
    return tuple(word[j]+word[d-j] for j in range(1, d//2)) + (word[d//2],)


def solve_binary_congruence(columns, rhs, bits):
    """Lift a small linear system exactly; this replay checks all its solutions."""
    candidates = {(0,)*len(columns)}
    zero = tuple(0 for _ in rhs)
    last_bits = list(product(range(2), repeat=len(columns)))
    for j in range(bits):
        next_candidates = set()
        for z in candidates:
            for delta in last_bits:
                candidate = tuple(a+(b << j) for a, b in zip(z, delta))
                error = sub(affine(zero, columns, candidate), rhs)
                if not any(reduce_mod(error, 2 << j)):
                    next_candidates.add(candidate)
        candidates = next_candidates
    return candidates


def exact_top_bit_gate(chart):
    """Check a disjoint index-two supplier cover against literal unit multiplication."""
    D, bits = 4, 5
    modulus = 2*D**2
    top = 2*D
    G = add(scale(2, chart.one), chart.I)
    inverse_G = invmod(G, modulus)
    zero = scale(0, monomial(chart.n, 0))
    direction = sub(monomial(chart.n, 1), scale(chart.omega, monomial(chart.n, 0)))
    full = [multiply(direction, a) for a in real_powers(chart.n, 1, chart.d)]
    proper = [multiply(direction, a) for a in real_powers(chart.n, 2, chart.d//2)]

    beta = invert_full_scalar(chart, zero, full, G, bits)
    center = affine(zero, full, beta)
    assert direct_supplier(chart, center, bits) == G
    jet = derivative(chart, center, proper, bits)
    columns = [reduce_mod(quotient_real(mulmod(col, inverse_G, top)), top) for col in jet]
    all_h = list(product(range(top), repeat=len(proper)))
    quotient_zero = (0,)*(chart.d//2)
    image = {reduce_mod(affine(quotient_zero, columns, h), top) for h in all_h}

    def cokernel_key(vector):
        return min(reduce_mod(add(vector, shift), top) for shift in image)

    # Use Z and I as representatives for the two free quotient coordinates.
    representative = {}
    for coords in product(range(D), repeat=len(quotient_zero)):
        lift = affine(scale(0, chart.one), [monomial(chart.d, 1), chart.I], coords)
        assert quotient_real(lift) == coords
        representative.setdefault(cokernel_key(scale(2, coords)), lift)
    assert len(representative) == 2 and len(image) == 16

    suppliers = {}
    for key, lift in representative.items():
        target = mulmod(G, add(chart.one, scale(2*D, lift)), modulus)
        beta_r = invert_full_scalar(chart, zero, full, target, bits)
        assert reduce_mod(beta_r, top) == reduce_mod(beta, top)
        center_r = affine(zero, full, beta_r)
        assert direct_supplier(chart, center_r, bits) == target
        assert [reduce_mod(z, top) for z in derivative(chart, center_r, proper, bits)] == [
            reduce_mod(z, top) for z in jet]
        supplier = {}
        for h in all_h:
            row = affine(center_r, proper, scale(D, h))
            reading = direct_supplier(chart, row, bits)
            increment = affine(scale(0, chart.one), jet, h)
            assert reading == reduce_mod(add(target, scale(D, increment)), modulus)
            supplier[h] = reading
        suppliers[key] = supplier

    tag_count = {}
    recovered_count = 0
    lost_top_bit = 0
    phase_only = 0
    wrong_key_weak_hits = 0
    native_word = multiply(monomial(chart.n, 5), direction)
    native_y = reduce_mod(chart.skew_cycle(multiply(chart.U, native_word)), D)
    assert evaluate(native_word, chart.omega, chart.p) == 0
    recovered_native = None
    solutions = {}
    for y in product(range(D), repeat=chart.d):
        x = reduce_mod(add(G, scale(2*D, y)), modulus)
        inverse_x = invmod(x, modulus)
        target_coord = quotient_real(mulmod(y, inverse_G, top))
        wanted = cokernel_key(scale(2, target_coord))
        surviving = []
        for key, lift in representative.items():
            rhs = reduce_mod(scale(2, sub(target_coord, quotient_real(lift))), top)
            if rhs not in solutions:
                solutions[rhs] = solve_binary_congruence(columns, rhs, top.bit_length()-1)
            literal = set()
            weak_hit = False
            for h, reading in suppliers[key].items():
                ratio = mulmod(reading, inverse_x, modulus)
                quotient = quotient_real(ratio)
                if not any(reduce_mod(quotient, modulus)):
                    literal.add(h)
                else:
                    if not any(reduce_mod(quotient, D**2)):
                        weak_hit = True
                        lost_top_bit += 1
                    if not any(reduce_mod(sub(ratio, automorphism(ratio, -1)), modulus)):
                        phase_only += 1
            assert literal == solutions[rhs]
            if not literal:
                wrong_key_weak_hits += int(weak_hit)
                continue
            surviving.append(key)
            recovered_count += len(literal)
            h = min(literal)
            reading = suppliers[key][h]
            real_unit = mulmod(reading, inverse_x, modulus)
            assert valuation(real_unit, bits*chart.d) == 0
            assert mulmod(reading, invmod(real_unit, modulus), modulus) == x
            if y == native_y:
                recovered_native = dict(energy=sum(v*v for v in native_word), y=y,
                                        key=key, h=h, real_multiplier=real_unit)
        assert surviving == [wanted]
        tag_count[wanted] = tag_count.get(wanted, 0) + 1

    assert list(sorted(tag_count.values())) == [128, 128] and recovered_native is not None
    assert lost_top_bit and phase_only
    return dict(modulus=modulus, quotient_order=top**len(quotient_zero)//len(image),
                reachable_classes=len(representative), class_sizes=sorted(tag_count.values()),
                tag_supplier_tests=D**chart.d*len(representative)*len(all_h),
                rejected_tag_classes=D**chart.d*(len(representative)-1),
                exact_parameter_hits=recovered_count, lost_top_bit_false_positives=lost_top_bit,
                phase_only_false_positives=phase_only, wrong_key_lower_precision=wrong_key_weak_hits,
                native_example=recovered_native)


def native_word_round_trip(chart):
    """Recover a given physical word from the paired supplier at its full native radix."""
    n, d = chart.n, chart.d
    D, modulus, bits = chart.D, chart.mod, chart.k
    assert modulus == 2*D**2
    direction = sub(monomial(n, 5), scale(pow(chart.omega, 5, chart.p), monomial(n, 0)))
    full = [multiply(direction, a) for a in real_powers(n, 1, d)]
    proper = [multiply(direction, a) for a in real_powers(n, 2, d//2)]
    zero = scale(0, direction)
    beta = invert_full_scalar(chart, zero, full, chart.G, bits)
    center = affine(zero, full, beta)
    assert direct_supplier(chart, center, bits) == chart.G
    inverse_G = invmod(chart.G, modulus)
    columns = [reduce_mod(quotient_real(mulmod(a, inverse_G, modulus)), D)
               for a in derivative(chart, center, proper, bits)]
    assert len(solve_binary_congruence(columns, (0,)*(d//2), 1)) == 1

    word = sub(monomial(n, 1), scale(chart.omega, monomial(n, 0)))
    assert evaluate(word, chart.omega, chart.p) == 0
    y = chart.skew_cycle(multiply(chart.U, word))
    tag = reduce_mod(add(chart.G, scale(2*D, y)), modulus)
    assert chart.physical_phase(scale(2, word), 0, 0) == tag
    # Verify a positive unit period on normalized operators by modular powering.
    c = d * (1 << (bits-1))
    assert chart.transformed(tag, d*c, 0) == tag
    rhs = quotient_real(mulmod(y, inverse_G, modulus))
    solutions = solve_binary_congruence(columns, rhs, D.bit_length()-1)
    assert len(solutions) == 1
    h, = solutions
    source = affine(center, proper, scale(2*D, h))
    b = direct_supplier(chart, source, bits)
    real_unit = mulmod(b, invmod(tag, modulus), modulus)
    assert valuation(real_unit, d*bits) == 0 and not any(
        reduce_mod(quotient_real(real_unit), modulus))

    def decode(reading):
        ratio = mulmod(reading, invmod(automorphism(reading, -1), modulus), modulus)
        ratio = mulmod(ratio, automorphism(chart.G, -1), modulus)
        delta = sub(mulmod(ratio, inverse_G, modulus), chart.one)
        if any(v % (2*D) for v in delta):
            return None
        packed = multiply(scale(chart.T**2+1, monomial(d, -d//2)),
                          tuple(v//(2*D) for v in delta))
        return chart.unpack(tuple(centered(v, D) for v in packed), phase=True)

    recovered = decode(b)
    assert recovered == word
    wrong_h = (h[0]+1, *h[1:])
    wrong_source = affine(center, proper, scale(2*D, wrong_h))
    wrong = direct_supplier(chart, wrong_source, bits)
    wrong_ratio = mulmod(wrong, invmod(tag, modulus), modulus)
    assert any(reduce_mod(quotient_real(wrong_ratio), modulus)) and decode(wrong) != word
    foreign = monomial(n, 0)
    assert evaluate(foreign, chart.omega, chart.p) != 0
    foreign_y = chart.skew_cycle(multiply(chart.U, foreign))
    assert decode(add(chart.G, scale(2*D, foreign_y))) is None
    return dict(precision=bits, radix=D, recovered_parameter=h, recovered_word=recovered,
                squared_length=sum(v*v for v in recovered), wrong_parameter_rejected=True,
                nonnative_control_rejected=True)


if __name__ == '__main__':
    chart = AngularChart(16, 65537, 2, 5)
    print(json.dumps(dict(affine=pencil_fixture(chart), full_scalar=full_scalar_fixture(chart),
                          smith=smith_fixture(chart), offset_coverage=offset_coverage(chart),
                          exact_top_bit_gate=exact_top_bit_gate(chart),
                          native_word_round_trip=native_word_round_trip(chart),
                          proper=lower_field_controls(
                              AngularChart(32, 641, 2, 5))), indent=2))
