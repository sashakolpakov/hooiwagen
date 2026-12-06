"""Decode supplied odd phase derivatives and a controlled affine panel.

The panel's offset is constructed from a designated word. Its decoder gets
only the offset reading, the two directions, the energy cap and native check.
No enumeration of the parameter ring is used. Requires python-flint.
"""

import argparse
from itertools import product
from math import gcd, isqrt

from flint import fmpz_mat, fmpz_poly


def combine(*terms):
    return tuple(sum(c * v for (c, _), v in zip(terms, values))
                 for values in zip(*(word for _, word in terms)))


def monomial(n, exponent):
    sign, i = divmod(exponent, n)
    return tuple((-1 if sign % 2 else 1) * (j == i) for j in range(n))


def multiply(left, right):
    n = len(left)
    out = [0] * n
    for i, a in enumerate(left):
        if a:
            for j, b in enumerate(right):
                k = i + j
                out[k % n] += (-a if k >= n else a) * b
    return tuple(out)


def automorphism(word, power):
    n = len(word)
    out = [0] * n
    for i, coefficient in enumerate(word):
        sign, j = divmod(power * i, n)
        out[j] += (-1 if sign % 2 else 1) * coefficient
    return tuple(out)


def reduce_mod(word, modulus):
    return tuple(x % modulus for x in word)


def inverse_unit(word, k):
    n = len(word)
    one = monomial(n, 0)
    assert reduce_mod(word, 2) == one
    inv, precision = one, 1
    while precision < k:
        precision = min(k, 2 * precision)
        correction = combine((2, one), (-1, multiply(word, inv)))
        inv = reduce_mod(multiply(inv, correction), 1 << precision)
    assert reduce_mod(multiply(word, inv), 1 << k) == one
    return inv


def exact_half(word):
    if any(c % 2 for c in word):
        raise ValueError("nonintegral half")
    return tuple(c // 2 for c in word)


def poly_pow_mod(poly, exponent, modulus):
    result = fmpz_poly([1])
    while exponent:
        if exponent & 1:
            result = result * poly % modulus
        poly = poly * poly % modulus
        exponent //= 2
    return result


class OddPhase:
    def __init__(self, n, t, k):
        assert n >= 4 and n & (n - 1) == 0 and t > 0 and t % 2 == 0
        self.n, self.t, self.k = n, t, k
        self.one, self.x = monomial(n, 0), monomial(n, 1)
        inverse_x = monomial(n, -1)
        self.A = combine((1, inverse_x), (1, self.x))
        self.R = combine((1, inverse_x), (-1, self.x))
        self.D = combine((1 + t*t, self.one), (t, self.A))
        self.Dprime = combine((1 + t*t, self.one), (-t, self.A))
        self.even_den = multiply(self.D, self.Dprime)
        self.inv_D = inverse_unit(self.D, k)
        self.inv_even_den = inverse_unit(self.even_den, k)
        self.inv_R_twice = tuple(int(i % 2 == 1) for i in range(n))
        self.inv_A_twice = tuple((-1)**(i // 2) if i % 2 else 0 for i in range(n))
        assert multiply(self.inv_R_twice, self.R) == combine((2, self.one))
        assert multiply(self.inv_A_twice, self.A) == combine((2, self.one))

    def split(self, f):
        b = exact_half(multiply(self.inv_R_twice, combine((1, automorphism(f, -1)), (-1, f))))
        a = combine((1, f), (-1, multiply(self.x, b)))
        assert automorphism(a, -1) == a and automorphism(b, -1) == b
        return a, b

    def full_phase(self, f):
        a, b = self.split(f)
        z = multiply(self.R, multiply(combine((1, a), (-self.t, b)), self.inv_D))
        return reduce_mod(z, 1 << self.k)

    def odd_phase(self, f):
        return tuple(c if i % 2 else 0 for i, c in enumerate(self.full_phase(f)))

    def phase_from_U(self, u):
        assert u == automorphism(u, -1) and not any(u[1::2])
        return reduce_mod(multiply(self.R, multiply(u, self.inv_even_den)), 1 << self.k)

    def derivative(self, z, depth):
        for _ in range(depth):
            z = reduce_mod(combine((1, z), (-1, automorphism(z, 5))), 1 << self.k)
        return z

    def inverse_derivative(self, reading, depth):
        d = self.n // 4
        loss = (depth + d - 1) // d
        assert loss < self.k
        assert not any(reading[::2])
        # (1-Y)(1+...+Y^(d-1))=2 in Z[Y]/(Y^d+1).
        variable = fmpz_poly([0, 1])
        ring_mod = variable**d + 1
        geom = fmpz_poly([1] * d)
        numerator = poly_pow_mod(geom, depth, ring_mod)
        divisor = 1 << (depth - loss)
        coeffs = [int(numerator[j]) for j in range(d)]
        assert all(c % divisor == 0 for c in coeffs)
        inverse = fmpz_poly([c // divisor for c in coeffs])
        assert (inverse * poly_pow_mod(1 - variable, depth, ring_mod)) % ring_mod == 1 << loss
        result = combine(*[(int(inverse[j]), automorphism(reading, pow(5, j, 2*self.n)))
                           for j in range(d)])
        if any(v % (1 << loss) for v in result):
            raise ValueError("reading fails derivative divisibility")
        return reduce_mod(tuple(v // (1 << loss) for v in result), 1 << (self.k-loss)), loss

    def U_reading(self, reading, depth):
        z, loss = self.inverse_derivative(reading, depth)
        modulus = 1 << (self.k-loss)
        ru = reduce_mod(multiply(self.even_den, z), modulus)
        twice = reduce_mod(multiply(self.inv_R_twice, ru), modulus)
        return exact_half(twice), modulus // 2

    def digits(self, value):
        digits = []
        for _ in range(4):
            digit = (value + self.t//2) % self.t - self.t//2
            digits.append(digit)
            value = (value - digit) // self.t
        if value:
            raise ValueError("radix overflow")
        return digits

    def decode_U(self, u):
        d0, d1, d2, d3 = map(tuple, zip(*(self.digits(c) for c in u)))
        be = combine((-1, d3))
        ao = exact_half(multiply(self.inv_A_twice, combine((-1, d1), (-1, be))))
        bo = exact_half(multiply(self.inv_A_twice, combine((1, d2), (-1, d0))))
        a, b = combine((1, d0), (1, ao)), combine((1, be), (1, bo))
        if a != automorphism(a, -1) or b != automorphism(b, -1):
            raise ValueError("nonreal radix digit")
        return combine((1, a), (1, multiply(self.x, b)))


def centered(x, modulus):
    return (x + modulus//2) % modulus - modulus//2


def energy(f):
    return sum(c*c for c in f)


def affordable_bounds(chart, budget, modulus):
    # Each b_i is half a signed sum of coefficients of bar(f)-f, hence
    # |b_i| <= ||f||_1. The four packed digits are bounded by 5||f||_1.
    l1 = isqrt(chart.n * budget)
    digit = 5 * l1
    assert 2 * digit < chart.t
    assert 2 * digit * sum(chart.t**i for i in range(4)) < modulus
    return l1


def supplied_reading(chart, f, depths):
    z = chart.odd_phase(f)
    for depth in depths:
        w = chart.derivative(z, depth)
        back, loss = chart.inverse_derivative(w, depth)
        assert back == reduce_mod(z, 1 << (chart.k-loss))
        u, modulus = chart.U_reading(w, depth)
        affordable_bounds(chart, energy(f), modulus)
        u = tuple(centered(c, modulus) for c in u)
        assert chart.phase_from_U(u) == z and chart.decode_U(u) == f
    print("Supplied word energy", energy(f), "depths", depths, "decoded exactly")


def verify_bit_loss(chart, depths):
    for depth in depths:
        if depth == 0:
            continue
        d = chart.n // 4
        loss = (depth + d - 1) // d
        scaled = reduce_mod(combine((1 << loss, chart.R)), 1 << chart.k)
        preimage, _ = chart.inverse_derivative(scaled, depth)
        # Exhibit an odd, skew-conjugate kernel vector with valuation
        # exactly k-loss. Two lifts differing by it have identical readings.
        assert any(v % 2 for v in preimage)
        difference = reduce_mod(combine((1 << (chart.k-loss), preimage)), 1 << chart.k)
        assert any(difference) and not any(chart.derivative(difference, depth))
        skew_check = combine((1, automorphism(difference, -1)), (1, difference))
        assert not any(reduce_mod(skew_check, 1 << chart.k))


def solve_panel(chart, depth, offset, columns, budget, prime, root):
    """Price the panel whose two U-directions are t^3 times real-even basis words."""
    u0, modulus = chart.U_reading(offset, depth)
    max_high = affordable_bounds(chart, budget, modulus)
    stride = chart.t**3
    assert modulus % stride == 0
    basis = (chart.one, combine((1, monomial(chart.n, 2)), (1, monomial(chart.n, -2))))
    pivots = (0, 2)
    for column, vector in zip(columns, basis):
        u, mod = chart.U_reading(column, depth)
        assert mod == modulus and u == reduce_mod(combine((stride, vector)), modulus)
    # Full-precision span membership, including all bits lost in inverse maps.
    modulus_rows = [combine((1 << chart.k, monomial(chart.n, i))) for i in range(chart.n)]
    hnf = fmpz_mat([*columns, *modulus_rows]).hnf()
    inv = fmpz_mat(hnf.tolist()[:chart.n]).inv()
    base = tuple(centered(c, modulus) for c in u0)
    lower = [centered(base[i], stride) for i in pivots]
    found = []
    candidates = 0
    for high in product(range(-max_high, max_high + 1), repeat=len(pivots)):
        # The three lower balanced digits have absolute value < stride/2.
        shifts = [lo + stride*h - base[i] for lo, h, i in zip(lower, high, pivots)]
        u = combine((1, base), *zip(shifts, basis))
        # Center after translation to account for the reflected coefficient
        # of the second pivot and for a possible modulus wrap.
        u = tuple(centered(c, modulus) for c in u)
        candidates += 1
        try:
            f = chart.decode_U(u)
        except ValueError:
            continue
        if not 0 < energy(f) <= budget:
            continue
        if sum(c * pow(root, i, prime) for i, c in enumerate(f)) % prime:
            continue
        reading = chart.derivative(chart.odd_phase(f), depth)
        residue = fmpz_mat([combine((1, reading), (-1, offset))]) * inv
        if all(x.denominator == 1 for x in residue.entries()):
            found.append(f)
    assert len(found) == len(set(found))
    return found, candidates, (modulus // stride)**len(pivots)


def check_small_panel():
    # Compare the complete bounded output list with all possible physical
    # words. At energy three every digit lies in {-1,0,1}.
    n, t, k, depth, prime, root, budget = 8, 64, 45, 9, 17, 3, 3
    chart = OddPhase(n, t, k)
    witness = (1, 1, 0, 0, 1, 0, 0, 0)
    site2 = combine((1, monomial(n, 2)), (1, monomial(n, -2)))
    columns = [chart.derivative(chart.phase_from_U(combine((t**3, b))), depth)
               for b in (chart.one, site2)]
    offset = chart.derivative(chart.odd_phase(witness), depth)
    offset = reduce_mod(combine((1, offset), (37, columns[0]), (-271, columns[1])), 1 << k)
    found, _, _ = solve_panel(chart, depth, offset, columns, budget, prime, root)
    rows = [*columns, *(combine((1 << k, monomial(n, i))) for i in range(n))]
    base = fmpz_mat(rows).hnf().tolist()[:n]
    brute = set()
    for f in product((-1, 0, 1), repeat=n):
        if not 0 < energy(f) <= budget or sum(c * root**i for i, c in enumerate(f)) % prime:
            continue
        w = chart.derivative(chart.odd_phase(f), depth)
        addition = combine((1, w), (-1, offset))
        if fmpz_mat([*rows, addition]).hnf().tolist()[:n] == base:
            brute.add(f)
    assert witness in brute and set(found) == brute
    print("Complete degree-eight cross-check", 3**n, "physical tuples,", len(brute), "matches")


def fixed_panel_periods():
    """Check full derivatives at increasing precision against fixed integral panels."""
    n, d, b, stop = 8, 2, 3, 12
    chart = OddPhase(n, 50, stop + b + 1)
    units = [monomial(n, i) for i in range(n)]
    skew = [combine((1, units[i]), (1, units[n-i])) for i in (1, 2, 3)]
    columns = [combine((3, skew[2])), combine((16, skew[1]))]
    offsets = [skew[2], combine((1, skew[2]), (8, skew[0]))]
    smith = fmpz_mat(columns).snf()
    assert (int(smith[0, 0]), int(smith[1, 1])) == (1, 48)
    # The first offset is 1/3 of the first column. The second has a
    # nonzero free coordinate 8, incompatible with divisibility by 16.
    cutoff = 4
    words = [f for f in product((-1, 0, 1), repeat=n) if 0 < energy(f) <= 3]
    native = {i for i, f in enumerate(words) if sum(c*3**j for j, c in enumerate(f)) % 17 == 0}
    assert len(words) == 576 and len(native) == 32
    # Append the eight coordinate vectors to the actual input phases. Thus
    # equality of the normalized linear maps is also checked on a basis.
    inputs = [chart.full_phase(f) for f in words] + units
    assert any(any(z[::2]) and any(z[1::2]) for z in inputs[:len(words)])
    readings = inputs
    history = {0: [], 1: []}
    for depth in range(d * stop + d):
        q, remainder = divmod(depth, d)
        bits = b + int(remainder > 0)
        modulus = 1 << (q + bits)
        raw = [reduce_mod(w, modulus) for w in readings]
        assert all(c % (1 << q) == 0 for w in raw for c in w)
        normalized = [tuple(c >> q for c in w) for w in raw]
        hnf = fmpz_mat([*columns, *(combine((modulus, v)) for v in units)]).hnf()
        inv = fmpz_mat(hnf.tolist()[:n]).inv()
        accepted = []
        for offset in offsets:
            matches = set()
            for i, w in enumerate(raw[:len(words)]):
                coeff = fmpz_mat([combine((1, w), (-1, offset))]) * inv
                if all(x.denominator == 1 for x in coeff.entries()):
                    matches.add(i)
            accepted.append(matches)
        if q >= cutoff:
            # On the odd coordinates (1-sigma)^2/2=-sigma has order four.
            # On the even coordinates sigma^2=1, and every surviving
            # component of the normalized qth power is divisible by 2^bits.
            for z, w in zip(inputs, normalized):
                odd = tuple(c if i % 2 else 0 for i, c in enumerate(z))
                predicted = automorphism(chart.derivative(odd, remainder), pow(5, q % 4, 2*n))
                assert w == reduce_mod(combine(((-1)**q, predicted)), 1 << bits)
            expected = {i for i, w in enumerate(normalized[:len(words)]) if w[1] == 0}
            assert accepted == [expected, set()]
        history[remainder].append((normalized, accepted))
        readings = [chart.derivative(w, 1) for w in readings]
    for r, states in history.items():
        assert all(states[q] == states[q+4] for q in range(cutoff, stop-3))
        assert states[cutoff][0] != states[cutoff+2][0]
        assert states[cutoff-1][1] != states[cutoff+3][1]
        good = [len(states[q][1][0] & native) for q in range(cutoff, cutoff+4)]
        old = [len(states[q][1][1]) for q in range(cutoff)]
        print("Fixed panels, remainder", r, "q=4..12, normalized period 4;",
              "positive native hits per period", good, "negative hits before cutoff", old,
              "then zero")


def supplier_log(v, prime, bits):
    """Compute log(h)/8 mod 2^bits, checked by independent repeated squaring."""
    n = len(v)
    one = monomial(n, 0)
    modulus = 1 << (bits + 3)
    num = combine((prime, one), (4, v))
    den = combine((prime, one), (4, automorphism(v, -1)))
    g = reduce_mod(multiply(num, inverse_unit(den, bits+3)), modulus)
    h = reduce_mod(multiply(g, inverse_unit(automorphism(g, n+1), bits+3)), modulus)
    diff = reduce_mod(combine((1, h), (-1, one)), modulus)
    assert all(c % 8 == 0 for c in diff)
    digit = tuple(c // 8 for c in diff)
    power, logarithm = digit, (0,) * n
    for j in range(1, bits + 1):
        # Term (-1)^(j+1) * 2^(3j-3) * digit^j / j.
        v2 = (j & -j).bit_length() - 1
        shift = 3*j - 3 - v2
        if shift < bits:
            factor = (-1)**(j+1) * (1 << shift) * pow(j >> v2, -1, 1 << bits)
            logarithm = reduce_mod(combine((1, logarithm), (factor, power)), 1 << bits)
        power = reduce_mod(multiply(power, digit), 1 << bits)
    high = h
    for _ in range(bits):
        high = reduce_mod(multiply(high, high), 1 << (2*bits+3))
    assert reduce_mod(combine((1, high), (-1, one)), 1 << (2*bits+3)) == combine(
        (1 << (bits+3), logarithm))
    assert reduce_mod(logarithm, 2) == reduce_mod(digit, 2)
    assert not any(logarithm[::2]) and logarithm[1] == logarithm[7] and logarithm[3] == logarithm[5]
    return logarithm


def primitive_supplier(v, prime, bits):
    """Remove the exact global 2-content before reducing the log line."""
    n = len(v)
    a = combine((prime, monomial(n, 0)), (4, v))
    abar = automorphism(a, -1)
    num = multiply(a, automorphism(abar, n+1))
    den = multiply(abar, automorphism(a, n+1))
    diff = combine((1, num), (-1, den))
    if not any(diff):
        return None, None  # h=1 globally
    # The denominator is a 2-adic unit, and log(h) and h-1 have the
    # same coefficientwise valuation for h in 1+8R.
    v2 = min((x & -x).bit_length()-1 for x in diff if x)
    extra = v2 - 3
    assert extra >= 0
    h = supplier_log(v, prime, bits+extra)
    assert all(c % (1 << extra) == 0 for c in h)
    line = tuple(c >> extra for c in h)
    assert any(c % 2 for c in line)
    return line, extra


def packed_odd_word(chart, f):
    a, b = chart.split(f)
    numerator = multiply(chart.Dprime, combine((1, a), (-chart.t, b)))
    u = tuple(c if i % 2 == 0 else 0 for i, c in enumerate(numerator))
    return multiply(chart.R, u)


def coordinate_menu(weights, budget):
    """Exact attainable sums for one integral observable, keeping its least cost."""
    costs = {0: 0}
    transitions = 0
    for weight in weights:
        following = {}
        for key, price in costs.items():
            bound = isqrt(budget - price)
            for digit in range(-bound, bound + 1):
                transitions += 1
                value = key + digit * weight
                new_price = price + digit*digit
                if new_price < following.get(value, budget+1):
                    following[value] = new_price
        costs = following
    return set(costs), transitions


def native_supplier_lines():
    from folded_anchor_windows import native_basis, reduce_rows

    n, prime, root, budget = 8, 337, 191, 6
    H = n * (1 + isqrt(budget - 1))
    t = 1 << (6*H).bit_length()
    height = 2 * (t+1)**3 * H
    b0 = (2*height).bit_length()
    chart = OddPhase(n, t, b0+1)
    systematic = native_basis(n, prime, root)
    pools = (("systematic", systematic), ("ordinary LLL", reduce_rows(systematic, .99)))
    lines = []
    contents = {}
    for name, rows in pools:
        for i, row in enumerate(rows):
            h, extra = primitive_supplier(row, prime, b0+1)
            contents[name, i] = extra
            if h is not None:
                lines.append((name, i, h))
    assert len(lines) == 16  # None of these source elements is identically one.
    # V=J*U has two independent odd skew coordinates. Build the two scalar
    # menus separately, before seeing any output or enumerating native words.
    weights = [packed_odd_word(chart, monomial(n, j)) for j in range(n)]
    sites = (1, 3)
    scalar_tables = [coordinate_menu([w[i] for w in weights], budget) for i in sites]
    menus = [table for table, _ in scalar_tables]
    axes = [combine((1, monomial(n, i)), (1, monomial(n, n-i))) for i in sites]

    def normalized_odd(z, q, r):
        move = automorphism(chart.derivative(z, r), pow(5, q, 2*n))
        return reduce_mod(combine(((-1)**q, move)), 1 << (b0+r))

    def defect(z, h):
        return z[1]*h[3] - z[3]*h[1]

    def native(f):
        return sum(c * pow(root, j, prime) for j, c in enumerate(f)) % prime == 0

    found = {}
    priced = joined = physical = 0
    for name, idx, h in lines:
        for q, r in product(range(4), range(2)):
            modulus = 1 << (b0+r)
            coeffs = [defect(normalized_odd(multiply(chart.inv_even_den, axis), q, r), h)
                      for axis in axes]
            common = gcd(*coeffs, modulus)
            # Multiplying by the denominator inverse is unimodular. W^r on
            # the two odd coordinates has determinant 1 or 2 up to sign.
            assert common <= 1 << r
            modulus //= common
            coeffs = [c // common for c in coeffs]
            solved = next(j for j, c in enumerate(coeffs) if c % 2)
            other = 1 - solved
            slope = -coeffs[other] * pow(coeffs[solved], -1, modulus) % modulus
            assert modulus > 2*height
            hits = set()
            for x in menus[other]:
                priced += 1
                y = centered(slope*x, modulus)
                if y not in menus[solved]:
                    continue
                joined += 1
                v = combine((x, axes[other]), (y, axes[solved]))
                try:
                    f = chart.decode_U(exact_half(multiply(chart.inv_R_twice, v)))
                except ValueError:
                    continue
                if 0 < energy(f) <= budget:
                    assert packed_odd_word(chart, f) == v
                    physical += 1
                    if native(f):
                        hits.add(f)
            found[name, idx, q, r] = hits
    print("Single logarithm lines; native input", (n, prime, root), "cap", budget,
          "radix", t, "b0", b0, "scalar menu sizes", list(map(len, menus)),
          "DP transitions", [steps for _, steps in scalar_tables])
    for name, rows in pools:
        extra = [contents[name, i] for i in range(len(rows))]
        tests = [words for (tag, _, _, _), words in found.items() if tag == name]
        print(name, "least row energy", min(map(energy, rows)), "log/8 extra valuations", extra,
              "period-class tests", len(tests), "nonempty", sum(map(bool, tests)))
    print("Scalar values priced", priced, "also in complementary scalar menu", joined,
          "nonzero affordable decoded words counted by row and class", physical)
    assert joined == 136 and physical == 0 and not any(found.values())
    systematic_lines = {i: h for tag, i, h in lines if tag == "systematic"}
    assert defect(systematic_lines[0], systematic_lines[3]) % 2 == 1
    # Independent physical-ball audit after selection, from the first depth
    # through the entire preperiod and a complete stabilized period.
    native_words = []
    for f in product(range(-isqrt(budget), isqrt(budget)+1), repeat=n):
        if 0 < energy(f) <= budget and native(f):
            native_words.append(f)
    max_blocks = b0 + 4
    deep = OddPhase(n, t, max_blocks + b0 + 1)
    derivatives = [deep.full_phase(f) for f in native_words]
    odd = [chart.odd_phase(f) for f in native_words]
    corrections = [0, 0]
    depth_count = 2*(max_blocks+1)
    for depth in range(depth_count):
        blocks, r = divmod(depth, 2)
        k = blocks + b0 + r
        modulus = 1 << (b0+r)
        normalized = []
        for i, raw in enumerate(derivatives):
            w = reduce_mod(raw, 1 << k)
            assert all(c % (1 << blocks) == 0 for c in w)
            # For T=1+2^k w, log(T) agrees with (T^2-1)/2 mod 2^(2k)
            # because k>=2. Use the actual ring square including even sites.
            tag = combine((1, deep.one), (1 << k, w))
            log_value = exact_half(combine((1, multiply(tag, tag)), (-1, deep.one)))
            log_value = reduce_mod(log_value, 1 << (2*k))
            assert all(c % (1 << (k+blocks)) == 0 for c in log_value)
            y = tuple(c >> (k+blocks) for c in log_value)
            expected_odd = normalized_odd(odd[i], blocks % 4, r)
            assert y[1::2] == expected_odd[1::2]
            if blocks:
                assert y == tuple(c >> blocks for c in w)
            else:
                # At l=0 the Frobenius correction can change only even sites.
                corrections[r] += int(y != w)
            normalized.append(y)
        for name, idx, h in lines:
            # k+l >= v2(log h) throughout this fixture, so the principal
            # log condition is precisely this primitive full-line congruence.
            assert k+blocks >= 3 + contents[name, idx]
            pivot = next(j for j in sites if h[j] % 2)
            inv = pow(h[pivot], -1, modulus)
            exact = {f for f, y in zip(native_words, normalized)
                     if all((y[j] - y[pivot]*inv*h[j]) % modulus == 0 for j in range(n))}
            assert not exact and not found[name, idx, blocks % 4, r]
        derivatives = [deep.derivative(w, 1) for w in derivatives]
    print("Independent physical-box audit", (2*isqrt(budget)+1)**n,
          "tuples; native bounded words", len(native_words), "minimum", min(map(energy, native_words)))
    print("Full multiplicative log check at depths 0 through", depth_count-1,
          "word/row/depth tests", depth_count*len(native_words)*len(lines),
          "even-site corrections for l=0", corrections)
    assert len(native_words) == 16 and all(energy(f) == 6 for f in native_words)


def conjugate_factor_replay():
    """Compare exact multiplicative idempotent tests with finite log modules."""
    from folded_anchor_windows import native_basis

    n, prime, root = 8, 337, 191
    one = monomial(n, 0)
    v = tuple(native_basis(n, prime, root)[0])
    assert sum(c * root**j for j, c in enumerate(v)) % prime == 0
    a = combine((prime, one), (4, v))
    abar = automorphism(a, -1)
    hnum = multiply(a, automorphism(abar, n+1))
    hden = multiply(abar, automorphism(a, n+1))
    epsilon = combine((1, one), (1, monomial(n, 2)), (1, monomial(n, -2)))
    assert multiply(epsilon, automorphism(epsilon, 5)) == combine((-1, one))
    gnum, gden = multiply(epsilon, hnum), hden
    # Therefore all Q-conjugates occur among the four iterates of sigma.
    assert multiply(automorphism(gnum, -1), automorphism(gden, n+1)) == multiply(
        automorphism(gden, -1), automorphism(gnum, n+1))
    # Four times each rational cyclic idempotent, in the sigma power basis.
    projectors = {1: (1, 1, 1, 1), 2: (1, -1, 1, -1), 4: (2, 0, -2, 0)}

    def exact_power(x, exponent):
        result = one
        while exponent:
            if exponent & 1:
                result = multiply(result, x)
            x = multiply(x, x)
            exponent //= 2
        return result

    def active_factors(num, den):
        valuations = {}
        for m, coefficients in projectors.items():
            top, bottom = one, one
            for j, coefficient in enumerate(coefficients):
                if coefficient:
                    power = pow(5, j, 2*n)
                    first, second = (num, den) if coefficient > 0 else (den, num)
                    exponent = 2*n*abs(coefficient)
                    top = multiply(top, exact_power(automorphism(first, power), exponent))
                    bottom = multiply(bottom, exact_power(automorphism(second, power), exponent))
            diff = combine((1, top), (-1, bottom))
            if any(diff):
                # bottom is a dyadic unit. Its division preserves the
                # coefficientwise valuation of top-bottom.
                valuations[m] = min((c & -c).bit_length()-1 for c in diff if c)
        return valuations

    raw_active = active_factors(gnum, gden)
    proj_active = active_factors(multiply(gnum, automorphism(gnum, -1)),
                                 multiply(gden, automorphism(gden, -1)))
    assert set(raw_active) == {2, 4} and set(proj_active) == {2}
    degrees = {1: 1, 2: 1, 4: 2}
    expected_raw = sum(degrees[m] for m in raw_active)
    expected_proj = sum(degrees[m] for m in proj_active)
    print("Exact cyclotomic factors and valuations; raw", raw_active,
          "after 1+bar", proj_active)

    def visible_smith(rows, bits):
        smith = fmpz_mat(rows).snf()
        vals = []
        for j in range(min(smith.nrows(), smith.ncols())):
            a = abs(int(smith[j, j]))
            if a and a % (1 << bits):
                vals.append((a & -a).bit_length()-1)
        return vals

    # Evaluate 1,Y,Y^2,Y^3 on the active factors, in power bases.
    eval_raw = [(1, 1, 0), (-1, 0, 1), (1, -1, 0), (-1, 0, -1)]
    eval_proj = [(row[0],) for row in eval_raw]
    raw_bound = max(visible_smith(eval_raw, 16)) + 1 + max(raw_active.values())
    proj_bound = max(visible_smith(eval_proj, 16)) + 1 + max(proj_active.values())
    print("Predicted upper bounds on largest Smith valuations", raw_bound, proj_bound)
    for bits in (24, 40, 64):
        # log(g^16) = lim_m ((g^16)^(2^m)-1)/2^m.  Since g^16=1
        # mod 4, taking m=bits gives the logarithm to bits of precision.
        modulus = 1 << (2*bits)
        g = reduce_mod(multiply(gnum, inverse_unit(gden, 2*bits)), modulus)
        principal = reduce_mod(exact_power(g, 2*n), modulus)
        assert reduce_mod(principal, 4) == one
        for _ in range(bits):
            principal = reduce_mod(multiply(principal, principal), modulus)
        diff = reduce_mod(combine((1, principal), (-1, one)), modulus)
        assert all(c % (1 << bits) == 0 for c in diff)
        logarithm = tuple(c >> bits for c in diff)
        rows = [reduce_mod(automorphism(logarithm, pow(5, i, 2*n)), 1 << bits)
                for i in range(4)]
        projected = [reduce_mod(combine((1, w), (1, automorphism(w, -1))), 1 << bits)
                     for w in rows]
        # Take the integral kernel of the projected congruences before
        # measuring the coarse image. This checks the actual joint cut.
        equations = fmpz_mat([*projected, *(combine((1 << bits, monomial(n, i)))
                                              for i in range(n))])
        hnf, change = equations.hnf(transform=True)
        assert change * equations == hnf and not any(hnf.tolist()[n+j][i]
                                                       for j in range(4) for i in range(n))
        coarse_bits = bits // 2
        surviving = []
        for rel in change.tolist()[n:]:
            image = combine(*[(int(c), w) for c, w in zip(rel[:4], rows)])
            assert not any(reduce_mod(combine((1, image), (1, automorphism(image, -1))), 1 << bits))
            coarse = reduce_mod(image, 1 << coarse_bits)
            assert not any(coarse[::2])
            surviving.append(coarse)
        raw = visible_smith(rows, bits)
        proj = visible_smith(projected, bits)
        cut = visible_smith(surviving, coarse_bits)
        assert (len(raw), len(proj), len(cut)) == (
            expected_raw, expected_proj, expected_raw-expected_proj)
        assert max(raw) <= raw_bound and max(proj) <= proj_bound
        print("Log precision", bits, "anti-real output precision", coarse_bits,
              "Smith valuations; raw", raw, "projected", proj, "surviving", cut)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-supplier", action="store_true",
                        help="run the independent degree-eight multiplicative supplier search")
    parser.add_argument("--conjugate-factors", action="store_true",
                        help="check global idempotents and the modular anti-real intersection")
    args = parser.parse_args()
    if args.conjugate_factors:
        conjugate_factor_replay()
        return
    if args.native_supplier:
        native_supplier_lines()
        return
    n, k, t, prime, root = 32, 100, 128, 193, 11
    chart = OddPhase(n, t, k)
    assert pow(root, n, prime) == prime - 1
    f = tuple({0: 1, 1: 1, 2: 1, 15: -1}.get(i, 0) for i in range(n))
    assert sum(c * pow(root, i, prime) for i, c in enumerate(f)) % prime == 0
    nonnative = combine((1, f), (2, monomial(n, 15)))
    assert sum(c * pow(root, i, prime) for i, c in enumerate(nonnative)) % prime != 0
    depths = (0, 1, 7, 8, 9, 32, 80, 99)
    supplied_reading(chart, f, depths)
    supplied_reading(chart, nonnative, depths)
    verify_bit_loss(chart, depths)
    depth = depths[-1]
    site2 = combine((1, monomial(n, 2)), (1, monomial(n, -2)))
    columns = [chart.derivative(chart.phase_from_U(combine((t**3, b))), depth)
               for b in (chart.one, site2)]
    # Only fixture construction sees f. The reader gets an offset at an
    # undisclosed point of the panel; it scans two bounded physical digits.
    true = chart.derivative(chart.odd_phase(f), depth)
    offset = reduce_mod(combine((1, true), (2**43 + 17, columns[0]),
                                (2**51 - 39, columns[1])), 1 << k)
    found, checked, distinct = solve_panel(chart, depth, offset, columns, energy(f), prime, root)
    assert f in found and nonnative not in found
    negative_offset = reduce_mod(combine((1, chart.derivative(chart.odd_phase(nonnative), depth)),
                                         (1, columns[0])), 1 << k)
    negative, _, _ = solve_panel(chart, depth, negative_offset, columns, energy(f), prime, root)
    assert not negative
    print("Controlled two-parameter affine panel at depth", depth, "input bits", k,
          "distinct readings at least", distinct, "digit pairs priced", checked,
          "native bounded outputs", len(found), "nonnative control outputs", len(negative))
    check_small_panel()
    fixed_panel_periods()


if __name__ == "__main__":
    main()
