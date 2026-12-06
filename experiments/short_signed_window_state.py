"""Exact signed-count preparation on the degree-four native input p=17."""

from fractions import Fraction
from itertools import product
from collections import Counter


def walsh(values):
    result = list(values)
    step = 1
    while step < len(result):
        for start in range(0, len(result), 2 * step):
            for left in range(start, start + step):
                right = left + step
                x, y = result[left], result[right]
                result[left], result[right] = x + y, x - y
        step *= 2
    return result


def gf_multiply(a, b):
    product_value = 0
    while b:
        if b & 1:
            product_value ^= a
        b >>= 1
        a <<= 1
        if a & 64:
            a ^= 0b1000011  # X^6+X+1
    return product_value


def digit_key(site, digit):
    if abs(digit) == 2:
        return site | (int(digit < 0) << 4)
    if abs(digit) == 1:
        return (site << 2) | (int(digit < 0) << 5)
    return 0


def linear_counts(mask, cap, modulus, root):
    layer = {(0, 0): 1}
    transitions = 0
    for site in range(4):
        following = {}
        weight = pow(root, site, modulus)
        for (energy, residue), count in layer.items():
            for digit in range(-2, 3):
                higher = energy + digit * digit
                if higher > cap:
                    continue
                key = (higher, (residue + digit * weight) % modulus)
                sign_bit = (mask & digit_key(site, digit)).bit_count() & 1
                following[key] = following.get(key, 0) + (-1 if sign_bit else 1) * count
                transitions += 1
        layer = following
    return [layer.get((energy, 0), 0) for energy in range(cap + 1)], transitions


def physical_word(key):
    double_site, unit_site = key & 3, (key >> 2) & 3
    if double_site == unit_site:
        return None
    word = [0] * 4
    word[double_site] = -2 if key & 16 else 2
    word[unit_site] = -1 if key & 32 else 1
    return tuple(word)


def positive_pin_prices(cap, modulus, root):
    prices = []
    transitions = 0
    digit_group = (0, 0b101100, 0b010011)
    for required in range(64):
        layer = {(0, 0): 1}
        for site in range(4):
            following = {}
            for (energy, residue), count in layer.items():
                for digit in range(-2, 3):
                    higher = energy + digit * digit
                    if higher > cap:
                        continue
                    # At grade five exactly one digit realizes each group of three bits.
                    local = digit_group[abs(digit)]
                    if required & local & ~digit_key(site, digit):
                        continue
                    index = (higher, (residue + digit * pow(root, site, modulus)) % modulus)
                    following[index] = following.get(index, 0) + count
                    transitions += 1
            layer = following
        prices.append(layer.get((cap, 0), 0))
    return prices, transitions


def signed_from_pins(terms, prices, modulus):
    coefficients = {0: 1}
    for monomial in terms:
        updated = coefficients.copy()
        for pin, coefficient in coefficients.items():
            key = pin | monomial
            updated[key] = (updated.get(key, 0) - 2 * coefficient) % modulus
        coefficients = {key: c for key, c in updated.items() if c}
    return sum(coefficient * prices[pin] for pin, coefficient in coefficients.items()) % modulus


def child_word(key):
    word = [0, 0]
    word[key & 1] = (1 + ((key >> 1) & 1)) * (-1 if key & 4 else 1)
    return word


def factored_source(modulus, root, cap, verified):
    # At grade five, a mixed word has exactly one nonzero digit in each half.
    # Price the pure alternative separately before using that encoding.
    child_root = root * root % modulus
    pure = sum(1 for x, y in product(range(-2, 3), repeat=2)
               if x*x + y*y == cap and (x + child_root*y) % modulus == 0)
    assert pure == 0
    prices = []
    for beta in range(8):
        for mask in range(8):
            reading = {}
            for key in range(8):
                x, y = child_word(key)
                # Independent random coefficients for the three quadratic monomials.
                a, b, c = key & 1, (key >> 1) & 1, key >> 2
                monomials = (a*b) | ((a*c) << 1) | ((b*c) << 2)
                parity = ((beta & monomials).bit_count() + (mask & key).bit_count()) % 2
                index = (x*x + y*y, (x + child_root*y) % modulus)
                reading[index] = reading.get(index, 0) + (1 if parity == 0 else -1)
            prices.append(reading)
    fourth = second = overlap = true_numerator = probes = 0
    for left_phase, right_phase in product(range(8), repeat=2):
        block = []
        for right_mask, left_mask in product(range(8), repeat=2):
            left = prices[8 * left_phase + left_mask]
            right = prices[8 * right_phase + right_mask]
            value = 0
            for (energy, residue), count in right.items():
                value += count * left.get((cap - energy, -root * residue % modulus), 0)
                probes += 1
            block.append(value)
            second += value**2
            fourth += value**4
        overlap += sum(map(abs, block))**2
        amplitudes = walsh([1 if value >= 0 else -1 for value in block])
        for key, amplitude in enumerate(amplitudes):
            x0, x2 = child_word(key & 7)
            x1, x3 = child_word(key >> 3)
            if (x0, x1, x2, x3) in verified:
                true_numerator += amplitude**2
    count = len(verified)
    assert second == 4096 * count and fourth <= 4096 * 9 * count**2
    mass = Fraction(true_numerator, 64**3)
    overlap = Fraction(overlap, count * 64**3)
    assert mass >= overlap >= Fraction(1, 9)
    print(f"even/odd source: 64 child tables, {probes} residue probes, "
          f"fourth moment {Fraction(fourth, 4096)}, overlap squared {overlap}, mass {mass}")


def affine_buckets(bits):
    # Each affine row has bits coefficients and one independent constant bit.
    points = 1 << bits
    all_points = (1 << points) - 1
    rows = []
    for coefficients, constant in product(range(points), range(2)):
        rows.append(sum(1 << x for x in range(points)
                        if (coefficients & x).bit_count() % 2 == constant))
    max_width = bits + 1
    weights = Counter()
    layer = Counter({all_points: 1})
    for width in range(max_width + 1):
        rescaling = len(rows) ** (max_width - width)
        for bucket, multiplicity in layer.items():
            weights[bucket] += multiplicity * rescaling
        if width != max_width:
            following = Counter()
            for bucket, multiplicity in layer.items():
                for row in rows:
                    following[bucket & row] += multiplicity
            layer = following
    assert sum(weights.values()) == (max_width + 1) * len(rows) ** max_width
    return weights


def unsigned_hash_source(modulus, root, cap, verified):
    weights = affine_buckets(3)
    tables = {}
    child_root = root * root % modulus
    for bucket in weights:
        table = {}
        for key in range(8):
            if not (bucket >> key) & 1:
                continue
            x, y = child_word(key)
            grade_label = (x*x + y*y, (x + child_root*y) % modulus)
            parity, aggregate = table.get(grade_label, (0, 0))
            table[grade_label] = (parity ^ 1, aggregate ^ key)
        tables[bucket] = table
    # Compute all trial outputs using only unsigned parity and the three bit marks.
    outputs = {}
    probes = 0
    for left, right in product(weights, repeat=2):
        xor_left = xor_right = 0
        for (grade, label), (right_parity, right_mark) in tables[right].items():
            left_parity, left_mark = tables[left].get((cap-grade, -root*label % modulus), (0, 0))
            if right_parity:
                xor_left ^= left_mark
            if left_parity:
                xor_right ^= right_mark
            probes += 1
        outputs[left, right] = (xor_left, xor_right)
    # Independent comparison on every bucket pair, weighted by the actual hash law.
    truth = set()
    for i, j in product(range(8), repeat=2):
        a, b = child_word(i), child_word(j)
        if (a[0], b[0], a[1], b[1]) in verified:
            truth.add((i, j))
    extendible = {i for i, _ in truth}
    sequential = singleton = recovered = 0
    for (left, right), observed in outputs.items():
        mass = weights[left] * weights[right]
        admitted = {(i, j) for i, j in truth if (left >> i) & 1 and (right >> j) & 1}
        x = y = 0
        for i, j in admitted:
            x ^= i
            y ^= j
        assert observed == (x, y)
        if len(admitted) == 1:
            singleton += mass
            if sum((left >> i) & 1 for i in extendible) == 1:
                sequential += mass
        if observed in admitted:
            recovered += mass
    denominator = sum(weights.values())**2
    assert Fraction(sequential, denominator) >= Fraction(1, 64 * 25)
    probabilities = [Fraction(mass, denominator) for mass in (sequential, singleton, recovered)]
    print(f"unsigned two-child hashes: {len(tables)} child tables, {len(outputs)} distinct "
          f"bucket pairs, {probes} joined-bin probes")
    print("sequential isolation, any singleton, verified output:", *probabilities)


def main():
    modulus, root = 17, 2
    cap = 1 + root * root  # X-root is an input incumbent.
    size = 64
    spectra = []
    total_transitions = 0
    for mask in range(size):
        counts, trials = linear_counts(mask, cap, modulus, root)
        if not mask:
            grade_counts = counts
        spectra.append(counts[cap])
        total_transitions += trials
    assert not any(grade_counts[1:cap]) and grade_counts[cap] > 0
    for a in range(1, size):
        assert len({gf_multiply(a, b) for b in range(size)}) == size
    cubes = [gf_multiply(gf_multiply(x, x), x) for x in range(size)]
    pin_prices, pin_transitions = positive_pin_prices(cap, modulus, root)
    residue_errors = {8: 0, 16: 0, 32: 0}

    # Prepare from the 64 scalar prices, before the independent physical audit.
    physical_numerator = [0] * size
    overlap_numerator = 0
    second = fourth = 0
    zeros = 0
    for beta in range(size):
        signs = [1 - 2 * ((beta & value).bit_count() & 1) for value in cubes]
        pairs = [(1 << i) | (1 << j) for i in range(6) for j in range(i)
                 if signs[(1 << i) | (1 << j)] != signs[1 << i] * signs[1 << j]]
        kernel = walsh(signs)
        signed = []
        for mask in range(size):
            dividend = sum(kernel[t] * spectra[mask ^ t] for t in range(size))
            value, remainder = divmod(dividend, size)
            assert remainder == 0
            singletons = [1 << i for i in range(6)
                          if (signs[1 << i] < 0) != bool(mask & (1 << i))]
            residue = signed_from_pins(pairs + singletons, pin_prices, 32)
            assert residue == value % 32
            for q in residue_errors:
                centered = (residue + q // 2) % q - q // 2
                residue_errors[q] += int(value != 0 and (centered < 0) != (value < 0))
            signed.append(value)
            second += value * value
            fourth += value**4
            zeros += int(value == 0)
        amplitudes = walsh([1 if value >= 0 else -1 for value in signed])
        assert sum(a * a for a in amplitudes) == size * size
        for i, a in enumerate(amplitudes):
            physical_numerator[i] += a * a
        overlap_numerator += sum(map(abs, signed)) ** 2

    # Independent signed cube audit, used only to measure the prepared state.
    verified = {
        word for word in product(range(-2, 3), repeat=4)
        if sum(d * d for d in word) == cap
        and sum(d * root**j for j, d in enumerate(word)) % modulus == 0
    }
    true_keys = [i for i in range(size) if physical_word(i) in verified]
    count = len(verified)
    assert len(true_keys) == count == grade_counts[cap]
    checks = size * size
    assert Fraction(second, checks) == count
    assert Fraction(fourth, checks) == 3 * count**2 - 2 * count
    mass = Fraction(sum(physical_numerator[i] for i in true_keys), size**3)
    overlap = Fraction(overlap_numerator, size**3 * count)
    assert mass >= overlap >= Fraction(count**2, 3 * count**2 - 2 * count)
    # Empty output signs are fixed as +1 in this particular source.
    print(f"positive grade counts {grade_counts[1:]}, signed prices {len(spectra)}, "
          f"DP transitions {total_transitions}")
    print(f"quadratic directions {size}, total frequencies {checks}, zero sums {zeros}, "
          f"second moment {second // checks}, fourth moment {fourth // checks}")
    print(f"signed-uniform overlap squared {overlap}, verified ground mass {mass}")
    print(f"{len(pin_prices)} unsigned pin tables, {pin_transitions} transitions, "
          f"centered sign errors {residue_errors}")
    factored_source(modulus, root, cap, verified)
    unsigned_hash_source(modulus, root, cap, verified)


if __name__ == "__main__":
    main()
