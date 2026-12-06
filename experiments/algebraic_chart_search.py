#!/usr/bin/env python3
"""Exact univariate algebraic-closure chart replay, standard library only.

An explicit finite alphabet/table is part of each rational image. Search
branches on output labels and takes polynomial gcds, never scanning F_p
or enumerating parameter roots. Native congruences and integer energy
intervals are compiled with Boolean carries, valid in every characteristic.
This is not an implementation of the multivariate theorem.
"""

from dataclasses import dataclass
from itertools import product
import json


class Fp:
    """Ascending-coefficient polynomials; the input characteristic is prime."""

    def __init__(self, prime):
        if prime < 2:
            raise ValueError("prime characteristic required")
        self.p = prime

    def poly(self, values):
        out = [value % self.p for value in values]
        while out and not out[-1]:
            out.pop()
        return tuple(out)

    def add(self, a, b):
        return self.poly((a[i] if i < len(a) else 0)
                         + (b[i] if i < len(b) else 0)
                         for i in range(max(len(a), len(b))))

    def scale(self, a, scalar):
        return self.poly(value * scalar for value in a)

    def sub(self, a, b):
        return self.add(a, self.scale(b, -1))

    def mul(self, a, b):
        if not a or not b:
            return ()
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return self.poly(out)

    def divmod(self, a, b):
        if not b:
            raise ZeroDivisionError("zero polynomial divisor")
        remainder = list(self.poly(a))
        quotient = [0] * max(0, len(remainder) - len(b) + 1)
        inverse = pow(b[-1], -1, self.p)
        while remainder and len(remainder) >= len(b):
            shift = len(remainder) - len(b)
            coefficient = remainder[-1] * inverse % self.p
            quotient[shift] = coefficient
            for j, value in enumerate(b):
                remainder[j + shift] = (remainder[j + shift]
                                         - coefficient * value) % self.p
            while remainder and not remainder[-1]:
                remainder.pop()
        return self.poly(quotient), tuple(remainder)

    def rem(self, a, modulus):
        return self.divmod(a, modulus)[1]

    def monic(self, a):
        return self.scale(a, pow(a[-1], -1, self.p)) if a else ()

    def gcd(self, a, b):
        a, b = self.poly(a), self.poly(b)
        while b:
            a, b = b, self.rem(a, b)
        return self.monic(a)

    def inverse(self, value, modulus):
        r0, r1 = modulus, self.rem(value, modulus)
        s0, s1 = (), (1,)
        while r1:
            quotient, remainder = self.divmod(r0, r1)
            r0, r1 = r1, remainder
            s0, s1 = s1, self.sub(s0, self.mul(quotient, s1))
        if len(r0) != 1:
            raise ValueError("denominator is not invertible on domain")
        return self.rem(self.scale(s0, pow(r0[0], -1, self.p)), modulus)

    def power(self, value, exponent, modulus):
        if exponent < 0:
            value, exponent = self.inverse(value, modulus), -exponent
        result, value = self.rem((1,), modulus), self.rem(value, modulus)
        while exponent:
            if exponent & 1:
                result = self.rem(self.mul(result, value), modulus)
            value = self.rem(self.mul(value, value), modulus)
            exponent >>= 1
        return result


class Quotient:
    def __init__(self, ring, modulus):
        self.ring, self.modulus = ring, modulus
        self.zero, self.one = (), (1,)

    def constant(self, value):
        return self.ring.poly((value,))

    def add(self, a, b):
        return self.ring.add(a, b)

    def sub(self, a, b):
        return self.ring.sub(a, b)

    def mul(self, a, b):
        return self.ring.rem(self.ring.mul(a, b), self.modulus)

    def negate(self, bit):
        return self.sub(self.one, bit)

    def both(self, a, b):
        return self.mul(a, b)

    def either(self, a, b):
        return self.sub(self.add(a, b), self.mul(a, b))

    def xor(self, a, b):
        return self.sub(self.add(a, b), self.ring.scale(self.mul(a, b), 2))

    def majority(self, a, b, c):
        out = self.add(self.add(self.mul(a, b), self.mul(a, c)), self.mul(b, c))
        return self.sub(out, self.ring.scale(self.mul(self.mul(a, b), c), 2))

    def bits(self, value, width=1):
        if value < 0:
            raise ValueError("nonnegative binary constant required")
        return [self.constant(value >> j & 1)
                for j in range(max(width, value.bit_length(), 1))]

    def add_bits(self, a, b):
        carry, out = self.zero, []
        for j in range(max(len(a), len(b))):
            x = a[j] if j < len(a) else self.zero
            y = b[j] if j < len(b) else self.zero
            out.append(self.xor(self.xor(x, y), carry))
            carry = self.majority(x, y, carry)
        return out + [carry]

    def sum_bits(self, terms):
        out = [self.zero]
        for term in terms:
            out = self.add_bits(out, term)
        return out

    def le_bits(self, a, b):
        equal, less = self.one, self.zero
        for j in reversed(range(max(len(a), len(b)))):
            x = a[j] if j < len(a) else self.zero
            y = b[j] if j < len(b) else self.zero
            less = self.either(less, self.both(equal, self.both(self.negate(x), y)))
            equal = self.both(equal, self.negate(self.xor(x, y)))
        return self.either(less, equal)

    def eq_bits(self, a, b):
        return self.both(self.le_bits(a, b), self.le_bits(b, a))

    def subtract_bits(self, a, b):
        borrow, out = self.zero, []
        for j in range(max(len(a), len(b))):
            x = a[j] if j < len(a) else self.zero
            y = b[j] if j < len(b) else self.zero
            out.append(self.xor(self.xor(x, y), borrow))
            borrow = self.either(self.both(self.negate(x), y),
                                 self.both(self.negate(self.xor(x, y)), borrow))
        return out

    def mod_bits(self, bits, modulus):
        if modulus < 1:
            raise ValueError("positive integer modulus required")
        width = max(1, modulus.bit_length())
        remainder = self.bits(0, width)
        for bit in reversed(bits):
            candidate = [bit] + remainder
            subtract = self.subtract_bits(candidate, self.bits(modulus, width + 1))
            geq = self.le_bits(self.bits(modulus), candidate)
            remainder = [self.add(self.both(geq, subtract[j]),
                                  self.both(self.negate(geq), candidate[j]))
                         for j in range(width)]
        return remainder


@dataclass(frozen=True)
class IntegerTest:
    weights: tuple
    modulus: int
    target: int = 0
    minimum_energy: int = 0
    maximum_energy: int = 100
    nonzero: bool = True
    excluded: tuple = ()

    def valid(self, word):
        return (len(word) == len(self.weights)
                and sum(a * b for a, b in zip(self.weights, word)) % self.modulus
                == self.target % self.modulus
                and self.minimum_energy <= sum(x * x for x in word)
                <= self.maximum_energy
                and (not self.nonzero or any(word))
                and tuple(word) not in self.excluded)


def saturate(ring, domain, denominators):
    """Remove every multiplicity of every forbidden denominator root."""
    for denominator in denominators:
        if not denominator:
            return (1,)
        if not domain:
            continue
        while len(domain) > 1:
            common = ring.gcd(domain, denominator)
            if len(common) <= 1:
                break
            domain, remainder = ring.divmod(domain, common)
            assert not remainder
    return ring.monic(domain)


def indicators(q, image, table):
    answer = {}
    for label, _ in table:
        value = q.one
        for other, _ in table:
            if other != label:
                factor = q.sub(image, q.constant(other))
                value = q.mul(value, q.ring.scale(factor,
                                                pow(label - other, -1, q.ring.p)))
        answer[label] = value
    return answer


def table_bits(q, indicator, table, function):
    bound = max((function(value) for _, value in table), default=0)
    if bound < 0:
        raise ValueError("negative table-bit value")
    result = []
    for bit in range(max(1, bound.bit_length())):
        value = q.zero
        for label, integer in table:
            if function(integer) >> bit & 1:
                value = q.add(value, indicator[label])
        result.append(value)
    return result


def integer_predicate(q, images, tables, test):
    """No integer constraint is reduced modulo the field characteristic."""
    all_indicators = [indicators(q, image, table)
                      for image, table in zip(images, tables)]
    energy = q.sum_bits([table_bits(q, indicator, table, lambda x: x * x)
                         for indicator, table in zip(all_indicators, tables)])
    residue_terms = [table_bits(q, indicator, table,
                                lambda x, w=weight: w * x % test.modulus)
                     for indicator, table, weight
                     in zip(all_indicators, tables, test.weights)]
    native = q.eq_bits(q.mod_bits(q.sum_bits(residue_terms), test.modulus),
                       q.bits(test.target % test.modulus))
    if test.minimum_energy < 0 or test.maximum_energy < test.minimum_energy:
        raise ValueError("invalid nonnegative energy interval")
    result = q.both(native, q.both(q.le_bits(q.bits(test.minimum_energy), energy),
                                  q.le_bits(energy, q.bits(test.maximum_energy))))
    if test.nonzero:
        nonzero = q.zero
        for indicator, table in zip(all_indicators, tables):
            for label, integer in table:
                if integer:
                    nonzero = q.either(nonzero, indicator[label])
        result = q.both(result, nonzero)
    for excluded in test.excluded:
        if len(excluded) != len(tables):
            raise ValueError("excluded word has wrong length")
        equal = q.one
        for integer, indicator, table in zip(excluded, all_indicators, tables):
            match = next((indicator[label] for label, value in table
                          if value == integer), q.zero)
            equal = q.both(equal, match)
        result = q.both(result, q.negate(equal))
    return result


def search_chart(prime, equations, rational_images, tables, test):
    """Return distinct integer outputs and nonempty algebraic certificates.

    Tables contain (Fp label, decoded integer) pairs, injective on both
    sides. Every table entry is charged input; there is no Fp-value scan.
    A zero domain polynomial means the whole algebraic line. A nonzero
    constant means empty. Certificates need not be irreducible.
    """
    ring = Fp(prime)
    if len(rational_images) != len(tables) or len(tables) != len(test.weights):
        raise ValueError("incompatible image/table/test dimensions")
    if test.modulus < 1:
        raise ValueError("positive native modulus required")
    if (test.minimum_energy < 0 or test.maximum_energy < test.minimum_energy
            or any(len(word) != len(tables) for word in test.excluded)):
        raise ValueError("invalid energy interval or excluded-word dimension")
    tables = tuple(tuple((label % prime, integer) for label, integer in table)
                   for table in tables)
    for table in tables:
        if not table:
            return []
        if (len({label for label, _ in table}) != len(table)
                or len({integer for _, integer in table}) != len(table)):
            raise ValueError("tables must be injective over Fp and integers")
    images = [(ring.poly(n), ring.poly(d)) for n, d in rational_images]
    domain = ()
    for equation in equations:
        domain = ring.gcd(domain, ring.poly(equation))
    domain = saturate(ring, domain, [d for _, d in images])

    def finite(current):
        current = saturate(ring, current, [d for _, d in images])
        if len(current) <= 1:
            return []
        values = [ring.rem(ring.mul(n, ring.inverse(d, current)), current)
                  for n, d in images]
        # Modular powering uses log(p) multiplications, not p evaluations.
        for value, table in zip(values, tables):
            frobenius = ring.sub(ring.power(value, prime, current),
                                 ring.rem(value, current))
            current = ring.gcd(current, frobenius)
            allowed = (1,)
            for label, _ in table:
                allowed = ring.mul(allowed, ring.sub(value, (label,)))
            current = ring.gcd(current, allowed)
            if len(current) <= 1:
                return []
        values = [ring.rem(value, current) for value in values]
        q = Quotient(ring, current)
        predicate = integer_predicate(q, values, tables, test)
        current = ring.gcd(current, ring.sub(predicate, (1,)))
        if len(current) <= 1:
            return []
        outputs = []

        def prefix(index, polynomial, word):
            if index == len(images):
                assert test.valid(word)
                outputs.append({"word": tuple(word), "domain": polynomial})
                return
            for label, integer in tables[index]:
                following = ring.gcd(polynomial, ring.sub(values[index], (label,)))
                if len(following) > 1:
                    prefix(index + 1, following, word + (integer,))

        prefix(0, current, ())
        return outputs

    if domain:
        return finite(domain) if len(domain) > 1 else []
    # No finite parameter domain: branch on one nonconstant rational image.
    constants = []
    for index, (numerator, denominator) in enumerate(images):
        quotient, remainder = ring.divmod(numerator, denominator)
        if remainder or len(quotient) > 1:
            output = []
            for label, _ in tables[index]:
                polynomial = ring.sub(numerator, ring.scale(denominator, label))
                output.extend(finite(polynomial))
            assert len({row["word"] for row in output}) == len(output)
            return output
        constants.append(quotient[0] if quotient else 0)
    word = []
    for value, table in zip(constants, tables):
        match = [integer for label, integer in table if label == value]
        if not match:
            return []
        word.append(match[0])
    return ([{"word": tuple(word), "domain": "generic away from denominators"}]
            if test.valid(word) else [])


def evaluate(ring, polynomial, value):
    result = 0
    for coefficient in reversed(polynomial):
        result = (result * value + coefficient) % ring.p
    return result


def interpolate_table(ring, entries):
    """Interpolate only the explicitly supplied distinct parameter values."""
    out = ()
    for value, target in entries:
        term, denominator = (1,), 1
        for other, _ in entries:
            if value != other:
                term = ring.mul(term, (-other, 1))
                denominator = denominator * (value - other) % ring.p
        out = ring.add(out, ring.scale(term, target * pow(denominator, -1, ring.p)))
    return out


def replay():
    # There are no F3 parameter roots, yet both output coordinates lie in F3.
    image = [((0, 0, 1), (1,)), ((0, 1), (0, 1))]
    tables = [((0, 0), (1, 1), (2, 2)), ((0, 0), (1, 1))]
    native = IntegerTest((1, 3), 5, 0, 5, 5)
    result = search_chart(3, [(1, 0, 1)], image, tables, native)
    assert [row["word"] for row in result] == [(2, 1)]
    assert all(evaluate(Fp(3), (1, 0, 1), value) for value in range(3))
    assert not search_chart(3, [(1, 0, 1)], image, tables,
                            IntegerTest((1, 3), 5, 0, 5, 5, True, ((2, 1),)))
    assert not search_chart(3, [(1, 0, 1)], [((0, 1), (1,))],
                            [tables[0]], IntegerTest((1,), 5, 0, 0, 4, False))
    # Repeated, inseparable domain factors and repeated denominator roots.
    r = Fp(5)
    denominator = r.mul((-1, 1), (-1, 1))
    domain = r.mul(r.mul((0, 0, 1), r.mul(denominator, (-1, 1))),
                   r.mul((-2, 1), (-2, 1)))
    result = search_chart(5, [(), domain, domain],
                          [(r.mul((0, 1), denominator), denominator)],
                          [((0, 0), (1, 1), (2, 2))],
                          IntegerTest((1,), 6, 2, 4, 4))
    assert [row["word"] for row in result] == [(2,)]
    assert not search_chart(5, [r.mul(denominator, denominator)],
                            [(denominator, denominator)], [((1, 1),)],
                            IntegerTest((1,), 1, 0, 1, 1))
    assert not search_chart(3, [(1, 0, 1)], [((1,), ())], [((1, 1),)],
                            IntegerTest((1,), 1, 0, 1, 1))
    # Identically zero equations, constant/generic charts and zero flags.
    assert search_chart(2, [(), ()], [((1,), (1,))], [((1, 1),)],
                        IntegerTest((1,), 1, 0, 1, 1))
    assert not search_chart(2, [()], [((), (1,))], [((0, 0),)],
                            IntegerTest((1,), 1, 0, 0, 0, True))
    assert len(search_chart(2, [()], [((0, 1), (1,))], [((0, 0), (1, 1))],
                            IntegerTest((1,), 1, 0, 0, 1, False))) == 2
    inseparable = Fp(3).mul(Fp(3).mul((1, 0, 1), (1, 0, 1)), (1, 0, 1))
    assert len(search_chart(3, [inseparable], image, tables, native)) == 1
    # F4 parameters, Boolean F2 outputs, native modulus6 and integer energy2.
    binary_images = [((0, 1, 1), (1,)), ((0, 0, 0, 1), (1,))]
    binary_tables = [((0, 0), (1, 1))] * 2
    assert len(search_chart(2, [(1, 1, 1)], binary_images, binary_tables,
                            IntegerTest((2, 4), 6, 0, 2, 2))) == 1
    assert not search_chart(2, [(1, 1, 1)], binary_images, binary_tables,
                            IntegerTest((2, 4), 6, 2, 2, 2))
    assert not search_chart(2, [(1, 1, 1)], binary_images, binary_tables,
                            IntegerTest((2, 4), 6, 0, 0, 0))
    # A coupled degree-four native ideal, with two parameters giving one word.
    r = Fp(7)
    words = [(-2, 1, 0, 0), (0, -2, 1, 0), (1, 1, 0, 0),
             (-2, 1, 0, 0), (0, 0, 0, 0)]
    domain = (1,)
    for parameter in range(len(words)):
        domain = r.mul(domain, (-parameter, 1))
    coupled = [(interpolate_table(r, list(enumerate(word[j] for word in words))),
                (1,)) for j in range(4)]
    labels = [((-2, -2), (-1, -1), (0, 0), (1, 1), (2, 2))] * 4
    found = search_chart(7, [domain], coupled, labels,
                         IntegerTest((1, 2, 4, 8), 17, 0, 0, 5))
    assert {row["word"] for row in found} == {words[0], words[1]}
    assert len(found) == 2
    found = search_chart(7, [domain], coupled, labels,
                         IntegerTest((1, 2, 4, 8), 17, 0, 0, 5,
                                     True, (words[0],)))
    assert [row["word"] for row in found] == [words[1]]
    # A large characteristic exercises modular Frobenius, with no field scan.
    large_prime = (1 << 61) - 1
    found = search_chart(large_prime, [(1, 0, 1)], [((0, 0, 1), (1,))],
                         [((-1, -1),)], IntegerTest((1,), 6, 5, 1, 1))
    assert [row["word"] for row in found] == [(-1,)]
    # Exhaust all small integer sums, including characteristics dividing M.
    carry_checks = 0
    for prime in (2, 3, 5, 7):
        q = Quotient(Fp(prime), (0, 1))
        for terms in product(range(4), repeat=3):
            summed = q.sum_bits([q.bits(value) for value in terms])
            decode = lambda bits: sum((bit[0] if bit else 0) << j
                                      for j, bit in enumerate(bits))
            assert decode(summed) == sum(terms)
            for modulus in (1, 6, 10):
                assert decode(q.mod_bits(summed, modulus)) == sum(terms) % modulus
            inside = q.both(q.le_bits(q.bits(2), summed), q.le_bits(summed, q.bits(5)))
            assert inside == q.constant(int(2 <= sum(terms) <= 5))
            carry_checks += 1
    print(json.dumps({"status": "PASS", "extension_parameter_case": "F9 to F3",
                      "binary_extension_case": "F4 to F2",
                      "integer_carry_checks": carry_checks,
                      "coupled_native_degree": 4,
                      "large_characteristic_bits": large_prime.bit_length(),
                      "parameter_roots_factored": False,
                      "algorithm_scans_prime_field": False,
                      "multivariate_solver_implemented": False}, indent=2))


if __name__ == "__main__":
    replay()
