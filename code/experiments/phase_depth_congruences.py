"""Find all tail depths of a degree-16 odd phase satisfying supplied linear readings.

Represent a depth set by residue classes modulo powers of two. The default
checks these classes by exhaustive low-precision powering and prices a query
at 120 bits without scanning the orbit. Requires python-flint.
"""

from dataclasses import dataclass
from math import comb, factorial

from flint import fmpz_poly


Y = fmpz_poly([0, 1])
CYCLE = Y**4 + 1
UNIT = ((1 - Y)**4 % CYCLE) // 2
WORD = fmpz_poly([1, 2, 0, -1])
ROWS = ((1, 0, 0, 0), (0, 1, 0, 0))


def residue(poly, bits):
    return fmpz_poly([int(poly[j]) % (1 << bits) for j in range(4)])


def ring_product(f, g, bits):
    return residue(f*g % CYCLE, bits)


def power(exponent, bits):
    result, base = fmpz_poly([1]), UNIT
    while exponent:
        if exponent & 1:
            result = ring_product(result, base, bits)
        base = ring_product(base, base, bits)
        exponent //= 2
    return result


def observe(word, row):
    return sum(a*int(word[j]) for j, a in enumerate(row))


def read_at(exponent, rows, bits):
    word = ring_product(WORD, power(exponent, bits), bits)
    return tuple(observe(word, row) % (1 << bits) for row in rows)


def valuation(x):
    return (abs(x) & -abs(x)).bit_length() - 1


def equations(a, rows, targets, bits):
    """Integer polynomials in x for the exponent a+4x modulo 2^bits."""
    jump = UNIT**4 % CYCLE - 1
    c = min(valuation(int(jump[j])) for j in range(4) if jump[j])
    assert c == 3
    step = jump // (1 << c)
    word = ring_product(power(a, bits), WORD, bits)
    falling = fmpz_poly([1])
    polys = [fmpz_poly([-target]) for target in targets]
    # Terms h>=ceil(bits/c) vanish on every integer x because binom(x,h)
    # is integral. Move the powers of two out before clearing h!.
    for h in range((bits+c-1)//c):
        den = factorial(h)
        v = valuation(den)
        coeff = (1 << (c*h-v)) * pow(den >> v, -1, 1 << bits)
        for j, row in enumerate(rows):
            polys[j] += ((coeff * observe(word, row)) % (1 << bits)) * falling
        falling *= Y - h
        word = ring_product(word, step, bits)
    return [tuple(int(v) % (1 << bits) for v in p.coeffs()) for p in polys]


@dataclass(frozen=True, order=True)
class Disk:
    residue: int
    bits: int

    def contains(self, value):
        return (value - self.residue) % (1 << self.bits) == 0


def scalar_roots(poly, bits):
    """Split only root residue classes of the primitive polynomial at a node."""
    todo = [(Disk(0, 0), poly, bits)]
    roots = []
    nodes = 0
    while todo:
        disk, f, precision = todo.pop()
        nodes += 1
        v = min((valuation(c) for c in f if c), default=precision)
        if v >= precision:
            roots.append(disk)
            continue
        precision -= v
        coeffs = [c >> v for c in f]
        for digit in (0, 1):
            if (coeffs[0] if digit == 0 else sum(coeffs)) % 2:
                continue
            if digit == 0:
                shifted = coeffs
            else:
                shifted = [sum(comb(i, j)*coeffs[i] for i in range(j, len(coeffs)))
                           for j in range(len(coeffs))]
            child = tuple((c << j) % (1 << precision) for j, c in enumerate(shifted))
            while child and not child[-1]:
                child = child[:-1]
            todo.append((Disk(disk.residue + (digit << disk.bits), disk.bits+1),
                         child, precision))
    # Each split root of multiplicity m gives a primitive child of mod-2
    # degree <=m. The sum of these multiplicity budgets cannot increase.
    assert nodes <= 1 + bits * max(1, len(poly)-1)
    return roots, nodes


def intersection(left, right):
    disks = []
    for a in left:
        for b in right:
            small, large = (a, b) if a.bits >= b.bits else (b, a)
            if large.contains(small.residue):
                disks.append(small)
    return disks


def solve(rows, targets, bits):
    assert len(rows) == len(targets) and rows and bits > 0
    answer, degree, nodes = [], 0, 0
    for a in range(4):
        candidates = [Disk(0, 0)]
        for poly in equations(a, rows, targets, bits):
            degree = max(degree, len(poly)-1)
            allowed, cost = scalar_roots(poly, bits)
            nodes += cost
            candidates = intersection(candidates, allowed)
        answer.extend(Disk(a + 4*d.residue, 2+d.bits) for d in candidates)
    return sorted(answer), degree, nodes


def main():
    assert UNIT == fmpz_poly([0, -2, 3, -2])
    small_bits = 12
    # u^4 is 1 modulo 8. Each doubling gains a bit, so this period
    # covers the full orbit, including every solution to a scalar reading.
    period = 4 << (small_bits-3)
    states = []
    word = WORD
    for _ in range(period):
        states.append(tuple(observe(word, row) % (1 << small_bits) for row in ROWS))
        word = ring_product(word, UNIT, small_bits)
    assert word == residue(WORD, small_bits)
    good = states[537]
    bad = (good[0], states[537 + (1 << 8)][1])
    cases = (("one row", ROWS[:1], good[:1]), ("joint", ROWS, good),
             ("incompatible", ROWS, bad))
    for name, rows, targets in cases:
        disks, degree, nodes = solve(rows, targets, small_bits)
        expected = {i for i, state in enumerate(states) if state[:len(rows)] == targets}
        assert expected == {i for i in range(period) if any(d.contains(i) for d in disks)}
        assert bool(expected) == (name != "incompatible")
        print(name, "bits", small_bits, "exhausted", period, "exponents; matches",
              len(expected), "disks", disks, "polynomial degree", degree, "nodes", nodes)

    bits = 120
    hidden = (1 << 241) + (1 << 113) + 1_234_567
    # Only the query constructor uses this exponent. The solver receives
    # two linear readouts and the fixed word, action and precision.
    target = read_at(hidden, ROWS, bits)
    disks, degree, nodes = solve(ROWS, target, bits)
    assert any(d.contains(hidden) for d in disks)
    period = 4 << (bits-3)
    for disk in disks:
        assert period <= 1 << disk.bits
        assert read_at(disk.residue, ROWS, bits) == target
        assert read_at(disk.residue + (1 << disk.bits), ROWS, bits) == target
    assert min(d.residue for d in disks) >= 1 << 112
    print("Joint query at", bits, "bits; disks", disks, "polynomial degree", degree,
          "nodes", nodes, "full orbit period bound", period)


if __name__ == "__main__":
    main()
