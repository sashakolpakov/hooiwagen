"""Exact affine support and translation periods for sums of binary flat indicators.

Weights live in Q. Walsh transforms use unnormalized real characters. A flat is
given by binary (mask, value) equations. The procedure charges the written list
of terms, its pairwise square, and the final number of quotient labels.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from random import Random

from quadratic_carry_readout import affine_space, lift


def parity(x):
    return x.bit_count() & 1


def reduce_row(mask, value, flat):
    for row, rhs in flat:
        if mask & (1 << (row.bit_length() - 1)):
            mask ^= row
            value ^= rhs
    return mask, value


def canonical(equations):
    rows = {}
    for row, rhs in equations:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in rows:
                rows[pivot] = row, rhs
                break
            mask, b = rows[pivot]
            row, rhs = row ^ mask, rhs ^ b
        if not row and rhs:
            return None
    out = []
    for i in sorted(rows):
        row, rhs = rows[i]
        out.insert(0, reduce_row(row, rhs, out))
    return tuple(out)


def put(group, weight, equations, character=0):
    if not weight:
        return
    flat = canonical(equations)
    if flat is None:
        return
    char, sign = reduce_row(character, 0, flat)
    key = flat, char
    group[key] += -weight if sign else weight
    if not group[key]:
        del group[key]


def span(vectors):
    return [row for row, _ in canonical((v, 0) for v in vectors)]


def orthogonal(d, vectors):
    return affine_space(d, [(v, 0) for v in vectors])[1]


class Priced:
    """Terms (weight, flat, character) and the exact squared mass of any window."""

    def __init__(self, d, terms):
        if d < 0:
            raise ValueError("Negative boundary dimension")
        self.d = d
        self.terms = defaultdict(Fraction)
        for w, flat, char in terms:
            if char < 0 or char >> d or any(a < 0 or a >> d or b not in (0, 1) for a, b in flat):
                raise ValueError("Invalid binary boundary")
            put(self.terms, Fraction(w), flat, char)
        self.squared = defaultdict(Fraction)
        seq = list(self.terms.items())
        for i, ((flat, char), w) in enumerate(seq):
            for j in range(i + 1):
                (other, ch), v = seq[j]
                put(self.squared, w * v * (1 if i == j else 2), flat + other, char ^ ch)
        self.mass_queries = self.point_queries = 0

    def value(self, x):
        self.point_queries += 1
        return sum(
            w * (-1 if parity(x & c) else 1)
            for (eq, c), w in self.terms.items()
            if all(parity(a & x) == b for a, b in eq)
        )

    def mass(self, window):
        self.mass_queries += 1
        total = Fraction(0)
        for (flat, char), w in self.squared.items():
            intersection = canonical(flat + tuple(window))
            if intersection is None:
                continue
            ch, sign = reduce_row(char, 0, intersection)
            if not ch:
                amount = w * (1 << (self.d - len(intersection)))
                total += -amount if sign else amount
        assert total >= 0
        return total

    def point(self, window):
        """Called only on a nonempty support window."""
        eqs = list(window)
        x = 0
        for i in range(self.d):
            bit = 0 if self.mass(eqs + [(1 << i, 0)]) else 1
            eqs.append((1 << i, bit))
            x |= bit << i
        assert self.value(x)
        return x

    def hull(self):
        if not self.mass(()):
            return None
        # Cheap direct probes can seed a full-dimensional support, without any
        # assumptions about values elsewhere. Remaining directions are certified.
        seeds = [x for x in (0, *(1 << i for i in range(self.d))) if self.value(x)]
        base = seeds[0] if seeds else self.point(())
        dirs = span(x ^ base for x in seeds)
        while len(dirs) < self.d:
            for a in orthogonal(self.d, dirs):
                outside = ((a, 1 ^ parity(a & base)),)
                if self.mass(outside):
                    dirs = span([*dirs, self.point(outside) ^ base])
                    break
            else:
                break
        return base, dirs

    def restriction(self, base, dirs):
        def coords(a):
            return sum(parity(a & v) << j for j, v in enumerate(dirs))

        terms = []
        for (flat, c), w in self.terms.items():
            eq = tuple((coords(a), b ^ parity(a & base)) for a, b in flat)
            terms.append(((-w if parity(c & base) else w), eq, coords(c)))
        return Priced(len(dirs), terms)

    def fourier(self):
        terms = []
        for (flat, c), w in self.terms.items():
            base, dirs = affine_space(self.d, flat)
            # <s+c,v>=0 on all directions, with phase <s+c,base>.
            eq = tuple((v, parity(c & v)) for v in dirs)
            weight = w * (1 << len(dirs)) * (-1 if parity(c & base) else 1)
            terms.append((weight, eq, base))
        return Priced(self.d, terms)


@dataclass
class Compressed:
    ambient: int
    base: int | None
    directions: list
    frequencies: list
    table: list | None

    def value(self, x):
        if x < 0 or x >> self.ambient:
            raise ValueError("Boundary point out of range")
        if self.table is None:
            raise ValueError("Quotient enumeration exceeded the requested rank cap")
        if self.base is None:
            return 0
        equations = [
            (
                sum(((v >> i) & 1) << j for j, v in enumerate(self.directions)),
                ((x ^ self.base) >> i) & 1,
            )
            for i in range(self.ambient)
        ]
        params = affine_space(len(self.directions), equations)
        if params is None:
            return 0
        y, free = params
        assert not free
        key = sum(parity(a & y) << i for i, a in enumerate(self.frequencies))
        return self.table[key]


def compress(data, cap):
    if cap < 0:
        raise ValueError("Negative quotient-rank cap")
    H = data.hull()
    if H is None:
        return Compressed(data.d, None, [], [], []), {}
    base, dirs = H
    restricted = data.restriction(base, dirs)
    fourier = restricted.fourier()
    assert fourier.mass(()) == (1 << len(dirs)) * restricted.mass(())
    anchor, frame = fourier.hull()
    frequencies = span([anchor, *frame])
    table = None
    if len(frequencies) <= cap:
        table = []
        for key in range(1 << len(frequencies)):
            equations = [(a, (key >> i) & 1) for i, a in enumerate(frequencies)]
            y, _ = affine_space(len(dirs), equations)
            table.append(restricted.value(y))
    stats = {
        "physical_mass": data.mass_queries,
        "frequency_mass": fourier.mass_queries,
        "physical_terms": len(data.terms),
        "squared_frequency_terms": len(fourier.squared),
    }
    return Compressed(data.d, base, dirs, frequencies, table), stats


def random_comparisons():
    rng = Random(310)
    for d in range(1, 8):
        for _ in range(8):
            items = [
                (
                    Fraction(rng.randrange(-3, 4), rng.randrange(1, 4)),
                    [(rng.randrange(1 << d), rng.randrange(2)) for j in range(rng.randrange(5))],
                    rng.randrange(1 << d),
                )
                for i in range(rng.randrange(1, 8))
            ]
            F = Priced(d, items)
            code, _ = compress(F, d)
            vals = [F.value(x) for x in range(1 << d)]
            assert all(code.value(x) == v for x, v in enumerate(vals))
            occupied = [x for x, v in enumerate(vals) if v]
            if occupied:
                assert len(code.directions) == len(span(x ^ occupied[0] for x in occupied))
                periods = [
                    a for a in range(1 << d) if all(vals[x] == vals[x ^ a] for x in range(1 << d))
                ]
                assert len(periods) == 1 << (len(code.directions) - len(code.frequencies))


def planes():
    rng = Random(147)
    d = 80
    normals = sorted({rng.getrandbits(d) for _ in range(24)})
    terms = [(i, [(v, b)], 0) for i, v in enumerate(normals, 1) for b in (0, 1)]
    data = Priced(d, terms)
    code, stats = compress(data, 0)
    assert len(code.directions) == d and code.table == [sum(range(1, len(normals) + 1))]
    print(
        "Constant boundary: dimension, written hyperplanes, retained labels, prices",
        d,
        len(terms),
        len(code.table),
        stats,
    )
    # An affine, nonzero Fourier support with no zero frequency. Its *linear*
    # span includes the translate of its hull, so the quotient has one bit.
    unit = Priced(d, [(1, [], normals[0])])
    smaller, _ = compress(unit, 0)
    assert smaller.table is None and len(smaller.frequencies) == 1


def carry_projection(positions, omega=6, target=17, anchor=2):
    from gate_parity_readout import BinarySums

    n, p = 8, 17
    weights = tuple((pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n))
    circuit = BinarySums(n)
    circuit.add(weights, target)
    circuit.pin(anchor, 1)
    offset, frame, gates = circuit.system()
    d = len(frame)
    states = [()]
    branch_tests = 0
    for L, M, E in gates:
        surviving = []
        for flat in states:
            for bit in (0, 1):
                # Each gate is the disjoint union L=0,E=0 and L=1,E=M.
                additional = (L ^ bit, E ^ (M if bit else 0))
                tested = canonical(flat + tuple((f >> 1, f & 1) for f in additional))
                branch_tests += 1
                if tested is not None:
                    surviving.append(tested)
        states = surviving

    def project(x):
        return sum(((x >> i) & 1) << j for j, i in enumerate(positions))

    items = []
    for flat in states:
        y, dirs = affine_space(d, flat)
        base = project(lift(offset, frame, y))
        images = span(project(lift(0, frame, v)) for v in dirs)
        eqs = [(a, parity(a & base)) for a in orthogonal(len(positions), images)]
        items.append((1 << (len(dirs) - len(images)), eqs, 0))
    data = Priced(len(positions), items)
    code, _stats = compress(data, len(positions))
    # Independent native score enumeration after the flat contraction.
    vals = [0] * (1 << len(positions))
    for word in range(1 << n):
        if (word >> anchor) & 1 and sum(
            h for i, h in enumerate(weights) if (word >> i) & 1
        ) == target:
            vals[project(word)] += 1
    assert [code.value(i) for i in range(len(vals))] == vals
    assert pow(omega, n, p) == p - 1
    print(
        "Native boundary sites, gate-flat tests, final flats, hull dimension, quotient bits and table",
        positions,
        branch_tests,
        len(states),
        len(code.directions),
        len(code.frequencies),
        code.table,
    )
    return code


if __name__ == "__main__":
    random_comparisons()
    planes()
    carry_projection((0, 2, 4, 6))
    carry_projection((1, 3, 5, 7))
    # Selected by screening native roots, anchors and integer targets for a
    # nonconstant period on a parity half; the computation prices every flat.
    reduced = carry_projection((1, 3, 5, 7), omega=3, target=-17, anchor=3)
    assert len(reduced.directions) == 3 and len(reduced.frequencies) == 2
    assert sorted(reduced.table) == [0, 1, 1, 1]
