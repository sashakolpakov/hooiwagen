"""Select a degree-eight native word and one row v0+j*v1 supplying its phase.

The fixture and energy cap were known. No witness, source parameter, or
precomputed shell is read. The search fixes leading parameter bits from the
prime and performs a half join, then Hensel-lifts the remaining bits. Requires
python-flint. The ordinary LLL baseline also reaches this fixture's minimum.
"""

from collections import defaultdict
from functools import cache
from math import isqrt

from early_phase_successor import halves, log_tag, modular_power, supplier
from folded_anchor_windows import native_basis, reduce_rows
from odd_phase_digit_windows import OddPhase, automorphism, combine, energy, reduce_mod, supplier_log


def determinant(h, y):
    return h[1]*y[3] - h[3]*y[1]


def odd_reading(chart, f, blocks):
    z = chart.derivative(chart.odd_phase(f), 1)
    action = automorphism(z, pow(5, blocks % 4, 2*chart.n))
    return reduce_mod(combine(((-1)**blocks, action)), 1 << chart.k)


def coarse_join(left, right, line, bits, prime, budget):
    modulus = 1 << bits
    table = defaultdict(list)
    for record, y in right:
        table[(record.residue, determinant(line, y) % modulus, y[1] % 2)].append(record)
    hits = []
    collisions = 0
    for record, y in left:
        key = ((-record.residue) % prime, (-determinant(line, y)) % modulus, (1-y[1]) % 2)
        for other in table.get(key, ()):
            collisions += 1
            if 0 < record.cost + other.cost <= budget:
                hits.append(record.word + other.word)
    return hits, collisions


def main():
    n, prime, root, budget = 8, 337, 191, 6
    rows = native_basis(n, prime, root)
    v0, v1 = rows[0], rows[3]
    assert min(energy(v0), energy(v1)) > budget
    H = n * (isqrt(budget-1)+1)
    t = 1 << (6*H).bit_length()
    b0 = (4*(t+1)**3*H).bit_length()
    precision = b0+1  # A single W step after the full blocks.
    chart = OddPhase(n, t, precision)
    left, right = (halves(i, prime, root, budget) for i in (0, 4))
    blocks_to_test = (b0+1, b0+2)

    @cache
    def line(j, bits):
        return supplier_log(combine((1, v0), (j, v1)), prime, bits)

    delta = supplier_log(v1, prime, 1)
    assert (line(0, 1)[1], line(0, 1)[3]) == (1, 0)
    assert (delta[1], delta[3]) == (0, 1)
    half_readings = {}
    for blocks in blocks_to_test:
        left_y = [(r, odd_reading(chart, r.word + (0,)*4, blocks)) for r in left]
        right_y = [(r, odd_reading(chart, (0,)*4 + r.word, blocks)) for r in right]
        half_readings[blocks] = left_y, right_y

    inserts = probes = collisions = 0
    found = []
    for bits in range(n, 0, -1):
        j0 = prime % (1 << bits)
        for blocks in blocks_to_test:
            first, second = half_readings[blocks]
            hits, count = coarse_join(first, second, line(j0, bits), bits, prime, budget)
            inserts += len(second)
            probes += len(first)
            collisions += count
            found.extend((blocks, f) for f in hits)
        if found:
            break
    assert found
    print("Native input", (n, prime, root), "source energies", (energy(v0), energy(v1)),
          "cap", budget, "half records", (len(left), len(right)), "first precision", bits,
          "j mod 2^c", j0, "inserts/probes/collisions", (inserts, probes, collisions))
    results = []
    for blocks, f in found:
        assert sum(c*pow(root, i, prime) for i, c in enumerate(f)) % prime == 0
        y = odd_reading(chart, f, blocks)
        assert determinant(delta, y) % 2 == 1
        j = j0
        # H(v+2^i*v1)-H(v) = 2^i H(v1) mod 2^(i+1), with H=log(h)/8.
        # Thus exactly one of the two lifts kills the next determinant bit.
        for i in range(bits, precision):
            cross = determinant(line(j, i+1), y)
            assert cross % (1 << i) == 0
            j += ((cross >> i) & 1) << i
        h = line(j, precision)
        assert determinant(h, y) % (1 << precision) == 0
        v = combine((1, v0), (j, v1))
        assert energy(v) > budget and energy(f) <= budget

        # Check the original unit, not just the determinant of its log.
        k = blocks+precision
        full = OddPhase(n, t, k)
        tag, log = log_tag(full, f, 2*blocks+1)
        assert log == combine((1 << (k+blocks), y))
        phase = supplier(v, prime, 2*k)
        scalar = y[1]*pow(h[1], -1, 1 << precision) % (1 << precision)
        exponent = scalar << (k+blocks-3)
        assert modular_power(phase, exponent, 1 << (2*k)) == tag
        results.append((blocks, j, f))
    for blocks, j in sorted({(q, j) for q, j, _ in results}):
        words = [f for q, value, f in results if (q, value) == (blocks, j)]
        print("Full blocks", blocks, "j", j, "modulus bits", 2*(blocks+precision),
              "verified native words", words)
    print("Distinct log evaluations during selection and lifting", line.cache_info().misses)
    # After selection, count the strength of the fixed low-digit restriction
    # and check optimality by the original native equation alone.
    for blocks in blocks_to_test:
        first, second = half_readings[blocks]
        ball = coarse = native = both = shorter = 0
        for a, ya in first:
            for b, yb in second:
                if not 0 < a.cost+b.cost <= budget:
                    continue
                ball += 1
                y = combine((1, ya), (1, yb))
                good = y[1] % 2 == 1 and determinant(line(j0, bits), y) % (1 << bits) == 0
                eligible = (a.residue+b.residue) % prime == 0
                coarse += good
                native += eligible
                both += good and eligible
                shorter += eligible and a.cost+b.cost < budget
        assert shorter == 0 and both == sum(q == blocks for q, _, _ in results)
        print("Post-search counts q", blocks, "ball/pencil/native/joint", (ball, coarse, native, both))
    print("Ordinary LLL incumbent", min(map(energy, reduce_rows(rows, .99))))


if __name__ == "__main__":
    main()
