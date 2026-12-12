"""Price the first two systematic native phase generators at degree eight.

Run with python3 experiments/early_phase_successor.py (python-flint required).
The p=337 fixture and cap six were already known. The comparison m=2*b0 was
chosen while exploring this fixture. The maximum-m search uses the fixed
first two systematic rows, all early depths and no supplied word or exponent.
Direct group powering and the exhaustive comparison follow selection.
Ordinary LLL already reaches this fixture's minimum.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from math import isqrt

from flint import fmpz_mat

from folded_anchor_windows import native_basis, reduce_rows
from odd_phase_digit_windows import (
    OddPhase, automorphism, combine, energy, exact_half, inverse_unit,
    monomial, multiply, primitive_supplier, reduce_mod,
)


def det(left, right):
    return left[1]*right[3] - left[3]*right[1]


def v2(x):
    assert x
    return (abs(x) & -abs(x)).bit_length()-1


def modular_power(x, exponent, modulus):
    result = monomial(len(x), 0)
    while exponent:
        if exponent & 1:
            result = reduce_mod(multiply(result, x), modulus)
        x = reduce_mod(multiply(x, x), modulus)
        exponent //= 2
    return result


def supplier(row, prime, bits):
    """Return the multiplicative element itself, independently of its log."""
    n = len(row)
    a = combine((prime, monomial(n, 0)), (4, row))
    abar = automorphism(a, -1)
    top = multiply(a, automorphism(abar, n+1))
    bottom = multiply(abar, automorphism(a, n+1))
    return reduce_mod(multiply(top, inverse_unit(bottom, bits)), 1 << bits)


def log_tag(chart, word, depth):
    k = chart.k
    slope = chart.derivative(chart.full_phase(word), depth)
    tag = reduce_mod(combine((1, chart.one), (1 << k, slope)), 1 << (2*k))
    # log(T)=(T^2-1)/2 mod 2^(2k) when T=1 mod 2^k and k>=2.
    log = reduce_mod(exact_half(combine((1, multiply(tag, tag)), (-1, chart.one))), 1 << (2*k))
    return tag, log


@dataclass(frozen=True)
class Half:
    word: tuple
    cost: int
    residue: int


def halves(start, prime, root, budget):
    bound = isqrt(budget)
    records = []
    for word in product(range(-bound, bound+1), repeat=4):
        cost = energy(word)
        if cost <= budget:
            ev = sum(c*pow(root, i+start, prime) for i, c in enumerate(word)) % prime
            records.append(Half(word, cost, ev))
    return records


@dataclass
class Stage:
    depth: int
    k: int
    beta: int
    guard: int
    left: list
    right: list

    def transverse_bits(self, smith, strength):
        return max(0, min(smith+strength, 2*self.k)-self.guard)


def records_at(halves, weights, offset, modulus):
    records = []
    for half in halves:
        readings = tuple(sum(c*weights[offset+i][j] for i, c in enumerate(half.word)) % modulus
                         for j in range(5))
        records.append((half, readings[:4], readings[4]))
    return records


def prepare_stages(n, t, b0, first_direction, left, right):
    # At n=8, positive derivatives kill the fixed even coordinates. On the
    # negative even eigenspace the normalized derivative gains l+r bits.
    # Thus l>=b0 makes the entire even constraint vacuous. Use 0<=l<b0.
    stages = []
    for depth in range(2*b0):
        blocks, remainder = divmod(depth, 2)
        beta = b0+remainder
        k = blocks+beta
        chart = OddPhase(n, t, k)
        guard = k+blocks
        weights = []
        for i in range(n):
            _, log = log_tag(chart, monomial(n, i), depth)
            assert all(c % (1 << guard) == 0 for c in log)
            y = tuple(c >> guard for c in log)
            # Full normalized weights also incorporate the top-bit correction
            # at l=0. They add modulo 2^beta, as cross terms disappear.
            weights.append((*y[::2], det(first_direction, y) % (1 << beta)))
        stages.append(Stage(depth, k, beta, guard,
                            records_at(left, weights, 0, 1 << beta),
                            records_at(right, weights, 4, 1 << beta)))
    return stages


@dataclass
class Search:
    depth: int | None
    words: list
    inserts: int
    probes: int
    pairs: int


def first_hit(stages, prime, budget, smith, strength):
    inserts = probes = pairs = 0
    for stage in stages:
        modulus = 1 << stage.beta
        trans = 1 << stage.transverse_bits(smith, strength)
        by_key = defaultdict(list)
        for half, even, cross in stage.right:
            by_key[(half.residue, even, cross % trans)].append(half)
            inserts += 1
        words = []
        for half, even, cross in stage.left:
            key = ((-half.residue) % prime, tuple((-x) % modulus for x in even), (-cross) % trans)
            probes += 1
            for other in by_key.get(key, ()):
                pairs += 1
                if 0 < half.cost+other.cost <= budget:
                    words.append(half.word+other.word)
        if words:
            return Search(stage.depth, words, inserts, probes, pairs)
    return Search(None, [], inserts, probes, pairs)


def check_product(word, stage, t, prime, root, rows, directions, valuations, strength):
    """Solve for both exponents, then verify the original full-ring product."""
    c = OddPhase(len(word), t, stage.k)
    tag, log = log_tag(c, word, stage.depth)
    bits = 2*stage.k
    u, v = directions
    first, second = valuations[0], valuations[1]+strength
    transverse = second + v2(det(u, v))
    projected = det(u, log)
    assert projected % (1 << min(transverse, bits)) == 0
    y = 0
    if transverse < bits:
        den = (det(u, v) << second) >> transverse
        reduced_mod = 1 << (bits-transverse)
        y = (projected >> transverse)*pow(den, -1, reduced_mod) % reduced_mod
    pivot = next(i for i in (1, 3) if u[i] % 2)
    residual = log[pivot] - ((y*v[pivot]) << second)
    assert residual % (1 << first) == 0
    x = (residual >> first)*pow(u[pivot], -1, 1 << (bits-first)) % (1 << (bits-first))
    h0, h1 = [supplier(row, prime, bits) for row in rows]
    modulus = 1 << bits
    product_value = multiply(modular_power(h0, x, modulus), modular_power(h1, y << strength, modulus))
    assert reduce_mod(product_value, modulus) == tag
    assert sum(v * pow(root, i, prime) for i, v in enumerate(word)) % prime == 0
    return x, y


def reference_counts(stage, prime, budget, smith, strength):
    """Count every physical pair after discovery to measure each condition."""
    counts = Counter()
    modulus = 1 << stage.beta
    trans = 1 << stage.transverse_bits(smith, strength)
    for a, e0, c0 in stage.left:
        for b, e1, c1 in stage.right:
            if not 0 < a.cost+b.cost <= budget:
                continue
            native = (a.residue+b.residue) % prime == 0
            even = all((x+y) % modulus == 0 for x, y in zip(e0, e1))
            odd = (c0+c1) % trans == 0
            counts["ball"] += 1
            counts["even"] += even
            counts["odd"] += odd
            counts["both"] += even and odd
            counts["native"] += native
            counts["native/even"] += native and even
            counts["native/odd"] += native and odd
            counts["native/both"] += native and even and odd
            if native:
                counts["native below cap"] += a.cost+b.cost < budget
    return dict(counts)


def verify_boundary(stages, t, prime, budget, rows, left, right, lo, hi):
    # Compare all actual native words at both boundary strengths by full-ring
    # HNF. This check does not use the projected even/odd divisibility test.
    n = len(rows[0])
    words = [a.word+b.word for a in left for b in right
             if 0 < a.cost+b.cost <= budget and (a.residue+b.residue) % prime == 0]
    assert len(words) == 16 and all(energy(w) == budget for w in words)
    bits = max(2*s.k for s in stages)
    logs = []
    for row in rows:
        h = supplier(row, prime, 2*bits)
        powered = modular_power(h, 1 << bits, 1 << (2*bits))
        diff = reduce_mod(combine((1, powered), (-1, monomial(n, 0))), 1 << (2*bits))
        assert all(x % (1 << bits) == 0 for x in diff)
        logs.append(tuple(x >> bits for x in diff))
    matches = {lo: [], hi: []}
    for stage in stages:
        chart = OddPhase(n, t, stage.k)
        targets = [log_tag(chart, w, stage.depth)[1] for w in words]
        modulus = 1 << (2*stage.k)
        diagonal = [combine((modulus, monomial(n, i))) for i in range(n)]
        for m in matches:
            second = reduce_mod(combine((1 << m, logs[1])), modulus)
            matrix = fmpz_mat([reduce_mod(logs[0], modulus), second, *diagonal])
            inverse = fmpz_mat(matrix.hnf().tolist()[:n]).inv()
            hits = [w for w, target in zip(words, targets)
                    if all(c.denominator == 1 for c in (fmpz_mat([target])*inverse).entries())]
            if hits:
                matches[m].append((stage.depth, hits))
    return matches, 2 * len(stages) * len(words)


def main():
    n, prime, root, budget = 8, 337, 191, 6
    H = n*(isqrt(budget-1)+1)
    t = 1 << (6*H).bit_length()
    b0 = (4*(t+1)**3*H).bit_length()
    systematic = native_basis(n, prime, root)
    rows = systematic[:2]
    assert min(map(energy, rows)) > budget
    precision = 4*b0
    logs = [primitive_supplier(row, prime, precision) for row in rows]
    directions = [u for u, extra in logs]
    valuations = [3+extra for u, extra in logs]
    assert valuations[0] <= valuations[1]
    transverse = v2(det(*directions))
    assert transverse < precision - max(valuations)
    # The first log direction is primitive after its 2-content is removed.
    # The scaled second column then has transverse valuation smith+strength.
    smith = valuations[1]+transverse
    left, right = (halves(i, prime, root, budget) for i in (0, 4))
    stages = prepare_stages(n, t, b0, directions[0], left, right)
    print("Native input", (n, prime, root), "cap", budget, "source energies", list(map(energy, rows)),
          "primitive determinant valuation", transverse, "base second Smith valuation", smith)
    print("Early depths", len(stages), "half records", (len(left), len(right)),
          "normalized half records prepared", len(stages)*(len(left)+len(right)))
    cache = {}

    def search(strength):
        if strength not in cache:
            cache[strength] = first_hit(stages, prime, budget, smith, strength)
        return cache[strength]

    # Raising h1 to 2^m gives nested panels as m increases, at every fixed
    # depth. This remains true after taking their union over the early window.
    # Beyond upper, the transverse precision has reached beta at every depth:
    # all later strengths have exactly the same tests as this endpoint.
    upper = max(2*s.k for s in stages)-smith
    assert search(0).words and not search(upper).words
    lo, hi = 0, upper
    comparison = 2*b0
    if search(comparison).words:
        lo = comparison
    else:
        hi = comparison
    while hi-lo > 1:
        mid = (lo+hi)//2
        if search(mid).words:
            lo = mid
        else:
            hi = mid
    print("Power-strength queries (m, first depth), in execution order",
          [(m, trial.depth) for m, trial in cache.items()])
    print("Maximal early m", lo, "next strength certified empty", hi, "stable upper", upper)
    assert search(lo).words and not search(hi).words
    for m in dict.fromkeys((0, comparison, lo)):
        result = search(m)
        if result.depth is None:
            print("Strength", m, "empty throughout the early window")
            continue
        stage = stages[result.depth]
        checks = [check_product(word, stage, t, prime, root, rows, directions, valuations, m)
                  for word in result.words]
        counts = reference_counts(stage, prime, budget, smith, m)
        assert counts["native/both"] == len(result.words) and counts["native below cap"] == 0
        print("m", m, "first depth", result.depth, "remaining odd bits",
              stage.transverse_bits(smith, m), "inserts/probes/collisions",
              (result.inserts, result.probes, result.pairs), "first word", result.words[0])
        print("Independent physical counts", counts, "verified full products", len(checks),
              "first exponents", checks[0], "modulus bits", 2*stage.k)
    print("All strength queries combined; inserts/probes/collisions",
          (sum(r.inserts for r in cache.values()), sum(r.probes for r in cache.values()),
           sum(r.pairs for r in cache.values())))
    boundary, membership_checks = verify_boundary(stages, t, prime, budget, rows, left, right, lo, hi)
    assert not boundary[hi] and boundary[lo][0] == (search(lo).depth, search(lo).words)
    print("Post-search full-ring HNF boundary checks", membership_checks, "positive depths at m =", lo,
          [s for s, words in boundary[lo]], "at m =", hi, [])
    print("Ordinary LLL incumbent (post-search comparison)", min(map(energy, reduce_rows(systematic, .99))))


if __name__ == "__main__":
    main()
