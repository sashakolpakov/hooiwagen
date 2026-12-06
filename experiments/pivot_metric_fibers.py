"""Exhaustively audit the crossing-pivot bound for one dense rational Gram."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, lcm, prod


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def gram_input():
    height = 2**100
    weights = (height//256, 2*height+1, 2*height+3, height+1, height+2)
    triangular = ((64, 2, 2, 0, 1), (0, 2, 1, 0, 1), (0, 0, 1, 0, 0),
                  (0, 0, 0, 2, 1), (0, 0, 0, 0, 1))
    # An integral change of physical basis makes the Gram dense.
    basis = [[sum(row[:j+1]) for j in range(5)] for row in triangular]
    columns = list(zip(*basis))
    return [[Q(sum(d*a*b for d, a, b in zip(weights, u, v)), 7)
             for v in columns] for u in columns]


def inverse(matrix):
    n = len(matrix)
    rows = [[Q(x) for x in row] + [Q(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                rows[i] = [a-rows[i][j]*b for a, b in zip(rows[i], rows[j])]
    return [r[n:] for r in rows]


def compile_gram(gram):
    """Rational triangular elimination, with a separately cleared row scale."""
    n = len(gram)
    schur = [r[:] for r in gram]
    basis, weights = [], []
    for j in range(n):
        pivot = schur[j][j]
        assert pivot > 0
        row = [Q(0)]*j + [schur[j][k]/pivot for k in range(j, n)]
        denominator = lcm(*(a.denominator for a in row))
        basis.append([int(denominator*a) for a in row])
        weights.append(pivot / denominator**2)
        for k in range(j+1, n):
            for k2 in range(j+1, n):
                schur[k][k2] -= pivot*row[k]*row[k2]
    scale = lcm(*(d.denominator for d in weights))
    weights = [int(d*scale) for d in weights]
    for i in range(n):
        for j in range(n):
            assert sum(d*r[i]*r[j] for d, r in zip(weights, basis)) == scale*gram[i][j]
    return scale, basis, weights


def lattice_test(basis):
    rows = inverse(basis)
    denominator = lcm(*(x.denominator for row in rows for x in row))
    integral = [tuple(int(x*denominator) for x in row) for row in rows]

    def residue(y):
        # Fractional coordinates of M^-1 y, with one common denominator.
        return tuple(dot(row, y) % denominator for row in integral)

    return denominator, residue


def weighted_box(weights, cap):
    return product(*(range(-isqrt(cap//w), isqrt(cap//w)+1) for w in weights))


def q_value(weights, y):
    return sum(w*t*t for w, t in zip(weights, y))


def inspect_clouds(words, weights, label, cap, mu):
    n = len(weights)
    zero = (0,)*n
    fibers = Counter()
    suffix_class = {}
    for y in words:
        assert cap < 2*q_value(weights, y)
        cumulative = 0
        for j, value in enumerate(y):
            before = cumulative
            cumulative += weights[j]*value*value
            if 2*cumulative >= cap:
                break
        left, right = y[:j]+zero[j:], zero[:j+1]+y[j+1:]
        assert 2*before < cap and 2*q_value(weights, right) <= cap
        assert not any(label(y))
        key = j, value, label(left)
        assert suffix_class.setdefault(key, label(right)) == label(right)
        fibers[key] += 1
    assert max(fibers.values()) <= 9*n*n

    s = max(Q(0), 1-Q(mu, cap))
    max_cloud = positive_pairs = unequal_pairs = positive_unequal = examined = 0
    for j in range(n):
        for begin, end in ((0, j), (j+1, n)):
            clouds = defaultdict(list)
            for part in weighted_box(weights[begin:end], cap//2):
                examined += 1
                y = zero[:begin]+part+zero[end:]
                qy = q_value(weights, y)
                if 2*qy <= cap:
                    clouds[label(y)].append((y, qy))
            for cloud in clouds.values():
                max_cloud = max(max_cloud, len(cloud))
                if any(norm == 0 for _, norm in cloud):
                    assert len(cloud) == 1
                    continue
                m = end-begin
                assert len(cloud) <= (2-2*s)*m/(1-m*s) < 3*n
                for (a, qa), (b, qb) in combinations(cloud, 2):
                    diff = tuple(x-y for x, y in zip(a, b))
                    assert not any(label(diff)) and q_value(weights, diff) >= mu
                    inner = sum(w*x*y for w, x, y in zip(weights, a, b))
                    # Check the normalized cosine bound without square roots.
                    assert inner <= 0 or inner**2 <= s*s*qa*qb
                    positive_pairs += inner > 0
                    unequal_pairs += qa != qb
                    positive_unequal += inner > 0 and qa != qb
    return (dict(sorted(Counter(fibers.values()).items())), max_cloud, positive_pairs,
            unequal_pairs, positive_unequal, examined)


def main():
    gram = gram_input()
    n = len(gram)
    assert all(x != 0 for row in gram for x in row)
    scale, basis, weights = compile_gram(gram)
    denominator, label = lattice_test(basis)
    zero = (0,)*n
    quotient = {zero}
    for i in range(n):
        unit = [int(j == i) for j in range(n)]
        g = label(unit)
        quotient = {tuple((a+k*b) % denominator for a, b in zip(q, g))
                    for k in range(denominator) for q in quotient}
    assert len(quotient) == prod(basis[i][i] for i in range(n)) == 256
    assert denominator == 64
    # The 2-torsion of order eight and exponent 64 identify the three factors.
    assert sum(all(2*x % denominator == 0 for x in q) for q in quotient) == 8

    costs = Counter()

    def original_words(cap):
        # This test is deliberately exhaustive in the diagonal coordinates.
        costs["cap calls"] += 1
        records = set()
        for y in weighted_box(weights, cap):
            costs["diagonal-box words"] += 1
            if any(y) and q_value(weights, y) <= cap:
                costs["lattice membership tests"] += 1
                if not any(label(y)):
                    records.add(y)
        return records

    incumbent = min(int(scale*gram[i][i]) for i in range(n))
    lo, cap = 0, 1
    while not (at_first := original_words(cap)):
        lo, cap = cap, min(incumbent, cap+max(1, cap//(4*n)))
    previous, first = lo, cap
    while cap-lo > 1:
        mid = (lo+cap)//2
        if original_words(mid):
            cap = mid
        else:
            lo = mid
    mu = cap
    ground = {y for y in at_first if q_value(weights, y) == mu}
    assert previous < mu < first and 4*n*first <= (4*n+1)*mu
    assert len(ground) < len(at_first)

    # Independent exhaustive enumeration in the supplied physical x coordinates.
    inv = inverse(gram)
    radii = [isqrt(int(Q(first, scale)*inv[i][i])) for i in range(n)]
    found, audit_count = set(), 0
    for x in product(*(range(-r, r+1) for r in radii)):
        audit_count += 1
        qx = scale*sum(a*dot(row, x) for a, row in zip(x, gram))
        if 0 < qx <= first:
            y = tuple(dot(row, x) for row in basis)
            assert qx == q_value(weights, y)
            found.add(y)
    assert found == at_first
    assert min(q_value(weights, y) for y in found) == mu

    print("dimension", n, "maximum Gram numerator bits",
          max(x.numerator.bit_length() for row in gram for x in row), "scale", scale,
          "Smith factors (nontrivial) (2,2,64)")
    print("last empty scheduled cap", previous, "first occupied", first, "minimum", mu)
    print("first-cap words", len(at_first), "ground words", len(ground),
          "original physical box audited", audit_count, "search work", dict(costs))
    for threshold, words in ((first, at_first), (mu, ground)):
        sizes, max_side, positive, unequal, both, examined = inspect_clouds(
            words, weights, label, threshold, mu)
        print("cap", threshold, "fiber-size histogram", sizes, "largest side", max_side,
              "positive/unequal/positive-unequal pairs", positive, unequal, both,
              "side box points", examined)
        if threshold == first:
            assert max(sizes) >= 4 and both > 0


if __name__ == "__main__":
    main()
