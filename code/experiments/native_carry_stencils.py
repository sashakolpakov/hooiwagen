"""Audit native carry filters and solve an acquired filter by finite-state DP.

Run with python3 experiments/native_carry_stencils.py; requires python-flint.
The discovery stage receives the prime, root, width and lift-height budgets.
The independent low-dimensional checks also test every centered multiplier.
"""

from collections import deque
from itertools import combinations, product
from math import comb, gcd, isqrt

from flint import fmpz_mat


def centered(a, modulus):
    return (a + modulus // 2) % modulus - modulus // 2


def evaluate(word, omega, p):
    return sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p


def multiply(n, a, b):
    result = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[(i + j) % n] += (-1 if i + j >= n else 1) * x * y
    return tuple(result)


def matrix_of(n, b):
    return fmpz_mat([[b[(i - j) % n] * (1 if i >= j else -1)
                      if (i - j) % n < len(b) else 0 for j in range(n)]
                     for i in range(n)])


def prime_basis(n, p, omega):
    yield (p,) + (0,) * (n - 1)
    for j in range(1, n):
        row = [0] * n
        row[0] = -pow(omega, j, p)
        row[j] = 1
        yield tuple(row)


def reps_and_radius(n, p, omega, b, cap):
    mult = matrix_of(n, b)
    det = abs(int(mult.det()))
    index, remainder = divmod(det, p)
    assert not remainder and evaluate(b, omega, p) == 0
    # det times the inverse is integral. Numerators modulo det give the cosets.
    inverse = mult.inv()
    adj = [[int((det * inverse[i, j]).p) for j in range(n)] for i in range(n)]
    assert all((det * inverse[i, j]).q == 1 for i in range(n) for j in range(n))
    radius_numerator = isqrt(cap * sum(a * a for a in adj[0]))
    zeros = (0,) * n
    gens = {tuple(sum(v * z for v, z in zip(row, g)) % det for row in adj)
            for g in prime_basis(n, p, omega)}
    reached = {zeros}
    queue = deque(reached)
    while queue:
        u = queue.popleft()
        for v in gens:
            w = tuple((a + b) % det for a, b in zip(u, v))
            if w not in reached:
                reached.add(w)
                queue.append(w)
    assert len(reached) == index
    return det, radius_numerator, reached


def solve_chart(n, p, omega, b, cap):
    det, limit, cosets = reps_and_radius(n, p, omega, b, cap)
    width = len(b) - 1
    best = cap + 1
    witness = None
    for z in sorted(cosets):
        # y = det * z_real. Use the row norm of the inverse for a valid box.
        alphabet = [tuple(range(-limit + (x + limit) % det, limit + 1, det)) for x in z]
        if not all(alphabet):
            continue
        for head in product(*alphabet[:width]):
            states = {(head, any(head)): (0, head)}
            for digits in alphabet[width:]:
                after = {}
                for (tail, nonzero), (cost, path) in states.items():
                    for x in digits:
                        context = (*tail, x)
                        score = sum(c * y for c, y in zip(b, reversed(context)))
                        value = cost + score * score
                        key = context[1:], nonzero or x != 0
                        if value <= cap * det * det and (key not in after or value < after[key][0]):
                            after[key] = (value, (*path, x))
                states = after
            for (tail, nonzero), (cost, path) in states.items():
                if not nonzero:
                    continue
                wrapped = multiply(n, b, path)
                assert sum(c * c for c in wrapped[width:]) == cost
                # The initial terms are determined by the fixed head and the tail.
                assert all(c % det == 0 for c in wrapped)
                word = tuple(c // det for c in wrapped)
                value = sum(c * c for c in word)
                if value < best and value <= cap:
                    assert evaluate(word, omega, p) == 0
                    best, witness = value, word
    return best, witness, len(cosets)


def nth_root_floor(x, e):
    a, b = 0, 1 << ((x.bit_length() + e - 1) // e)
    while b - a > 1:
        mid = (a + b) // 2
        if mid ** e <= x:
            a = mid
        else:
            b = mid
    return a


def coefficient_bound(n, p, H, w, v):
    length = n - v
    d = 2 * (length - w)
    # Square the determinant inequality to avoid real-valued thresholds.
    numerator = comb(w, w // 2) ** d * (H * H * length) ** w
    return nth_root_floor(numerator // p ** (2 * (w - 1)), d)


def exhaustive_shell(n, p, omega, cap):
    # Only used for n=4. Its coordinate recursion is independent of the DP.
    ans = cap + 1
    def visit(i, cost, residue):
        nonlocal ans
        if i == n:
            if 0 < cost < ans and residue % p == 0:
                ans = cost
            return
        bound = isqrt(cap - cost)
        for x in range(-bound, bound + 1):
            visit(i + 1, cost + x*x, residue + x * pow(omega, i, p))
    visit(0, 0, 0)
    return ans


def blind_chart(n, p, omega, w, v, cap):
    height = p // 2
    bound = coefficient_bound(n, p, height, w, v)
    length = n - v
    exponent = 2 * (length - w)
    numerator = (height * height * length) ** w
    denominator = p ** (2 * (w - 1))
    candidates = []
    for raw in product(range(-bound, bound + 1), repeat=w + 1):
        if raw[0] == 0 or raw[-1] <= 0 or gcd(*raw) != 1 or evaluate(raw, omega, p):
            continue
        mat = matrix_of(n, raw)
        det = abs(int(mat.det()))
        # Test the index and coordinate-radius certificates *before* coset or
        # digit enumeration. All comparisons use exact integral powers.
        if det ** exponent * denominator ** n > 2 ** (w * exponent) * numerator ** n:
            continue
        inverse = mat.inv()
        row_sq = sum(inverse[0, j] ** 2 for j in range(n))
        lhs = (row_sq * p * p) ** (length - w) * denominator ** (n - 1)
        if lhs > n ** (w * exponent) * numerator ** (n - 1):
            continue
        candidates.append((det // p, raw))
    assert candidates
    index, b = min(candidates)
    value, word, checked = solve_chart(n, p, omega, b, cap)
    assert index == checked
    return {'degree': n, 'prime': p, 'cap': cap, 'height_bound': bound, 'eligible_filters':
            len(candidates), 'filter': b, 'cosets': checked, 'minimum': value, 'word': word}


def certify_fixture(n, p, omega, b, t, expected):
    a = tuple(centered(t * pow(omega, -i, p), p) for i in range(n))
    hit = multiply(n, a, b)
    assert hit == tuple(p * x for x in expected)
    return a


def all_scales_audit():
    # Every rational linear inverse with numerator degree <=1 has a primitive
    # filter picked out by the rank of the two columns on the n-2 zero rows.
    count = 0
    triples = 0
    for n, p, omega in ((4, 17, 2), (4, 41, 3), (8, 17, 3), (8, 97, 8)):
        for t in range(1, p):
            a = tuple(centered(t * pow(omega, -i, p), p) for i in range(n))
            for v in (0, 1):
                triples += 1
                rows = [(a[i], a[i-1]) for i in range(v+1, n)]
                x, y = next((r for r in rows if any(r)), (0, 0))
                if not (x and y) or any(x*z != y*w for w, z in rows):
                    continue
                g = gcd(x, y)
                b = (y // g, -x // g)
                if b[-1] < 0:
                    b = tuple(-z for z in b)
                H = max(map(abs, a))
                length = n - v
                mahler = max(map(abs, b))  # exact for a linear polynomial
                assert mahler ** (2*(length-1)) <= H*H*length
                assert max(map(abs, b)) <= coefficient_bound(n,p,H,1,v)
                assert evaluate(b, omega, p) == 0
                count += 1
    return triples, count


def quadratic_index_check():
    # Here b=(X-2)(X+1), c=X-1; no common factor cancels. Width two
    # tests the p-divisibility in (1), which is vacuous at width one.
    n, p = 8, 257
    b = (-2, -1, 1)
    a = certify_fixture(n, p, 2, b, 43, (-1, 1) + (0,) * (n - 2))
    length = n - 1
    segments = fmpz_mat([[a[i+j] for i in range(length)] for j in range(2)])
    rows = fmpz_mat([[b[2-(i-j)] if 0 <= i-j <= 2 else 0 for i in range(length)]
                     for j in range(length-2)])
    assert (segments * rows.transpose()).is_zero()
    minors = [int(segments[0,i]*segments[1,j] - segments[0,j]*segments[1,i])
              for i,j in combinations(range(length), 2)]
    index = gcd(*minors)
    kernel_gram_det = int((rows * rows.transpose()).det())
    segment_gram_det = int((segments * segments.transpose()).det())
    assert index == p and segment_gram_det == index * index * kernel_gram_det
    assert kernel_gram_det >= 2 ** (2 * (length - 2))
    record = blind_chart(n, p, 2, 2, 1, 7)
    assert record['minimum'] == exhaustive_shell(n, p, 2, 7)
    return record, index, kernel_gram_det, segment_gram_det


if __name__ == '__main__':
    assert certify_fixture(4, 17, 2, (-2, 1), 8, (-1, 0, 0, 0)) == (8, 4, 2, 1)
    assert certify_fixture(4, 41, 3, (-3, 1), 27, (1, -1, 0, 0)) == (-14, 9, 3, 1)
    for p, omega, v, cap in ((17, 2, 0, 5), (41, 3, 1, 10)):
        record = blind_chart(4, p, omega, 1, v, cap)
        assert record['minimum'] == exhaustive_shell(4, p, omega, cap)
        print(record)
    print('Centered row and window choices, admitted linear filters:', all_scales_audit())
    print('Quadratic chart, kernel index, and two Gram determinants:', quadratic_index_check())
