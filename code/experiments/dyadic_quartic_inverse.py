"""Invert the written dyadic tag f^3 sigma_{-3}(f) on bounded native words.

Representatives are coefficient vectors in Z[X]/(X^n+1). The search receives
an exact tag, an energy cap and the original native test. The tag is computed
from a fixture word only in the test setup. Acquisition of the tag is separate.
"""

from collections import Counter
from itertools import product
from math import comb, isqrt


def multiply(a, b, mask=None):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                k = i + j
                if k < n:
                    out[k] += x * y
                else:
                    out[k - n] -= x * y
    return tuple(out) if mask is None else tuple(z & mask for z in out)


def sigma(a, power=-3):
    n = len(a)
    out = [0] * n
    for i, z in enumerate(a):
        j = (power * i) % (2 * n)
        out[j % n] = z if j < n else -z
    return tuple(out)


def phi(a, mask=None):
    return multiply(multiply(a, a, mask), multiply(a, sigma(a), mask), mask)


def by_uniformizer(a):
    """Exact division by 1-X, returning None when nonintegral."""
    first = a[0] - sum(a[1:])
    if first % 2:
        return None
    out = [first // 2]
    for coeff in a[1:]:
        out.append(out[-1] + coeff)
    assert out[0] + out[-1] == a[0]
    return tuple(out)


def valuation(a):
    if not any(a):
        raise ValueError("Zero has no finite valuation")
    count = 0
    while (after := by_uniformizer(a)) is not None:
        a = after
        count += 1
    return count


def unit_part(tag, v):
    """Divide by Phi(1-X)^v, including its unit factor."""
    n = len(tag)
    inv_tau = pow(-3, -1, 2 * n)
    result = tag
    for _ in range(v):
        for _ in range(3):
            result = by_uniformizer(result)
            if result is None:
                raise ArithmeticError("Nonintegral division by 1-X")
        divided = by_uniformizer(sigma(result, inv_tau))
        if divided is None:
            raise ArithmeticError("Nonintegral division by sigma(1-X)")
        result = sigma(divided)
    assert sum(result) % 2
    return result


def congruent(a, b, depth, parity_checks):
    """(1-X)^(qn+r) generates (2^q)(1-X)^r as an ideal."""
    n = len(a)
    q, r = divmod(depth, n)
    lowmask = (1 << q) - 1
    bits = 0
    for i, (s, t) in enumerate(zip(a, b)):
        delta = s - t
        if delta & lowmask:
            return False
        bits |= ((delta >> q) & 1) << i
    # Over F2, division by (1+X)^r is equivalent to vanishing of the
    # first r coefficients after X=1+Y, with Lucas' test on binomial bits.
    return all(not ((bits & parity_checks[j]).bit_count() & 1) for j in range(r))


def unit_lifts(target, depth):
    n = len(target)
    if depth < 1 or sum(target) % 2 != 1:
        raise ValueError("The unit tree needs a unit target and positive depth")
    bits = (depth + n - 1) // n
    mask = (1 << bits) - 1
    target = tuple(z & mask for z in target)
    checks = [sum(1 << i for i in range(n) if i & j == j) for j in range(n)]
    one = (1,) + (0,) * (n - 1)
    layer = [one]
    widths = [1]
    evaluated = 0
    for j in range(1, depth):
        q, r = divmod(j, n)
        # A representative of the nonzero class in pi^j/pi^(j+1).
        change = tuple(((-1) ** k * comb(r, k) << q) if k <= r else 0 for k in range(n))
        after = []
        for x in layer:
            # At j>=1 the two lifts have identical images mod pi^(j+1).
            # The linear terms 3*x^2*sigma(x)*delta + x^3*sigma(delta)
            # cancel in the graded F2 line. Higher terms lie in pi^(j+1).
            evaluated += 1
            if congruent(phi(x, mask), target, j + 1, checks):
                after.append(x)
                after.append(tuple((a + d) & mask for a, d in zip(x, change)))
        layer = after
        widths.append(len(layer))
        assert len(layer) <= (2 * n) ** 3
        if not layer:
            break
    return layer, widths, evaluated


def rotate(x):
    return (-x[-1], *x[:-1])


def inverse(tag, cap, p, omega):
    n = len(tag)
    if n < 4 or n & (n - 1) or pow(omega, n, p) != p - 1 or cap < 1:
        raise ValueError("Expected a dyadic degree >=4, native root and positive cap")
    if not any(tag):
        return set(), 0, [], 0
    val = valuation(tag)
    if val % 4:
        return set(), val, [], 0
    v = val // 4
    # |N f| <= cap^(n/2) for a bounded nonzero word and 2^v divides it.
    if 2 ** (2 * v) > cap**n:
        return set(), val, [], 0
    L = (2 * isqrt(cap)).bit_length()  # 2^L > 2 times the maximum integral digit
    depth = n * L - v
    assert depth > 0
    units, widths, operations = unit_lifts(unit_part(tag, v), depth)
    mask = (1 << L) - 1
    pi = (1, -1) + (0,) * (n - 2)
    scale = (1,) + (0,) * (n - 1)
    for _ in range(v):
        scale = multiply(scale, pi, mask)
    weights = tuple(pow(omega, i, p) for i in range(n))
    out = set()
    for u in units:
        packed = multiply(scale, u, mask)
        x = tuple(z if z < (1 << (L - 1)) else z - (1 << L) for z in packed)
        e = sum(a * a for a in x)
        if (
            0 < e <= cap
            and sum(a * h for a, h in zip(x, weights)) % p == 0
            and phi(x) == tag
        ):
            out.add(x)
    return out, val, widths, operations


def native(p, omega, seed):
    n = len(seed)
    cap = sum(a * a for a in seed)
    tag = phi(seed)
    orbit = set()
    x = seed
    for _ in range(2 * n):
        assert phi(x) == tag
        orbit.add(x)
        x = rotate(x)
    assert len(orbit) == 2 * n
    found, val, widths, operations = inverse(tag, cap, p, omega)
    assert found == orbit
    print("Native n,p,omega,q", (n, p, omega, cap), "exact tag", tag)
    print("Tag valuation, unit depths, widths", val, len(widths), widths)
    print("Image evaluations, verified physical words", operations, len(found))


def controls():
    # Full two-coefficient-bit fixture. Compare all target fibers at every
    # pi-depth through eight with direct counts on complete representatives.
    n = 4
    for depth in range(1, 9):
        q, r = divmod(depth, n)
        precision = (depth + n - 1) // n
        mod = 1 << precision
        all_units = [a for a in product(range(mod), repeat=n) if sum(a) % 2]
        parity_checks = [sum(1 << i for i in range(n) if i & j == j) for j in range(n)]

        def key(x, q=q, r=r, parity_checks=parity_checks):
            base = tuple(c % 2**q for c in x)
            bits = sum(((c >> q) & 1) << i for i, c in enumerate(x))
            return base, tuple((bits & j).bit_count() % 2 for j in parity_checks[:r])

        counts = Counter(key(phi(x)) for x in all_units)
        roots_per = 2 ** (precision * n - depth)
        reps = {key(x): x for x in all_units}
        for k, t in reps.items():
            found, _, _ = unit_lifts(t, depth)
            assert len(found) * roots_per == counts[k]
            assert len({key(x) for x in found}) == len(found)
            assert all(key(phi(x)) == k for x in found)
    assert inverse((1, -1, 0, 0), 5, 17, 2)[0] == set()
    assert inverse((0, 0, 0, 0), 5, 17, 2)[0] == set()
    print(
        "All degree-four target fibers at uniformizer precisions one through eight agree"
    )


if __name__ == "__main__":
    controls()
    native(97, 8, (-1, -1, 0, 1, 0, 1, 0, 0))
    native(881, 767, (-1, -1, 0, 1, -1, -1, 1, -1))
