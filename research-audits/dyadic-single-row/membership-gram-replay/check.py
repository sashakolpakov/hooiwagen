"""Exact degree-four membership and first-shell checks. Standard Python."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt


N, F = 4, 2
ZERO = (0,) * N
ONE = (1, 0, 0, 0)
X = (0, 1, 0, 0)
GAMMA = (1, 1, 0, 1)
BAR_GAMMA = (1, -1, 0, -1)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y))


def mult(x, y):
    result = [0] * N
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            k = i + j
            result[k % N] += a * b if k < N else -a * b
    return tuple(result)


def power(x, k):
    result = ONE
    for _ in range(k):
        result = mult(result, x)
    return result


def norm(x):
    return sum(a * a for a in x)


M = 1 + isqrt(4 * (F + 1) - 1)
K = 0
while 3**K <= 64 * M**2:
    K += 1
CAP = M**2 + F
BAR_POWER = power(BAR_GAMMA, K)
GAMMA_POWER = power(GAMMA, K)
MASKS = list(product(range(2), repeat=F))
SHIFTS = [ZERO, ONE, X]


def native_contains(x, y, slope):
    """Independent literal basis check using the inverse of gamma^k at once."""
    if any(a % M for a in y):
        return False
    z = tuple(a // M for a in y)
    residual = minus(x, mult(slope, z))
    numerators = mult(BAR_POWER, residual)
    return all(a % (3**K) == 0 for a in numerators)


def divide_gamma(x):
    scaled = mult(BAR_GAMMA, x)
    if any(a % 3 for a in scaled):
        return None
    return tuple(a // 3 for a in scaled)


# F9 = F3[w]/(w^2+w-1). In particular w^3=-1-w and gamma(w)=0.
def residue(x):
    return (x[0] + x[2] - x[3]) % 3, (x[1] - x[2] - x[3]) % 3


def residue_product(a, b):
    return ((a[0] * b[0] + a[1] * b[1]) % 3,
            (a[0] * b[1] + a[1] * b[0] - a[1] * b[1]) % 3)


def invert(a):
    assert a != (0, 0)
    v = (1, 0)
    for _ in range(7):
        v = residue_product(v, a)
    assert residue_product(v, a) == (1, 0)
    return v


def membership(x, y, t, is_witness):
    """The only access to the hidden assignment is the witness predicate."""
    if any(coefficient % M for coefficient in y):
        return False, "second-track"
    z = tuple(coefficient // M for coefficient in y)
    zx, xx = z, x
    for _ in range(K):
        reduced_z = divide_gamma(zx)
        if reduced_z is None:
            break
        reduced_x = divide_gamma(xx)
        if reduced_x is None:
            return False, "x-valuation"
        zx, xx = reduced_z, reduced_x
    else:
        return True, "constant"

    ratio = residue_product(residue(xx), invert(residue(zx)))
    candidate = tuple((c + d) % 3 for c, d in zip(ratio, residue(t)))
    if 2 in candidate:
        return False, "nonbinary"
    if not is_witness(candidate):
        return False, "wrong-witness"
    slope = minus(candidate + (0, 0), t)
    residual = minus(x, mult(slope, z))
    for _ in range(K):
        residual = divide_gamma(residual)
        if residual is None:
            return False, "higher-digit"
    return True, "witness"


def degree_four_ball():
    bound = isqrt(CAP)
    result = defaultdict(list)
    for w in product(range(-bound, bound + 1), repeat=N):
        if norm(w) <= CAP:
            result[norm(w)].append(w)
    return result


def check_ball():
    ball = degree_four_ball()
    ambient = sum(len(xs) * len(ys) for qx, xs in ball.items()
                  for qy, ys in ball.items() if qx + qy <= CAP)
    units = ball[1]
    physically_valid = sum(len(xs) for qx, xs in ball.items()
                           for qy, ys in ball.items() if qx + qy <= CAP
                           for y in ys if all(a % M == 0 for a in y))
    print(f"ambient integer pairs through {CAP}: {ambient}; "
          f"second track in M R: {physically_valid}")

    for mask in MASKS:
        values, counts = [], []
        verify = lambda candidate: candidate == mask
        for t in SHIFTS:
            slope = minus(mask + (0, 0), t)
            accepted = set()
            checked = 0
            for qy, ys in ball.items():
                xs = [x for qx, vectors in ball.items() if qx + qy <= CAP
                      for x in vectors]
                for y in ys:
                    if any(a % M for a in y):
                        # Both implementations reject this entire x slice at their
                        # first test, independently of x.
                        assert membership(ZERO, y, t, verify) == (False, "second-track")
                        assert not native_contains(ZERO, y, slope)
                        checked += len(xs)
                        continue
                    for x in xs:
                        answer, _ = membership(x, y, t, verify)
                        assert answer == native_contains(x, y, slope)
                        checked += 1
                        if answer and (x != ZERO or y != ZERO):
                            accepted.add((x, y))
            predicted = {(mult(slope, z), scale(M, z)) for z in units}
            assert checked == ambient and accepted == predicted
            grades = {norm(x) + norm(y) for x, y in accepted}
            assert grades == {M * M + norm(slope)}
            values.append(min(grades))
            counts.append(len(accepted))
        bits = tuple((1 + values[0] - v) // 2 for v in values[1:])
        assert all((1 + values[0] - v) % 2 == 0 for v in values[1:])
        assert bits == mask
        print(f"mask {mask} minima {values} signed counts {counts} recovered {bits}")


def check_valuations():
    all_counts = defaultdict(Counter)
    equal_after_period = 0
    period = M * 3**K

    for mask in MASKS:
        verify = lambda candidate: candidate == mask
        for t in SHIFTS:
            slope = minus(mask + (0, 0), t)

            def compare(v, x, y, truth, reason):
                nonlocal equal_after_period
                assert native_contains(x, y, slope) == truth
                assert membership(x, y, t, verify) == (truth, reason)
                xx, yy = add(x, scale(period, X)), add(y, scale(-period, ONE))
                assert native_contains(xx, yy, slope) == truth
                assert membership(xx, yy, t, verify)[0] == truth
                all_counts[v][reason] += 1
                equal_after_period += 1

            # 1+X is invertible modulo P and is not a signed monomial.
            unit_mod_p = add(ONE, X)
            assert residue(unit_mod_p) != (0, 0)
            public_offset = mult(GAMMA_POWER, minus(ONE, X))
            for v in range(K + 1):
                z = mult(power(GAMMA, v), unit_mod_p)
                y = scale(M, z)
                x = add(mult(slope, z), public_offset)
                compare(v, x, y, True, "witness" if v < K else "constant")
                if v:
                    compare(v, add(x, power(GAMMA, v - 1)), y, False, "x-valuation")
                if v == K:
                    continue
                other = (1 - mask[0], mask[1], 0, 0)
                compare(v, add(mult(minus(other, t), z), public_offset), y,
                        False, "wrong-witness")
                nonbinary = (2, 0, 0, 0)
                compare(v, add(mult(minus(nonbinary, t), z), public_offset), y,
                        False, "nonbinary")
                if v < K - 1:
                    # The recovered two coefficients still equal the true mask.
                    # The residual differs in its last digit modulo P^k.
                    compare(v, add(x, power(GAMMA, K - 1)), y, False, "higher-digit")
            compare("zero tag", public_offset, ZERO, True, "constant")
            compare("zero tag", ONE, ZERO, False, "x-valuation")

    for v, counts in all_counts.items():
        counts_text = ", ".join(f"{label}={counts[label]}" for label in sorted(counts))
        print(f"valuation {v}: {counts_text}")
    print(f"compared {equal_after_period} probes and {equal_after_period} period shifts")


if __name__ == "__main__":
    assert (N, F, M, K, CAP) == (4, 2, 4, 7, 18)
    assert mult(GAMMA, BAR_GAMMA) == scale(3, ONE)
    assert mult(GAMMA_POWER, BAR_POWER) == scale(3**K, ONE)
    assert residue(GAMMA) == (0, 0) and len({residue(w + (0, 0)) for w in MASKS}) == 4
    print(f"N={N} f={F} M={M} k={K} cap={CAP} 3^k={3**K} "
          f"period={M*3**K} index={M**N*3**(K*F)}")
    check_ball()
    check_valuations()
