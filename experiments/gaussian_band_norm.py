"""Lift a native norm by ordinary spectral factorization over the Gaussian integers."""

from itertools import product
from math import isqrt

import sympy as sp
from capped_norm_lags import profile_grades

T = sp.Symbol("T")
I = sp.I


def ordinary_profile(coeffs):
    return [
        sp.expand(sum(a * sp.conjugate(b) for a, b in zip(coeffs[j:], coeffs)))
        for j in range(len(coeffs))
    ]


def physical_profile(word):
    n = len(word)
    return tuple(
        sum(word[i] * word[(i - j) % n] * (1 if i >= j else -1) for i in range(n))
        for j in range(n)
    )


def automorphism(word, s):
    n = len(word)
    out = [0] * n
    for i, v in enumerate(word):
        pos = (s * i) % (2 * n)
        out[pos % n] = v if pos < n else -v
    return tuple(out)


def gaussian_slots_to_word(coeffs, n):
    m = n // 2
    parts = [tuple(map(int, sp.sympify(z).as_real_imag())) for z in coeffs]
    parts += [(0, 0)] * (m - len(parts))
    return tuple(a for a, _ in parts) + tuple(b for _, b in parts)


def factor_profile(profile):
    """Return one Gaussian-integer factor of the Laurent norm, if one exists."""
    profile = list(profile)
    while len(profile) > 1 and profile[-1] == 0:
        profile.pop()
    energy = int(profile[0])
    if energy <= 0:
        return None
    coefficients = (
        list(reversed(profile[1:])) + [energy] + [sp.conjugate(v) for v in profile[1:]]
    )
    laurent = sp.Poly.from_list(coefficients, gens=T, domain=sp.QQ_I)
    factors = {u.monic(): e for u, e in laurent.factor_list()[1]}
    chosen = sp.Poly(1, T, domain=sp.QQ_I)
    while factors:
        u, exponent = factors.popitem()
        mate = sp.Poly.from_list(
            [sp.conjugate(c) for c in reversed(u.all_coeffs())], gens=T, domain=sp.QQ_I
        ).monic()
        if u == mate:
            if exponent % 2:
                return None
            exponent //= 2
        elif factors.pop(mate, 0) != exponent:
            return None
        chosen *= u**exponent
    _, integral = chosen.clear_denoms(convert=True)
    _, primitive = integral.primitive()
    base = list(reversed(primitive.all_coeffs()))
    unit_energy = int(ordinary_profile(base)[0])
    content_norm, remainder = divmod(energy, unit_energy)
    if remainder:
        return None
    for a in range(isqrt(content_norm) + 1):
        b = isqrt(content_norm - a * a)
        if a * a + b * b == content_norm:
            candidate = [sp.expand((a + I * b) * c) for c in base]
            if ordinary_profile(candidate) == profile:
                return candidate
            return None
    return None


def unfold(h, width):
    """Enumerate all Gaussian aperiodic profiles of width at most width folding to h."""
    n = len(h)
    m = n // 2
    energy = h[0]
    if (
        not 0 <= width < m
        or energy < 1
        or h[m]
        or any(h[j] != -h[-j] for j in range(1, m))
    ):
        return
    folded = [h[j] + I * h[m + j] for j in range(m)]
    midpoint = m // 2
    slots = [sp.Integer(0)] * (width + 1)
    slots[0] = sp.Integer(energy)
    for j in range(1, min(width, midpoint - 1) + 1):
        slots[j] = folded[j]
    if width < midpoint:
        if any(folded[j] != 0 for j in range(width + 1, midpoint + 1)):
            return
        yield slots
        return
    # A midpoint lag has Re(a)-Im(a)=Re(h_mid); each overlapping pair has a free Gaussian lag.
    for digits in product(
        range(-energy, energy + 1), repeat=1 + 2 * (width - midpoint)
    ):
        values = slots.copy()
        a = digits[0]
        values[midpoint] = a + I * (a - folded[midpoint].as_real_imag()[0])
        for k in range(midpoint + 1, width + 1):
            offset = 1 + 2 * (k - midpoint - 1)
            high = sp.Integer(digits[offset]) + I * digits[offset + 1]
            values[k] = high
            values[m - k] = folded[m - k] + I * sp.conjugate(high)
        if all(int(sp.expand(z * sp.conjugate(z))) <= energy**2 for z in values[1:]):
            yield values


def native_value(word, omega, p):
    return sum(a * pow(omega, j, p) for j, a in enumerate(word)) % p


def lift(h, p, omega, width):
    n = len(h)
    if native_value(h, omega, p):
        return None
    seen = set()
    for s in range(1, 2 * n, 2):
        view = automorphism(h, s)
        if view in seen:
            continue
        seen.add(view)
        for profile in unfold(view, width):
            coeffs = factor_profile(profile)
            if coeffs is None:
                continue
            word = automorphism(gaussian_slots_to_word(coeffs, n), pow(s, -1, 2 * n))
            assert physical_profile(word) == h
            if native_value(word, omega, p):
                word = automorphism(word, -1)
            assert native_value(word, omega, p) == 0 and physical_profile(word) == h
            return word
    return None


def profile_from_lags(n, energy, lags):
    assert len(lags) == n // 2 - 1
    return (energy, *lags, 0, *[-a for a in reversed(lags)])


def replay():
    # Construct the norm candidates afresh. Factor each at increasing paired width.
    for n, p, omega, bound, modulus in [(8, 337, 191, 6, 11), (16, 1153, 194, 4, 97)]:
        for e, rows, _ in profile_grades(n, p, omega, bound, modulus, 2):
            if e < bound:
                assert not rows
                continue
            hits = []
            for i, row in enumerate(rows):
                h = profile_from_lags(n, e, row)
                for width in range(n // 4 + 1):
                    word = lift(h, p, omega, width)
                    if word:
                        hits.append((i, width, word))
                        break
            assert len(hits) == 1
            print(
                f"n={n}, p={p}, q={e}, priced {len(rows)} profiles; (profile index, width, word)={hits[0]}"
            )

    # N(2-X)=65537 is prime. Every norm factor has four complete antipodal pairs.
    c = [sp.expand((1 + I) * x) for x in (2, 1, 1, -1)]
    h = physical_profile(gaussian_slots_to_word(c, 16))
    assert lift(h, 65537, 2, 3) is not None
    print("n=16, p=65537, paired width 3; every norm factor has four antipodal pairs")

    # Prescribed native norm of energy 21. The selector receives only h,p,omega,width.
    c = [1, 1 - I, 1 + I, 1 + I, 1 - I, 1 + I, -1 - I, -1 - I, -1 + I, -1 - I, 1 + I]
    native = gaussian_slots_to_word(c, 64)
    assert native_value(native, 49840, 65921) == 0
    h = physical_profile(native)
    recovered = lift(h, 65921, 49840, 10)
    assert recovered and sum(x * x for x in recovered) == 21
    print("n=64, p=65921, prescribed q=21 native word recovered at paired width 10")

    # Exhaust all binary real/imaginary digits in two consecutive Gaussian slots, including nonprimitive factors.
    gs = [sp.Integer(a) + I * b for a, b in product(range(-1, 2), repeat=2)]
    for u, v in product(gs, repeat=2):
        if u or v:
            h = ordinary_profile([u, v])
            g = factor_profile(h)
            assert g is not None
            assert ordinary_profile(g) == (h if h[-1] else h[:1])
    for c in ([1, 2, 1], [1 + I, 2 * I, 1 - I], [1, 1 + I, 1]):
        h = ordinary_profile(list(map(sp.sympify, c)))
        assert ordinary_profile(factor_profile(h)) == h
    assert factor_profile([3]) is None and factor_profile([1, 1]) is None
    print("Gaussian contents, reciprocal factors and nonreal lags checked")


if __name__ == "__main__":
    replay()
