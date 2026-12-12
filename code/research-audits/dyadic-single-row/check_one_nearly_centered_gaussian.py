"""Check CM Taylor peeling from a single displaced Gaussian on the square lattice."""
from math import factorial
import mpmath as mp


def recover_linear_polynomial(s, value):
    candidates = []
    for linear in range(-1000, 1001):
        constant = int(mp.nint(value - linear * s))
        if abs(value - constant - linear * s) < mp.mpf(2) ** -110:
            candidates.append((constant, linear))
    assert len(candidates) == 1, candidates
    return candidates[0]


def check_one_value():
    mp.mp.dps = 220
    y = mp.mpf(17) / 16
    z = mp.mpf(2) ** -90
    w = 2 * mp.pi * mp.j * z
    q = mp.exp(-mp.pi * y)
    theta2, theta3, theta4 = (mp.jtheta(j, 0, q) for j in (2, 3, 4))
    phi = theta4 ** 4 - theta2 ** 4
    s = (theta2 * theta4) ** 4 / (16 * theta3 ** 8)
    e2 = 1 - 24 * sum(h * q ** (2 * h) / (1 - q ** (2 * h)) for h in range(1, 180))
    # Direct positive sum on the original lattice at reciprocal time, split into coordinates.
    direction = [1, 2, 0, 0]
    k = sum(a * a for a in direction)
    positive = mp.fprod(sum(mp.exp(-mp.pi * (x - z * a) ** 2 / y)
                            for x in range(-20, 21)) for a in direction)
    corrected = y ** -2 * positive * mp.exp(-k * e2 * w ** 2 / 24)
    partial = mp.mpf(0)
    result = []
    for j in (0, 2, 4):
        sign_fix = phi if j % 4 == 2 else 1
        weight_dimension = 4 + 2 * j + 4 * int(j % 4 == 2)
        scale = 24 ** (j // 2) * sign_fix
        coefficient = mp.re((corrected - partial) * factorial(j) / w ** j)
        normalized = scale * coefficient / theta3 ** weight_dimension
        if j == 0:
            polynomial = (int(mp.nint(normalized)), 0)
        else:
            polynomial = recover_linear_polynomial(s, normalized)
        result.append(polynomial)
        exact_at_tau = theta3 ** weight_dimension * (polynomial[0] + s * polynomial[1]) / scale
        partial += exact_at_tau * w ** j / factorial(j)
    assert result == [(1, 0), (-10, 640), (300, 384)]
    return result


def check_word():
    coarse = [2, 5, 3, 1]
    code = [1, 3, 9, 27]
    degree = 14
    radix = 2 ** 128
    packed = [radix * a + b for a, b in zip(coarse, code)]
    even_moment = lambda j: 2 * sum(t ** j for t in packed)
    def leading_digits(j):
        value = even_moment(j)
        leading = (value + radix ** j // 2) // radix ** j
        subleading = (value - leading * radix ** j + radix ** (j - 1) // 2) // radix ** (j - 1)
        assert subleading % j == 0
        return leading, subleading // j
    current, mixed = leading_digits(degree)
    previous, _ = leading_digits(degree - 2)
    # Exact comparison of mixed / sqrt(current * previous) with 3 +/- 1/4.
    assert (11 ** 2 * current * previous < 16 * mixed ** 2 <
            13 ** 2 * current * previous and mixed > 0)
    return [0, 1, 0, 0]


if __name__ == "__main__":
    print("Taylor polynomials:", check_one_value())
    print("Recovered signed word:", check_word())
