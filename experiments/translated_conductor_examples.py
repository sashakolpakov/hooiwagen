"""Translated conductor intersections in the ordinary coefficient metric."""

from itertools import count
from math import isqrt


def energy(word):
    return sum(value * value for value in word)


def evaluate(word, root, modulus):
    value = 0
    for digit in reversed(word):
        value = (value * root + digit) % modulus
    return value


def centered(residue, modulus):
    return (residue + modulus // 2) % modulus - modulus // 2


def shell(dimension, grade):
    if dimension == 0:
        if grade == 0:
            yield ()
        return
    bound = isqrt(grade)
    for first in range(-bound, bound + 1):
        for tail in shell(dimension - 1, grade - first * first):
            yield (first,) + tail


def closest_words(dimension, root, modulus, target, half_center=False):
    """Solve the small affine CVPs; at the half center grades are scaled by 4."""
    for grade in count():
        winners = []
        for word in shell(dimension, grade):
            if half_center:
                if word[0] % 2 != 1 or any(digit % 2 for digit in word[1:]):
                    continue
                # The enumerated word is 2b-1 in the physical coefficient basis.
                word = ((word[0] + 1) // 2,) + tuple(digit // 2 for digit in word[1:])
            if evaluate(word, root, modulus) == target:
                winners.append(word)
        if winners:
            return grade, winners


def join(even, odd):
    return tuple(digit for pair in zip(even, odd) for digit in pair)


def reflect(word):
    # A(x) = sigma(x) + X, with sigma(X) = -X.
    return tuple(digit if j % 2 == 0 else int(j == 1) - digit
                 for j, digit in enumerate(word))


def child_targets(root, modulus):
    half = pow(2, -1, modulus)
    return -root * half % modulus, half


def small_native(n, p, root):
    assert pow(root, n, p) == p - 1
    eta = root * root % p
    target_even, target_odd = child_targets(root, p)
    assert target_odd != 0  # zero is outside the affine intersection
    qe, even = closest_words(n // 2, eta, p, target_even)
    qo, odd = closest_words(n // 2, eta, p, target_odd)
    qc, odd_centered = closest_words(n // 2, eta, p, target_odd, half_center=True)
    lifted = {join(a, b) for a in even for b in odd}
    centered_lifts = {join(a, b) for a in even for b in odd_centered}
    assert lifted <= centered_lifts
    assert {reflect(f) for f in lifted} == centered_lifts - lifted
    for f in lifted:
        g = reflect(f)
        assert reflect(g) == f and energy(g) == energy(f) + 1
        assert evaluate(f, root, p) == evaluate(g, root, p) == 0
    # Independent original-ball audit. The search bound is the obtained cost.
    ambient_counts = []
    native_counts = []
    for grade in range(1, qe + qo + 1):
        ambient = list(shell(n, grade))
        ambient_counts.append(len(ambient))
        native_counts.append(sum(evaluate(x, root, p) == 0 for x in ambient))
    assert not any(native_counts[:-1]) and native_counts[-1] > 0
    print(f"n={n} p={p} omega={root}: targets {(target_even, target_odd)}, "
          f"child costs {(qe, qo)}, 4*centered odd cost {qc}, "
          f"affine minimizing lifts {len(lifted)}")
    print(f"  original grades: ambient {ambient_counts}, native {native_counts}")
    print(f"  one lifted pair: {min(lifted)}, {reflect(min(lifted))}")


def follow_axis(dimension, base, modulus, target, odd):
    """Intersect each affine CVP class with its reflected class, fixing one axis."""
    if dimension == 1:
        return (centered(target, modulus),)
    if odd:
        target = target * pow(base, -1, modulus) % modulus
    child = follow_axis(dimension // 2, base * base % modulus, modulus, target, odd)
    zeros = (0,) * len(child)
    return join(zeros, child) if odd else join(child, zeros)


def fermat_index(n):
    modulus = 2**n + 1
    target_even, target_odd = child_targets(2, modulus)
    a = follow_axis(n // 2, 4, modulus, target_even, odd=False)
    b = follow_axis(n // 2, 4, modulus, target_odd, odd=True)
    assert evaluate(a, 4, modulus) == target_even and evaluate(b, 4, modulus) == target_odd
    f = join(a, b)
    g = reflect(f)
    assert f == (-1,) + (0,) * (n - 2) + (-2,)
    assert energy(f) == 5 and energy(g) == 6
    assert evaluate(f, 2, modulus) == evaluate(g, 2, modulus) == 0
    print(f"n={n} N=2^{n}+1: half-degree steps per nonzero path "
          f"{(n // 2).bit_length()-1}, original costs {(energy(f), energy(g))}")


if __name__ == "__main__":
    small_native(4, 17, 2)
    small_native(8, 17, 3)
    for degree in (4, 8, 16, 32, 64, 128):
        fermat_index(degree)
