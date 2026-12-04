"""Replay the affine conductor targets with integer arithmetic."""

from itertools import combinations, product
from math import isqrt


def value(word, root, modulus):
    result = 0
    for digit in reversed(word):
        result = (root * result + digit) % modulus
    return result


def energy(word):
    return sum(x * x for x in word)


def recover_child(a, s, h, modulus, odd_path):
    target = (-a * pow(s, h - 1, modulus) if odd_path else -1) % modulus
    if h == 1:
        result = [target if 2 * target <= modulus else target - modulus]
    else:
        active = recover_child(a, s * s, h // 2, modulus, odd_path)
        result = [0] * h
        result[int(odd_path) :: 2] = active
    assert value(result, s, modulus) == target
    assert energy(result) == (a * a if odd_path else 1)
    return result


def solve_base(a, n):
    modulus = a**n + 1
    m = n // 2
    shift = [1] + [0] * (m - 2) + [a * a - 2 * a]
    assert value(shift, a * a, modulus) == 2 * pow(a, -1, modulus) % modulus
    left = recover_child(a, a * a, m, modulus, False)
    right = recover_child(a, a * a, m, modulus, True)
    reflected = [u - v for u, v in zip(shift, right)]
    f = [x for pair in zip(left, right) for x in pair]
    g = [x for pair in zip(left, reflected) for x in pair]
    assert value(f, a, modulus) == value(g, a, modulus) == 0
    assert f != g and energy(f) == a * a + 1
    assert energy(g) == (a * a - a) ** 2 + 2
    if modulus % 2 == 0:
        second = (pow(a, -1, modulus) + modulus // 2) % modulus
        assert 2 * second % modulus == value(shift, a * a, modulus)
        assert second != value(right, a * a, modulus)
    return f, g


def small_base_check(a):
    n = 4
    modulus = a**n + 1
    f, g = solve_base(a, n)
    cap = energy(f)
    digits = range(-isqrt(cap), isqrt(cap) + 1)
    native = [
        x
        for x in product(digits, repeat=n)
        if 0 < energy(x) <= cap and value(x, a, modulus) == 0
    ]
    assert len(native) == 2 * n and all(energy(x) == cap for x in native)
    closest = energy(g)
    for x in native:
        left, right = x[::2], x[1::2]
        radius = isqrt(closest - energy(left))
        for other in product(range(-radius, radius + 1), repeat=2):
            if right == other or value(other, a * a, modulus) != value(
                right, a * a, modulus
            ):
                continue
            assert energy(left) + energy(other) >= closest


def small_signed_shell(dimension, cap):
    # Through three the possible nonzero digits are signed units.
    for e in range(1, cap + 1):
        for sites in combinations(range(dimension), e):
            for signs in product((-1, 1), repeat=e):
                yield tuple(zip(sites, signs))


def native_doubled_target():
    n, p, root = 64, 67073, 1266
    powers = [pow(root, 2 * j, p) for j in range(n // 2)]
    right_target = pow(root, -1, p)
    shift_target = 2 * right_target % p
    hits = {right_target: [], shift_target: []}
    for word in small_signed_shell(len(powers), 3):
        residue = sum(powers[i] * v for i, v in word) % p
        if residue in hits:
            hits[residue].append(word)
    assert hits[shift_target] == [((2, 1), (17, 1), (26, 1))]
    assert hits[right_target] == [((1, 1), (11, 1), (20, 1))]
    shift = dict(hits[shift_target][0])
    b = dict(hits[right_target][0])
    f = [-1] + [0] * (n - 1)
    g = f.copy()
    for j in range(n // 2):
        f[2 * j + 1] = b.get(j, 0)
        g[2 * j + 1] = shift.get(j, 0) - b.get(j, 0)
    assert value(f, root, p) == value(g, root, p) == 0
    assert (energy(f), energy(g)) == (4, 7)

    odd_sites = tuple(shift)
    other_sites = tuple(j for j in range(n // 2) if j not in shift)
    centered = []
    checked = 0
    for odd in product((-3, -1, 1, 3), repeat=len(odd_sites)):
        e = energy(odd)
        for k in range((15 - e) // 4 + 1):
            for sites in combinations(other_sites, k):
                for even in product((-2, 2), repeat=k):
                    checked += 1
                    discrepancy = dict(zip(odd_sites, odd))
                    discrepancy.update(zip(sites, even))
                    if sum(powers[j] * v for j, v in discrepancy.items()) % p == 0:
                        centered.append(discrepancy)
    delta = {j: 2 * b.get(j, 0) - shift.get(j, 0) for j in set(b) | set(shift)}
    assert checked == 248736 and len(centered) == 2
    assert delta in centered and {j: -v for j, v in delta.items()} in centered
    assert energy(delta.values()) == 15
    original_powers = [pow(root, j, p) for j in range(n)]
    lower_checked = 0
    for word in small_signed_shell(n, 3):
        lower_checked += 1
        assert sum(original_powers[i] * v for i, v in word) % p != 0
    assert lower_checked == 341504
    print(
        "p=67073: child costs 1,3; reflected cost 7; "
        "centered cost 15/4 at two lifts; 341504 lower words excluded"
    )


if __name__ == "__main__":
    for base in (2, 3, 4, 5):
        small_base_check(base)
    for base in (2, 3, 4, 17, 96, 2**40 + 1):
        for degree in (4, 8, 16, 64, 128):
            solve_base(base, degree)
    print(
        "30 growing-base inputs passed; all minima and distinct affine partners "
        "through the least partner cost checked independently at degree 4, bases 2..5"
    )
    native_doubled_target()
