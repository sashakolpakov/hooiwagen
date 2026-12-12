"""Acquire a rational native binomial, then price its affine child labels."""

from itertools import product
from math import gcd, isqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def slope(n, p, omega):
    u, v = (p, 0), (omega, 1)
    while True:
        if dot(v, v) < dot(u, u):
            u, v = v, u
        square, cross = dot(u, u), dot(u, v)
        if 2 * abs(cross) <= square:
            break
        k = (2 * cross + square) // (2 * square)
        v = tuple(y - k * x for x, y in zip(u, v))
    choices = []
    for i, j in product((-1, 0, 1), repeat=2):
        a, b = i * u[0] + j * v[0], i * u[1] + j * v[1]
        if b > 0 and a != 0:
            choices.append((a**n + b**n, a, b))
    modulus, a, b = min(choices)
    assert (a - omega * b) % p == 0 and gcd(a, b) == 1 and modulus % p == 0
    return a, b, modulus // p


def evaluate(word, root, p):
    return sum(x * pow(root, j, p) for j, x in enumerate(word)) % p


def select_children(n, a, b, p, target, nonzero):
    """Return one minimizing pair of child labels and both physical nonzero flags."""
    modulus = a**n + b**n
    root = a * pow(b, -1, p) % p
    eta = root * root % p
    height = max(abs(a), abs(b))
    bound = a * a + b * b if target == 0 and nonzero else n * height**2
    limit = isqrt(n * bound * modulus**2 // height**2)
    powers = [a ** (n - 1 - j) * b**j for j in range(n)]
    best = None
    transitions = 0
    for j in range(modulus // p):
        representative = target + j * p
        digits = []
        for value in powers:
            residue = representative * value % modulus
            start = residue - ((residue + limit) // modulus) * modulus
            digits.append(range(start, limit + 1, modulus))
        # One edge per physical digit.  The closing edge carries the plus sign
        # of the negacyclic wrap.  Next levels eliminate the odd boundary of
        # each adjacent pair of arcs by an exact minimum at fixed endpoints.
        arcs = []
        for i in range(1, n + 1):
            table = {}
            for previous in digits[i - 1]:
                for current in digits[i % n]:
                    transitions += 1
                    numerator = (
                        a * current + b * previous
                        if i == n
                        else a * current - b * previous
                    )
                    physical, rem = divmod(numerator, modulus)
                    assert rem == 0
                    cost = physical * physical
                    if cost <= bound:
                        flag = (1 << (i % 2)) if physical else 0
                        label = physical * pow(eta, i // 2, p) % p if i % 2 else 0
                        table[previous, current, flag] = cost, label
            arcs.append(table)
        while len(arcs) > 1:
            reduced = []
            for left_arc, right_arc in zip(arcs[::2], arcs[1::2]):
                by_middle = {}
                for (middle, end, flag), value in right_arc.items():
                    by_middle.setdefault(middle, []).append((end, flag, value))
                joint = {}
                for (start, middle, flag), (cost, label) in left_arc.items():
                    for end, other_flag, (other_cost, other_label) in by_middle.get(
                        middle, ()
                    ):
                        transitions += 1
                        total = cost + other_cost
                        if total > bound:
                            continue
                        key = start, end, flag | other_flag
                        candidate = total, (label + other_label) % p
                        if key not in joint or candidate < joint[key]:
                            joint[key] = candidate
                reduced.append(joint)
            arcs = reduced
        for (start, end, flags), (total, odd_label) in arcs[0].items():
            if start == end and (flags or not nonzero):
                candidate = total, odd_label, flags
                if best is None or candidate < best:
                    best = candidate
    assert best is not None
    total, odd_label, flags = best
    return total, (target - root * odd_label) % p, odd_label, flags, transitions


def tower(n, a, b, p, target, nonzero, steps):
    if target == 0 and not nonzero:
        return (0,) * n
    if n == 1:
        centered = (target + p // 2) % p - p // 2
        return (centered if centered or not nonzero else p,)
    total, left, right, flags, transitions = select_children(
        n, a, b, p, target, nonzero
    )
    steps.append((n, left, right, total, transitions))
    even = tower(n // 2, a * a, b * b, p, left, bool(flags & 1), steps)
    odd = tower(n // 2, a * a, b * b, p, right, bool(flags & 2), steps)
    word = tuple(x for pair in zip(even, odd) for x in pair)
    assert dot(word, word) == total and evaluate(word, a * pow(b, -1, p), p) == target
    return word


def wrapped_oracle(n, p, omega):
    """Independent finite oracle for every target, allowing zero only at zero."""
    table = {(0, False): 0}
    for j in range(n):
        updated = {}
        for (key, used), current in table.items():
            # Minimum-cost representative of each digit modulo odd p; for the
            # prohibited zero case also include the cheapest nonzero zero residue.
            for x in range(-(p // 2), p // 2 + 1):
                entry = (key + x * pow(omega, j, p)) % p, used or x != 0
                value = current + x * x
                updated[entry] = min(updated.get(entry, value), value)
            entry = key, True
            cost = current + p * p
            updated[entry] = min(updated.get(entry, cost), cost)
        table = updated
    return table


def dense_targets(n, p, root, target, digit, spike):
    """Select the half-coset child targets before calling either child."""
    if n == 1:
        lift = (target + p // 2) % p - p // 2
        assert lift == digit + spike
        return (lift,)
    eta = root * root % p
    right = digit * sum(pow(eta, j, p) for j in range(n // 2)) % p
    left = (target - root * right) % p
    assert left == (right + spike) % p
    even = dense_targets(n // 2, p, eta, left, digit, spike)
    odd = dense_targets(n // 2, p, eta, right, digit, 0)
    return tuple(x for pair in zip(even, odd) for x in pair)


def main():
    for n, p, omega in ((4, 41, 3), (4, 113, 69), (4, 353, 237), (4, 41, 38)):
        a, b, h = slope(n, p, omega)
        word = tower(n, a, b, p, 0, True, steps := [])
        oracle = wrapped_oracle(n, p, omega)
        assert dot(word, word) == oracle[0, True]
        targets = range(p) if p <= 113 else (0, 1, 2, p // 2, p - 1)
        for t in targets:
            f = tower(n, a, b, p, t, False, [])
            assert dot(f, f) == (oracle[t, True] if t else 0)
        print(
            f"n={n} p={p} omega={omega}: slope {(a, b)}, index {h}, cost {dot(word, word)}, "
            f"first targets {steps[0][1:3]}, priced affine checks {len(targets)}"
        )

    # FLINT's rigorous primality check is used only to certify the large fixture.
    from flint import fmpz

    n, p = 8, 26959949881026906405397016763800926787135473698476742690306898724801
    omega = 18113716324745677137745252045165004344535572727423565212333813925165
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    a, b, h = slope(n, p, omega)
    assert (a, b, h) == (268435461, 268435459, 2)
    f = tower(n, a, b, p, 0, True, steps := [])
    closed = dense_targets(n, p, omega, 0, (a - b) // 2, b)
    assert closed == (b + 1,) + (1,) * (n - 1)
    assert evaluate(closed, omega, p) == 0 and dot(closed, closed) == dot(f, f)
    print(
        f"n={n} prime bits={p.bit_length()}: acquired {(a, b)}, cofactor {h}, "
        f"dense minimum {dot(f, f)}, binomial cost {a * a + b * b}, "
        f"total cycle transitions {sum(s[-1] for s in steps)}"
    )


if __name__ == "__main__":
    main()
