"""Exact two-reading test on a degree-four native prime ideal; standard Python."""

from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt


# Gaussian integers are represented by pairs.  eta=i and lambda=1-i.
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def residue(x, modulus):
    return tuple(c % modulus for c in x)


def divide_lambda(x):
    a, b = x
    assert (a - b) % 2 == 0
    return (a - b)//2, (a + b)//2


def order(x, cap):
    for j in range(cap):
        if (x[0] - x[1]) % 2:
            return j
        x = divide_lambda(x)
    return cap


def congruent(x, y, depth):
    return order(sub(x, y), depth) == depth


@lru_cache(None)
def lambda_power(j):
    if j == 0:
        return 1, 0
    return mul((1, -1), lambda_power(j - 1))


@lru_cache(None)
def square_classes(target, k):
    """B mod 2^k whose square has some lift to target mod 2^(2k)."""
    m = 2
    depth = 2*k*m
    val = order(target, depth)
    if val == depth:
        return ((0, 0),)
    if val % 2:
        return ()
    e = val//2
    t = k*m - e
    unit = target
    for _ in range(val):
        unit = divide_lambda(unit)
    roots = [(0, 0)]
    # In the unit range each child is already determined up to sign, even
    # at the single exceptional step through the dyadic ramification index.
    for j in range(1, min(t, m) + 1):
        roots = [choice for root in roots
                 for choice in (root, add(root, lambda_power(j - 1)))
                 if congruent(mul(choice, choice), unit, 2*j)]
    for j in range(m + 1, 2*t - m + 1):
        roots = [choice for root in roots
                 for choice in (root, add(root, lambda_power(j - 1)))
                 if congruent(mul(choice, choice), unit, j + m)]
    scale = lambda_power(e)
    answer = {residue(mul(scale, root), 2**k) for root in roots}
    assert len(answer) <= 2
    return tuple(sorted(answer))


def recover(z, z1, k):
    modulus = 2**(2*k)
    twice_a = residue(sub(sub(z1, z), (1, 0)), modulus)
    if any(c % 2 for c in twice_a):
        return ()
    a = tuple(c//2 for c in twice_a)
    target = residue(mul((0, -1), sub(mul(a, a), z)), modulus)
    low_a = residue(a, 2**k)
    return tuple((low_a[0], b[0], low_a[1], b[1])
                 for b in square_classes(target, k))


def brute_check_squares(k):
    modulus = 2**(2*k)
    classes = defaultdict(set)
    # Adding modulus/2 to a Gaussian coefficient preserves its square mod modulus.
    for b in product(range(modulus//2), repeat=2):
        classes[residue(mul(b, b), modulus)].add(residue(b, 2**k))
    for target in product(range(modulus), repeat=2):
        assert set(square_classes(target, k)) == classes.get(target, set())
    return sum(len(v) == 2 for v in classes.values())


def brute_check_pairs(k):
    modulus = 2**(2*k)
    low = 2**k
    labels = list(product(range(modulus), repeat=2))
    sources = list(product(range(modulus//2), repeat=2))
    fibers = defaultdict(set)
    for a, b in product(sources, repeat=2):
        z = residue(sub(mul(a, a), mul((0, 1), mul(b, b))), modulus)
        z1 = residue(add(z, (2*a[0] + 1, 2*a[1])), modulus)
        fibers[z, z1].add(residue((a[0], b[0], a[1], b[1]), low))
    for z, z1 in product(labels, repeat=2):
        assert set(recover(z, z1, k)) == fibers.get((z, z1), set())
    return len(fibers)


def disk(radius):
    return [(a, b) for a in range(-radius, radius + 1)
            for b in range(-isqrt(radius**2 - a*a), isqrt(radius**2 - a*a) + 1)]


def energy(x):
    return sum(c*c for c in x)


def native(x, p, omega):
    return sum(c*pow(omega, j, p) for j, c in enumerate(x)) % p == 0


def centered(a, p):
    return (a + p//2) % p - p//2


def run(p, omega):
    assert pow(omega, 4, p) == p - 1
    # Public axial relations X^j - (omega^j mod p) give an incumbent.
    cap = min(1 + centered(pow(omega, j, p), p)**2 for j in (1, 2, 3))
    lim = isqrt(cap)
    # N(x) is in the contracted Gaussian prime. N(x+1) need only be integral.
    # |N(x)| <= q(x), and q(x+1) <= cap+2 sqrt(cap)+1 (integer q).
    lower = [z for z in disk(cap) if (z[0] + z[1]*omega**2) % p == 0]
    shifted = disk(cap + isqrt(4*cap) + 1)
    print(f"p={p} omega={omega} incumbent={cap} acquired norms={len(lower)} "
          f"shifted norms={len(shifted)}")
    recovered = []
    for k in (1, 2, 3):
        mod = 2**(2*k)
        first = {residue(z, mod) for z in lower}
        second = {residue(z, mod) for z in shifted}
        classes = set()
        nonempty = two = 0
        for z, z1 in product(first, second):
            found = recover(z, z1, k)
            nonempty += bool(found)
            two += len(found) == 2
            classes.update(found)
        words = set()
        period = 2**k
        digits = [range(-lim + ((r + lim) % period), lim + 1, period)
                  for r in range(period)]
        for c in classes:
            for x in product(*(digits[r] for r in c)):
                if 0 < energy(x) <= cap and native(x, p, omega):
                    words.add(x)
        recovered.append(words)
        print(f"  k={k} read mod {mod} -> word mod {period}: "
              f"labels={len(first)}x{len(second)}, feasible pairs={nonempty}, "
              f"two-class pairs={two}, distinct word classes={len(classes)}")

    # Independent: enumerate the full physical integer box, not only read classes.
    direct = {x for x in product(range(-lim, lim + 1), repeat=4)
              if 0 < energy(x) <= cap and native(x, p, omega)}
    assert all(words == direct for words in recovered)
    counts = {q: sum(energy(x) == q for x in direct)
              for q in sorted({energy(x) for x in direct})}
    print(f"  complete nonzero grades={counts}, minimum={min(counts)}, "
          f"one witness={min(x for x in direct if energy(x) == min(counts))}")


if __name__ == "__main__":
    for k in (1, 2, 3):
        count = brute_check_squares(k)
        print(f"k={k} exhaustive square targets={2**(4*k)}, "
              f"targets with two lower residues={count}")
    for k in (1, 2):
        reached = brute_check_pairs(k)
        print(f"k={k} exhaustive paired targets={2**(8*k)}, "
              f"nonempty pairs={reached}")
    run(17, 2)
    run(41, 3)
