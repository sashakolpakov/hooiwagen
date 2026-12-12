"""Run with python3 verify.py. All calculations are deterministic."""

from itertools import product
from math import factorial, isqrt


# Quaternion (a,b) denotes the matrix with top row a,b and bottom row -bar(b),bar(a).
# Coefficients in this section are in (Z/2^30)[X]/(X^4+1).
N, MOD = 4, 2**30
ZERO = (0,) * N
ONE = (1, 0, 0, 0)
I = (0, 0, 1, 0)
ID = (ONE, ZERO)


def mono(j):
    return tuple(int(k == j) for k in range(N))


def add(a, b):
    return tuple((x + y) % MOD for x, y in zip(a, b))


def scale(a, k):
    return tuple(x * k % MOD for x in a)


def bar(a):
    return (a[0],) + tuple(-x % MOD for x in a[:0:-1])


def mul(a, b):
    c = [0] * N
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            c[(j + k) % N] += x*y if j + k < N else -x*y
    return tuple(x % MOD for x in c)


def qm(u, v):
    a, b = u
    c, d = v
    return add(mul(a, c), scale(mul(b, bar(d)), -1)), add(mul(a, d), mul(b, bar(c)))


def adj(u):
    return bar(u[0]), scale(u[1], -1)


def unit(a, b, den):
    v = scale(a, pow(den, -1, MOD)), scale(b, pow(den, -1, MOD))
    assert qm(v, adj(v)) == ID
    return v


def congruent(u, v, bits):
    return all((x-y) % (1 << bits) == 0 for a, b in zip(u, v) for x, y in zip(a, b))


def mixed(z, t):
    # |1+t²z|²+|t(1-z)|²=(1+t²)² for monomial z.
    a, b = add(ONE, scale(z, t*t)), scale(add(ONE, scale(z, -1)), t)
    return qm(unit(a, b, 1+t*t), adj(unit(bar(a), b, 1+t*t)))


def gates():
    # Powers are evaluated by squaring; sizes count the uncompressed five-gate words.
    entries = [(unit(add(scale(ONE, -3), scale(I, 4)), ZERO, 5), 1)]
    entries += [(mixed(mono(j), 2), 2) for j in range(1, N//2)]
    entries += [(unit(scale(ONE, -3), scale(mono(j), 4), 5), 1) for j in range(N)]
    return entries


def clear(target, bits):
    assert congruent(target, ID, 2)
    acc, entries, length, used = ID, gates(), 0, [0] * (N + N//2)
    for k in range(2, bits):
        a, b = qm(target, adj(acc))
        digits = [(a[N//2] >> k) & 1]
        digits += [(a[j] >> k) & 1 for j in range(1, N//2)]
        digits += [(x >> k) & 1 for x in b]
        for j, (on, (g, size)) in enumerate(zip(digits, entries)):
            if on:
                acc = qm(g, acc)
                length += size
                used[j] += 1
        assert congruent(acc, target, k+1)
        entries = [(qm(g, g), size*2) for g, size in entries]
    return acc, length, used


def exp_lie(x, depth, bits):
    out, power = ID, ID
    k = 1
    while (depth-1)*k+1 < bits:
        power = qm(power, x)
        f = factorial(k)
        twos = (f & -f).bit_length()-1
        coeff = 2**(depth*k-twos) * pow(f >> twos, -1, MOD)
        out = tuple(add(a, scale(b, coeff)) for a, b in zip(out, power))
        k += 1
    assert congruent(qm(out, adj(out)), ID, bits)
    return out


def synthesis():
    x = mono(1)
    # Target built entirely with odd denominators 37 and 17, independently of the gate bank.
    target = qm(mixed(x, 6), qm(unit(add(scale(ONE, -15), scale(I, 8)), ZERO, 17),
                                  unit(scale(ONE, -15), scale(x, 8), 17)))
    assert not congruent(target, ID, 3)
    t, left, right = 16, 7, 8
    stop = t+min(left, right)-2
    coarse, base_length, used = clear(target, t)
    assert used[1] and all(used) and not congruent(coarse, target, t+1)
    a, b = qm(target, adj(coarse))
    small = 1 << (stop-t)
    digit = lambda c: (c >> t) % small
    d = (0, digit(a[1]), digit(a[2]), digit(a[1]))
    b = tuple(digit(c) for c in b)
    assert any(d) and any(b)
    brackets = [((ZERO, ONE), (ZERO, d)), ((I, ZERO), (ZERO, scale(mul(I, b), -1)))]
    acc, length = coarse, base_length
    for x, y in brackets:
        u, lu, _ = clear(exp_lie(x, left, t), t)
        v, lv, _ = clear(exp_lie(y, right, t), t)
        acc = qm(qm(qm(qm(u, v), adj(u)), adj(v)), acc)
        length += 2*(lu+lv)
    assert congruent(acc, target, stop)
    print(f"n=4 base through 2^{t}: digit uses {used}, literal gate length {base_length}")
    print(f"balanced depths {left},{right}: two nonzero brackets, verified through 2^{stop}, literal gate length {length}")


# Independent exact Gaussian graph enumeration with no quaternion reduction modulo 2^30.
def graph_ball(slope, cap, condition):
    r = isqrt(cap)
    words = []
    for x, y in product(range(-r, r+1), repeat=2):
        if x*x+y*y > cap:
            continue
        c, d = slope
        p, q = c*x-d*y, d*x+c*y
        for z in range(-r+(p+r) % 16, r+1, 16):
            for w in range(-r+(q+r) % 16, r+1, 16):
                grade = x*x+y*y+z*z+w*w
                if 0 < grade <= cap and condition(x, y, z, w):
                    words.append((grade, (x, y, z, w)))
    best = min(grade for grade, _ in words)
    return best, {word for g, word in words if g == best}


def graphs():
    # V=A/5 with A=[-3,4;-4,-3]. On graph(1+2i) the new slope is 9+2i mod 16.
    for x, y in product(range(16), repeat=2):
        z, w = x-2*y, 2*x+y
        c, d, e, f = -3*x+4*z, -3*y+4*w, -4*x-3*z, -4*y-3*w
        assert (e-9*c+2*d) % 16 == (f-2*c-9*d) % 16 == 0
    free = lambda *v: True
    base, _ = graph_ball((1, 2), 6, free)
    score, wins = graph_ball((9, 2), 256, free)

    def guard(x, y, z, w):
        return all(h % 25 == 0 for h in (-3*x+4*z, -3*y+4*w, -4*x-3*z, -4*y-3*w))

    scaled, preimages = graph_ball((1, 2), 25*score, guard)
    transported = {(-3*x-4*z, -3*y-4*w, 4*x-3*z, 4*y-3*w) for x, y, z, w in wins}
    assert scaled == 25*score and preimages == transported
    print(f"n=2 Q=16: reference min {base}, target min {score} ({len(wins)} words), "
          f"5-primary guarded min {scaled} ({len(preimages)} words); full shells agree under A*")


if __name__ == "__main__":
    synthesis()
    graphs()
