"""Check the two exceptional evaluations and all shortest ties at p=17."""
from itertools import product
from math import isqrt


def ball(n, budget):
    if n == 0:
        yield ()
        return
    for value in range(-isqrt(budget), isqrt(budget) + 1):
        for tail in ball(n - 1, budget - value * value):
            yield (value,) + tail


def evaluate(x, r, p):
    total = 0
    for c in reversed(x):
        total = (total * r + c) % p
    return total


def check_dyadic_orders():
    checked = 0
    for n, bits in [(2, 6), (4, 3)]:
        k = 2**bits
        roots = [tuple((sign if i == pos else 0) % k for i in range(n))
                 for pos in range(n) for sign in [-1, 1]]
        for word in product(range(k), repeat=n):
            if sum(word) % 2 == 0:
                continue
            power = word
            t = 0
            while power not in roots:
                answer = [0] * n
                for i, x in enumerate(power):
                    for j, y in enumerate(power):
                        pos = i+j
                        answer[pos % n] += (1 if pos < n else -1) * x * y
                power = tuple(x % k for x in answer)
                t += 1
                assert t <= bits + n.bit_length()
            prefix = max(s for s in range(bits + 1)
                         if any(all((a-b) % (1 << s) == 0 for a,b in zip(word,root))
                                for root in roots))
            if bits - t >= 2 or prefix >= 2:
                assert bits - t == prefix
            checked += 1
    print(f"verified dyadic projective-order prefix tests on {checked} units")


def check_swap_phases():
    trials = 0
    for n in [8, 16, 32]:
        s = 5 % (2 * n)
        while s != 1:
            sq = s * s % (2 * n)
            norm_exponent = 1
            term = sq
            while term != 1:
                norm_exponent = (norm_exponent + term) % (2 * n)
                term = term * sq % (2 * n)
            for a in range(2 * n):
                for b in range(2 * n):
                    wanted = (s - 1) * (a - b)
                    possible = any(((sq - 1) * e - wanted) % (2*n) == 0
                                   for e in range(2*n))
                    assert possible == ((a - b) % 2 == 0)
                    norm = (-wanted * norm_exponent) % (2 * n)
                    assert norm == (0 if possible else n)
                    trials += 1
            s = sq
    print(f"verified {trials} rephased Galois exchange tests")


def main():
    n, p, a = 4, 17, 2
    roots = [r for r in range(p) if pow(r, n, p) == p - 1]
    reciprocal = pow(a, -1, p)
    gaussian_sites = {r for r in roots if (1 - 4 * r**2) % p == 0}
    assert reciprocal in gaussian_sites and a not in gaussian_sites
    flipped_sites = (gaussian_sites - {reciprocal}) | {a}
    signs = {r: (-1 if r in flipped_sites else 1) for r in roots}
    assert all((signs[r] ** 2) % p == 1 for r in roots)
    assert all((signs[r] * signs[pow(r, -1, p)]) % p == p - 1 for r in roots)

    # Bin the second coordinates; the key evaluates the actual graph conditions.
    cap = 2 * p
    words = list(ball(n, cap))
    evaluations = {w: tuple(evaluate(w, r, p) for r in roots) for w in words}
    costs = {w: sum(x * x for x in w) for w in words}
    second = {}
    for w in words:
        second.setdefault((tuple(c % 2 for c in w), evaluations[w]), []).append(w)
    shell = []
    for x in words:
        wanted = tuple(b * signs[r] % p for r, b in zip(roots, evaluations[x]))
        for y in second.get((tuple(c % 2 for c in x), wanted), []):
            cost = costs[x] + costs[y]
            if 0 < cost <= cap:
                shell.append((cost, x, y))

    assert shell and all(cost == cap for cost, _, _ in shell)
    assert all(y == x or y == tuple(-v for v in x) for _, x, y in shell)
    assert len(shell) == 16
    assert all(x[1] or x[3] for _, x, _ in shell)
    print(f"n={n}, p={p}, negative Gaussian sites={sorted(gaussian_sites)}, "
          f"negative graph sites={sorted(flipped_sites)}, minimum={cap}, ties={len(shell)}")


if __name__ == "__main__":
    main()
    check_dyadic_orders()
    check_swap_phases()
