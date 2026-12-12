"""Run python3 -B experiments/periodic_cost_trellis.py (standard library)."""

from math import isqrt, lcm

from cyclic_syndrome_transform import linear_update


def translate(state, digit, col, p, k):
    a, b = col
    return (state % p + digit*a) % p + p*((state//p + digit*b) % k)


def update(costs, col, p, k):
    """Minimize a digit square on each orbit of its syndrome increment."""
    size = p*k
    new, digits = [None]*size, [0]*size
    seen = bytearray(size)
    for first in range(size):
        if seen[first]:
            continue
        cycle, j = [], first
        while not seen[j]:
            seen[j] = 1
            cycle.append(j)
            j = translate(j, 1, col, p, k)
        old = [costs[j] for j in cycle]
        values, _, choices = linear_update(old, [1]*len(old), 0, 1)
        for j, val, choice in zip(cycle, values, choices):
            new[j], digits[j] = val, choice
    return new, digits


def run(costs, columns, p, k, keep):
    parents = []
    for col in columns:
        costs, digits = update(costs, col, p, k)
        if keep:
            parents.append(digits)
    return costs, parents


def unwind(state, parents, columns, p, k):
    rev = []
    for digits, col in zip(reversed(parents), reversed(columns)):
        digit = digits[state]
        rev.append(digit)
        state = translate(state, -digit, col, p, k)
    return state, list(reversed(rev))


def native(lifts, weights, n):
    m = len(weights)
    return tuple(sum(weights[i]*lifts[j*m+i] for i in range(m)) for j in range(n))


def solve(p, omega, n, weights):
    """Price all first-site witnesses, then reconstruct only the winning one."""
    assert weights[0] == 1 and pow(omega, n, p) == p-1
    mass = sum(w*w for w in weights)
    first = [(w, w) for w in weights]
    best, marker = [None]*p, [None]*p
    k, multiple = 1, 1
    while multiple*multiple <= p*p*mass:
        k += 1
        multiple = lcm(multiple, k)
        costs, _ = run([0]+[None]*(p*k-1), first, p, k, False)
        for j in range(p, p*k):  # second component nonzero
            r, cost = j % p, costs[j]
            if cost is not None and (best[r] is None or cost < best[r]):
                best[r], marker[r] = cost, (k, j)

    columns = [(w*pow(omega, j, p), 0) for j in range(1, n) for w in weights]
    final, history = run(best, columns, p, 1, True)
    residue, tail = unwind(0, history, columns, p, 1)
    winning_k, state = marker[residue]
    _, history = run([0]+[None]*(p*winning_k-1), first, p, winning_k, True)
    start, head = unwind(state, history, first, p, winning_k)
    z = native(head+tail, weights, n)
    assert start == 0 and z[0] % winning_k != 0
    assert sum(t*pow(omega, j, p) for j, t in enumerate(z)) % p == 0
    assert final[0] == sum(x*x for x in head+tail) <= p*p
    return final[0], z, k


def exact_shell(p, omega, n, weights, cap):
    """Exhaust the original integer tracks at the given energy, independently."""
    m = len(weights)
    z = [0]*n
    best, words = cap+1, set()

    def visit(i, cost):
        nonlocal best, words
        if i == m*n:
            if any(z) and sum(t*omega**j for j, t in enumerate(z)) % p == 0:
                if cost < best:
                    best, words = cost, set()
                words.add(tuple(z))
            return
        radius = isqrt(min(cap, best)-cost)
        if radius == 0:
            visit(m*n, cost)
            return
        j, w = i//m, weights[i % m]
        for x in range(-radius, radius+1):
            new_cost = cost+x*x
            if new_cost <= best:
                z[j] += w*x
                visit(i+1, new_cost)
                z[j] -= w*x

    visit(0, 0)
    return best, words


def check(p, omega, n, weights, cap, must_be_in_pR=False):
    optimum, witness, k = solve(p, omega, n, weights)
    actual, words = exact_shell(p, omega, n, weights, cap)
    assert optimum == actual and witness in words
    if must_be_in_pR:
        assert optimum == 5 and all(all(t % p == 0 for t in z) for z in words)
    print(f"p={p} n={n} tracks={len(weights)} marker ceiling={k} "
          f"minimum={optimum} distinct native minimizers={len(words)} "
          f"all in pR={all(all(t % p == 0 for t in z) for z in words)}")


if __name__ == "__main__":
    check(37, 6, 2, [1, 18], 5, True)
    check(17, 2, 4, [1, 20], 5)
    check(17, 2, 4, [1], 6)
    check(17, 2, 4, [1, 0, 2, -3, 2], 4)
    check(17, 2, 4, [1, 0, 1, -1, 18]*8, 2)
    check(5, 2, 2, [1, 2**120, 0, -(2**120)], 3)
