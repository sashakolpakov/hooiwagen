from math import isqrt


def physical_shell(n, p, omega, cap):
    weights = [pow(omega, j, p) for j in range(n)]
    native = [0] * (cap + 1)
    ambient = [0] * (cap + 1)

    def visit(j, energy, syndrome):
        if j == n:
            ambient[energy] += 1
            native[energy] += syndrome == 0
            return
        radius = isqrt(cap - energy)
        for x in range(-radius, radius + 1):
            visit(j + 1, energy + x*x, (syndrome + x*weights[j]) % p)

    visit(0, 0, 0)
    mu = next(k for k in range(1, cap + 1) if native[k])
    return mu, native[mu], ambient[mu]


def rank_mod(rows, prime):
    rows = [row.copy() for row in rows]
    rank = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][j] % prime), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][j], -1, prime)
        for i in range(rank + 1, len(rows)):
            scale = rows[i][j] * inv % prime
            rows[i] = [(x - scale*y) % prime for x, y in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def return_rank(n, p, omega, prime=1000003):
    subgroup = {pow(omega, j, p) for j in range(2*n)}
    assert len(subgroup) == 2*n and pow(omega, n, p) == p - 1
    orbit = {0: 0}
    reps = [0]
    for a in range(1, p):
        if a not in orbit:
            label = len(reps)
            reps.append(a)
            orbit.update((a*h % p, label) for h in subgroup)
    dim = len(reps)
    transition = [[0] * dim for _ in reps]
    for i, a in enumerate(reps):
        for h in subgroup:
            transition[i][orbit[(a-h) % p]] += 1

    state = [1] + [0] * (dim - 1)
    moments = []
    for _ in range(2*dim - 1):
        moments.append(state[0])
        state = [sum(a*b for a, b in zip(row, state)) % prime for row in transition]
    hankel = [moments[i:i+dim] for i in range(dim)]
    rank = rank_mod(hankel, prime)
    assert rank == dim == 1 + (p-1)//(2*n)
    return rank


if __name__ == "__main__":
    n = 8
    for p, omega, expected in [(257, 249, (5, 16)), (449, 349, (7, 32))]:
        assert all(p % d for d in range(2, isqrt(p) + 1))
        mu, shell, ambient = physical_shell(n, p, omega, expected[0])
        assert (mu, shell) == expected
        rank = return_rank(n, p, omega)
        print(f"n={n} p={p} bits={p.bit_length()} mu={mu} "
              f"native_shell={shell}/{ambient} return_Hankel_rank={rank}")
