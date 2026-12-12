"""Construct native balanced words using phase agreements between four relative trace lanes."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_relative_mode_agreement import first_shell_audit
from synthetic_gaussian_pairing import reference_audit


def select(n, p, omega):
    d = n // 4
    eta = pow(omega, 4, p)
    phases = {pow(eta, i, p): i for i in range(2 * d)}
    assert len(phases) == 2 * d and pow(omega, n, p) == p - 1
    # A nonzero axis at cap four would give q(z)<=2 with native norm divisible by p.
    assert p * p > 2 ** d
    output = {}
    work = Counter()
    for (u, ui), (v, vi) in product(phases.items(), repeat=2):
        work['charts'] += 1
        cu = (omega + u) % p
        cv = omega ** 2 * (omega + v) % p
        assert cu and cv
        bi = phases.get(-cv * pow(cu, -1, p) % p)
        if bi is None:
            continue
        # b1=1 after a common signed E-rotation. Lanes a0,b0,a1,b1 are at sites 0,1,2,3 modulo 4.
        f = [0] * n
        for j, phase in enumerate((ui + bi, bi, vi, 0)):
            phase %= 2*d
            f[j + 4 * (phase % d)] = 1 if phase < d else -1
        assert evaluate(f, omega, p) == 0 and energy(f) == 4
        output[tuple(f)] = ui, vi, bi
        work['native outputs'] += 1
        work['equal-phase hits'] += int(ui == vi)
    return output, work


def signed_rotations(word, step):
    n = len(word)
    for _ in range(2*n // step):
        yield word
        word = tuple(-a for a in word[-step:]) + word[:-step]


def unit_ball_fixture():
    n, p, omega = 64, 120193, 83888
    found, work = select(n, p, omega)
    print('work', dict(work))
    for f, indices in sorted(found.items(), key=lambda kv: kv[1]):
        print('phase exponents and sparse word', indices, [(i, x) for i, x in enumerate(f) if x])
    checked, minima = first_shell_audit(n, p, omega)
    assert checked == 341504 and len(minima) == 128
    assert {v for u in found for v in signed_rotations(u, 4)} == minima
    assert len(found) == 4 and work['equal-phase hits'] == 0
    for f in minima:
        assert all(energy(f[j::4]) == 1 for j in range(4))
        a, b = f[::2], f[1::2]
        assert sum(a) % 2 == sum(b) % 2 == 0
        assert a not in set(signed_rotations(b, 1))
    print('audit', checked, 'nonzero words below four excluded,', len(minima), 'global minima recovered')


def gaussian_fixture():
    n, p, omega = 8, 9521, 6709
    eta = pow(omega, 4, p)
    phases = [pow(eta, j, p) for j in range(4)]
    assert eta * eta % p == p - 1
    rows = reduce_rows(native_basis(n, p, omega), .75)
    cap = min(map(energy, rows))
    budget = cap // 2
    bound = isqrt(budget)
    disk = []
    by_reading = defaultdict(list)
    for a, b in product(range(-bound, bound + 1), repeat=2):
        cost = a*a + b*b
        if cost <= budget:
            key = (a + eta*b) % p
            record = (a, b), cost, key
            disk.append(record)
            by_reading[key].append(record)
    found = {}
    work = Counter()
    for ui, vi in product(range(4), repeat=2):
        u, v = phases[ui], phases[vi]
        work['charts'] += 1
        assert (omega + u) % p and (omega + v) % p
        ratio = -omega**2 * (v + omega) * pow(u + omega, -1, p) % p
        for b1, cost1, key in disk:
            work['disk lookups'] += 1
            for b0, cost0, _ in by_reading.get(key * ratio % p, ()):
                work['matched pairs checked'] += 1
                if not (0 < cost0 + cost1 <= budget):
                    continue
                a0 = list(signed_rotations(b0, 1))[ui]
                a1 = list(signed_rotations(b1, 1))[vi]
                word = tuple(g[j] for j in range(2) for g in (a0, b0, a1, b1))
                assert energy(word) == 2*(cost0 + cost1) and not evaluate(word, omega, p)
                found[word] = ui, vi, b0, b1
    print('degree eight', 'cap', cap, 'disk', len(disk), 'work', dict(work))
    words, per_half = reference_audit(n, p, omega, cap)
    mu = min(map(energy, words))
    minima = {w for w in words if energy(w) == mu}
    assert cap == mu == 14 and len(minima) == 16 and len(found) == 8 and set(found) <= minima
    witness = (-2, -2, -1, 1, 1, 1, 1, -1)
    assert found[witness] == (0, 2, (-2, 1), (1, -1))
    print('witness', witness, 'phase exponents and Gaussian endpoints', found[witness])
    print('equal-phase hits', sum(u == v for u, v, _, _ in found.values()))
    print('audit', per_half, 'per physical half,', len(found), 'of', len(minima), 'global minima')


if __name__ == '__main__':
    unit_ball_fixture()
    gaussian_fixture()
