"""Exact arithmetic checks for the frozen proper-field projection panel."""
from pathlib import Path
import hashlib
import json
import time

from sympy import Matrix, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form

HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def power_at_least(value):
    return 1 << (value - 1).bit_length()


def multiply(f, g):
    n = len(f)
    out = [0] * n
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[(i + j) % n] += a * b * (-1 if i + j >= n else 1)
    return out


def matrix(f):
    n = len(f)
    columns = []
    for j in range(n):
        unit = [int(i == j) for i in range(n)]
        columns.append(Matrix(multiply(f, unit)))
    return Matrix.hstack(*columns)


def sigma(f, exponent):
    n = len(f)
    out = [0] * n
    for i, a in enumerate(f):
        j = (i * exponent) % (2 * n)
        out[j % n] += a * (-1 if j >= n else 1)
    return out


def norm(f):
    return sum(a * a for a in f)


def nearest_residue(value, residue):
    lower = value - (value - residue) % 4
    return min((lower, lower + 4), key=lambda a: (abs(value - a), a))


def case(n, k):
    scale = 1 << k
    B = scale * scale
    D = scale ** n
    C = 2 * n
    a = power_at_least(16 * C * (B + 2))
    bound = D * (1 + a + C) * (1 + a) * (B + 1)
    Q = power_at_least(max(bound + 1, 1 << (k + 1)))
    assert Q % (1 << (k + 1)) == 0 and Q > bound
    L = 1 + a * a
    delta = 2 * a * C + C * C
    assert 4 * delta * (B + 2) < L
    twice_T = L * (2 * B + 1)
    assert 2 * (L - delta) * (B + 1) > twice_T
    assert 2 * Q * Q > D * D * (1 + a + C) ** 2 * twice_T

    # K0=X^-1-1 mod2, H0=1+2K0 mod4.
    residue = [0] * n
    residue[0], residue[-1] = 3, 2
    QU = [Q // scale] + [0] * (n - 1)
    rounded = [nearest_residue(v, r) for v, r in zip(QU, residue)]
    E = [v - u for v, u in zip(rounded, QU)]
    assert max(map(abs, E)) <= 2 and sum(map(abs, E)) <= C
    H = rounded[:]
    H[0] += a
    K = H[:]
    K[0] -= 1
    assert all(v % 2 == 0 for v in K)
    K = [v // 2 for v in K]
    denominator = K[:]
    denominator[0] += 1
    q = Q // 2
    M = matrix(denominator)
    det = int(M.det())
    assert det % 2
    S = [int(v) * pow(det, -1, q) % q for v in M.adjugate() * Matrix(K)]
    assert all((u - v) % q == 0 for u, v in zip(multiply(denominator, S), K))
    assert [v % 2 for v in S] == [1, 1] + [0] * (n - 2)

    A = E[:]
    A[0] += a
    shell = []
    for j in range(n):
        for sign in (-1, 1):
            x = [sign * scale * int(i == j) for i in range(n)]
            y = multiply(A, x)
            assert all((v - w) % Q == 0 for v, w in zip(y, multiply(H, x)))
            assert 2 * (norm(x) + norm(y)) < twice_T
            u = [(v + w) // 2 for v, w in zip(x, y)]
            v = [(w - z) // 2 for z, w in zip(x, y)]
            assert all(z % (scale // 2) == 0 for z in u + v)
            assert all((z - w) % q == 0 for z, w in zip(v, multiply(S, u)))
            shell.append((u, v))
    energies = {norm(u) + norm(v) for u, v in shell}
    assert len(energies) == 1 and len(shell) == 2 * n

    views = 0
    seeds = 0
    comparisons = 0
    hits = 0
    for exponent in range(1, 2 * n, 2):
        slope = sigma(S, exponent)
        basis = Matrix.vstack(Matrix.hstack(eye(n), zeros(n)),
                              Matrix.hstack(matrix(slope), q * eye(n)))
        transformed = [(sigma(u, exponent), sigma(v, exponent)) for u, v in shell]
        d = 1
        while d < n:
            e = n // d
            for j in range(e):
                for ell in range(e):
                    rows = [j + e * i for i in range(d)]
                    rows += [n + ell + e * i for i in range(d)]
                    projected = basis.extract(rows, range(2 * n))
                    assert hermite_normal_form(projected) == eye(2 * d)
                    views += 1
                    seeds += 4 * d
                    for u, v in transformed:
                        energy = sum(u[j + e * i] ** 2 + v[ell + e * i] ** 2
                                     for i in range(d))
                        comparisons += 1
                        hits += int(energy == 1)
                        assert energy == 0 or energy >= (scale // 2) ** 2
            d *= 2
    assert hits == 0
    return dict(n=n, k=k, source_scale=scale, source_minimum=B,
                a=a, parent_modulus=Q, folded_modulus=q, folded_slope=S,
                folded_minimum=energies.pop(), certified_signed_minima=len(shell),
                projected_views=views, projected_first_shell_seeds=seeds,
                parent_shell_projection_checks=comparisons, retained_minima=0,
                seed_representatives_proved_unusable=seeds,
                nonzero_winning_projection_energy_lower_bound=(scale // 2) ** 2)


def main():
    started = time.monotonic()
    hashes = {p.name: digest(p) for p in (HERE / 'PROTOCOL.md', Path(__file__))}
    rows = [case(n, k) for n in (2, 4, 8) for k in (2, n + 1)]
    result = dict(protocol='Frozen constructed controls; no quantum or Gaussian sampling',
                  hashes=hashes, cases=rows, failures=[],
                  total_views=sum(r['projected_views'] for r in rows),
                  total_seed_representatives=sum(r['projected_first_shell_seeds'] for r in rows),
                  total_parent_projection_checks=sum(r['parent_shell_projection_checks'] for r in rows),
                  total_certified_signed_minima=sum(r['certified_signed_minima'] for r in rows),
                  elapsed_seconds=round(time.monotonic() - started, 6))
    for name, value in hashes.items():
        assert digest(HERE / name) == value
    (HERE / 'results.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('total_views', 'total_seed_representatives',
          'total_parent_projection_checks', 'total_certified_signed_minima', 'failures',
          'elapsed_seconds')}))


if __name__ == '__main__':
    main()
