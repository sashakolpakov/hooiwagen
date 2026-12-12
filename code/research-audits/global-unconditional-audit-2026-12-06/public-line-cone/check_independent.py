"""Independent coefficient/residue checks; print results without replacing ledgers."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import lcm
from pathlib import Path
from random import Random

from sympy import Matrix
from solver import saturate_line, solve_public


def multiply(a, b):
    n = len(a)
    out = [0] * n
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            out[(i + j) % n] += v * w * (1 if i + j < n else -1)
    return out


def direct(h, q):
    n = len(h)
    best = q * q
    shell = {tuple(s * q * int(i == j) for i in range(2 * n))
             for j in range(2 * n) for s in (-1, 1)}
    for x in product(range(q), repeat=n):
        if not any(x):
            continue
        y = [v % q for v in multiply(h, x)]
        choices = [(v, -v) if 2 * v == q else (v if 2 * v < q else v - q,)
                   for v in (*x, *y)]
        cost = sum(a[0] ** 2 for a in choices)
        if cost > best:
            continue
        if cost < best:
            best, shell = cost, set()
        shell.update(product(*choices))
    return best, shell


def main():
    rng = Random(20261209)
    cases = [(n, q, h) for n, q in ((2, 2), (2, 4), (2, 8), (4, 2))
             for h in product(range(q), repeat=n)]
    cases += [(4, 4, tuple(rng.randrange(4) for _ in range(4))) for _ in range(8)]
    states, certificates, strict, rows = Counter(), 0, 0, []
    for n, q, h in cases:
        expected, shell = direct(h, q)
        report, line, witness = solve_public(n, q, h, node_limit=10000, time_limit=10)
        states[report['status']] += 1
        if witness:
            x, y = witness
            assert all((v - w) % q == 0 for v, w in zip(multiply(h, x), y))
            assert sum(v * v for v in (*x, *y)) == report['incumbent'] >= expected
        if report.get('global_certificate'):
            certificates += 1
            assert report['minimum'] == expected and (*witness[0], *witness[1]) in shell
        if report.get('strict_off_line_separation'):
            strict += 1
            assert report['inner_shell_size'] == len(shell)
            inverse = line['B'].inv()
            for word in shell:
                x, y = word[:n], word[n:]
                assert multiply(line['rho'], x) == list(y)
                assert all(v.q == 1 for v in inverse * Matrix(x))
        rows.append({'n': n, 'q': q, 'h': h, 'minimum': expected,
                     'status': report['status'], 'certificate': report.get('global_certificate', False)})

    saturation_cases = []
    for denominator in (1, 2, 3, 6):
        for _ in range(3):
            n, q = 2, rng.choice((2, 4))
            h = tuple(rng.randrange(q) for _ in range(n))
            rho = tuple(Fraction(rng.randrange(-3, 4), denominator) for _ in range(n))
            saturation_cases.append((n, q, h, rho))
    for _ in range(4):
        n, q = 4, 2
        h = tuple(rng.randrange(q) for _ in range(n))
        rho = tuple(Fraction(rng.randrange(-3, 4), 2) for _ in range(n))
        saturation_cases.append((n, q, h, rho))
    residue_checks = 0
    for n, q, h, rho in saturation_cases:
        line = saturate_line(n, q, h, rho)
        inverse = line['B'].inv()
        u = tuple((Fraction(v) - w) / q for v, w in zip(h, rho))
        d = lcm(*(v.denominator for v in u))
        accepted = 0
        for x in product(range(d), repeat=n):
            physical = all(v.denominator == 1 for v in multiply(u, x))
            basis = all(v.q == 1 for v in inverse * Matrix(x))
            assert physical == basis, (n, q, h, rho, x)
            accepted += physical
            residue_checks += 1
        assert d ** n == accepted * line['ideal_index']

    here = Path(__file__).resolve().parent
    result = {'public_instances': len(cases), 'statuses': dict(states),
              'global_certificates_checked': certificates, 'strict_shells_checked': strict,
              'saturation_cases': len(saturation_cases), 'saturation_residues_checked': residue_checks,
              'all_checks': 'PASS', 'public_cases': rows,
              'sha256': {name: sha256((here / name).read_bytes()).hexdigest()
                         for name in ('solver.py', 'INDEPENDENT_PROTOCOL.md', 'check_independent.py')}}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
