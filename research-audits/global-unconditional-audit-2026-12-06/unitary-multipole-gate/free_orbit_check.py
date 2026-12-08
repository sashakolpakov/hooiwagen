"""Finite quotient controls for free rotation, including imprimitive labels."""
from itertools import product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def check(n, elements, action, description):
    unseen = set(elements)
    zero = tuple(0 for _ in next(iter(unseen)))
    assert action(zero) == zero
    unseen.remove(zero)
    sizes = []
    while unseen:
        start = min(unseen)
        orbit = []
        x = start
        while not orbit or x != start:
            assert x in unseen
            unseen.remove(x)
            orbit.append(x)
            x = action(x)
        assert len(orbit) == 2*n
        sizes.append(len(orbit))
    N = len(elements)
    assert len(sizes) == (N-1)//(2*n)
    assert N == 1+2*n*len(sizes)
    return {'description': description, 'n': n, 'N': N,
            'nonzero_orbits': len(sizes), 'all_nonzero_orbit_sizes': 2*n}


if __name__ == '__main__':
    cases = []
    for n, moduli, roots in (
        (2, (5, 13), (3, 8)),
        (2, (25, 13), (18, 8)),
        (4, (17, 17), (9, 15)),
        (4, (289,), (179,)),
    ):
        # Every chosen root is primitive of order 2n, including its Hensel lift.
        assert all(pow(r, n, m) == m-1 for r, m in zip(roots, moduli))
        elements = list(product(*(range(m) for m in moduli)))
        cases.append(check(n, elements,
                           lambda x: tuple(a*r % m for a, r, m in zip(x, roots, moduli)),
                           f'split denominator factors modulo {moduli}'))
    # F_9=F_3[X]/(X²+X+2): multiplication by X maps (a,b) to (b,a-b).
    cases.append(check(4, list(product(range(3), repeat=2)),
                       lambda x: (x[1], (x[0]-x[1]) % 3),
                       'one residue-degree-two denominator prime'))
    result = {'status': 'PASS', 'cases': cases}
    (HERE/'free_orbit_results.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
