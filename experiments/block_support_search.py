"""Exact three-block SVP replay for H=a+(Q/2)F, modulo dyadic Q.

The search never loops to Q. A Gauss-reduced two-dimensional coarse
lattice supplies a constant-size local list. Small cases are compared
with independent complete residue enumeration. This is a solver for the
stated scalar-congruence family, not arbitrary dyadic graphs.
Run: python3 experiments/block_support_search.py
"""
from itertools import combinations, product
from math import isqrt
import json


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def conv(f, x):
    n = len(f)
    out = [0]*n
    for i, a in enumerate(f):
        for j, b in enumerate(x):
            out[(i+j) % n] += a*b*(1 if i+j < n else -1)
    return tuple(out)


def gauss(a, modulus):
    """A shortest nonzero vector of e=a*x (mod modulus), exactly."""
    u, v = (1, a), (0, modulus)
    steps = 0
    while True:
        steps += 1
        if dot(v, v) < dot(u, u):
            u, v = v, u
        q = (2*dot(u, v)+dot(u, u))//(2*dot(u, u))
        if q == 0:
            break
        v = tuple(y-q*x for x, y in zip(u, v))
    g = dot(u, u)
    assert abs(u[0]*v[1]-u[1]*v[0]) == modulus
    assert g <= dot(v, v) and 2*abs(dot(u, v)) <= g
    # These are the usual exact two-dimensional Gauss minimum conditions.
    assert all((p[1]-a*p[0]) % modulus == 0 for p in (u, v))
    return u, v, g, steps


def local_pairs(a, modulus):
    u, v, g, steps = gauss(a, modulus)
    bound, cross = 4*g-1, dot(u, v)
    vmax = isqrt(bound*g//(modulus*modulus))
    points = []
    for j in range(-vmax, vmax+1):
        rad = isqrt(bound*g-modulus*modulus*j*j)
        lo, hi = -((rad+cross*j)//g), (rad-cross*j)//g
        for i in range(lo, hi+1):
            p = tuple(i*x+j*y for x, y in zip(u, v))
            if any(p):
                e = dot(p, p)
                assert g <= e <= bound and (p[1]-a*p[0]) % modulus == 0
                points.append((p, e))
    assert len(points) == len(set(p for p, _ in points)) <= 64
    return u, g, tuple(points), steps


def coordinates(a, Q, f, x, e):
    fx = conv(f, x)
    numer = tuple(v-a*u-(Q//2)*w for u, v, w in zip(x, e, fx))
    if any(z % Q for z in numer):
        return None
    z = tuple(t//Q for t in numer)
    residue = (sum(x) % 2, sum(z) % 2)
    return z, residue


def support_solve(a, Q, f):
    assert Q >= 2 and Q & (Q-1) == 0
    n = len(f)
    w, g, pairs, steps = local_pairs(a, Q//2)
    upper, best, single, tested = 4*g, 4*g, 4*g, 0
    minima = []
    # A graph-valid upper witness: multiplying any coarse pair by two
    # kills both its scalar congruence and the binary F coupling.
    for i in range(n):
        for sign in (-1, 1):
            x, e = [0]*n, [0]*n
            x[i], e[i] = 2*sign*w[0], 2*sign*w[1]
            assert coordinates(a, Q, f, x, e) is not None
            minima.append((tuple(x), tuple(e)))
    coset_min = {}
    for k in range(1, min(n, 3)+1):
        for support in combinations(range(n), k):
            for chosen in product(pairs, repeat=k):
                value = sum(item[1] for item in chosen)
                if value >= upper:
                    continue
                tested += 1
                x, e = [0]*n, [0]*n
                for i, (pair, _) in zip(support, chosen):
                    x[i], e[i] = pair
                info = coordinates(a, Q, f, x, e)
                if info is None:
                    continue
                _, residue = info
                coset_min[residue] = min(coset_min.get(residue, upper), value)
                if k == 1:
                    single = min(single, value)
                if value < best:
                    best, minima = value, []
                if value == best:
                    minima.append((tuple(x), tuple(e)))
    # Every omitted nonzero pair has energy >=g; four occupied blocks
    # therefore cannot improve the already verified upper witness.
    assert minima and all(dot(x, x)+dot(e, e) == best for x, e in minima)
    assert len(minima) == len(set(minima))
    return dict(minimum=best, single_block_minimum=single, coarse_minimum=g,
                upper=upper, local_pairs=len(pairs), candidates=tested,
                gauss_steps=steps, minima=minima, coset_min=coset_min)


def residue_oracle(a, Q, f):
    """Independent complete global SVP via ALL Q^n centered x residues."""
    n, best = len(f), Q*Q
    examined = 0
    for x in product(range(-Q//2, Q//2), repeat=n):
        fx = conv(f, x)
        e = tuple((a*u+(Q//2)*v+Q//2) % Q-Q//2
                  for u, v in zip(x, fx))
        value = dot(x, x)+dot(e, e)
        if value and value < best:
            best = value
        examined += 1
    # For x=0, the shortest nonzero e is a coordinate vector times Q.
    return best, examined


def small_ball(a, Q, f, bound):
    """Independent full coefficient-ball oracle, including exact F2^2 cosets."""
    n, count = len(f), 0
    minima = {}

    def visit(prefix, remaining):
        nonlocal count
        if len(prefix) < 2*n:
            for z in range(-isqrt(remaining), isqrt(remaining)+1):
                yield from visit(prefix+(z,), remaining-z*z)
        else:
            count += 1
            yield prefix

    for point in visit((), bound):
        if not any(point):
            continue
        x, e = point[:n], point[n:]
        info = coordinates(a, Q, f, x, e)
        if info is not None:
            residue = info[1]
            value = dot(point, point)
            minima[residue] = min(minima.get(residue, bound+1), value)
    return minima, count


def replay():
    records = []
    fixtures = ((2, 8, (1, 1)), (2, 8, (1, 1, 1, 1)),
                (3, 16, (1, 0, -1, 1)), (1, 4, (0, 1, 0, -1)))
    for a, Q, f in fixtures:
        result = support_solve(a, Q, f)
        independent, examined = residue_oracle(a, Q, f)
        assert independent == result['minimum']
        x, e = result['minima'][0]
        z, residue = coordinates(a, Q, f, x, e)
        records.append(dict(n=len(f), a=a, Q=Q, F=f,
                            minimum=result['minimum'],
                            single_block_minimum=result['single_block_minimum'],
                            coarse_minimum=result['coarse_minimum'],
                            local_pairs=result['local_pairs'],
                            candidates=result['candidates'], residues_examined=examined,
                            witness=dict(x=x, e=e, z=z, residue=residue)))
    coupled = records[1]
    assert coupled['minimum'] == 10 < coupled['single_block_minimum'] == 16
    assert conv((1, 1, 1, 1), (1, 1, 0, 0)) == (0, 2, 2, 2)
    assert coordinates(2, 8, (1, 1, 1, 1), (1, 1, 0, 0),
                       (2, 2, 0, 0)) == ((0, -1, -1, -1), (0, 1))
    # A separate actual primitive promise, independently checked in the full
    # ball: every nonzero point of pi*Gamma has energy >B=9, and one SINGLE
    # coset delta=(1,0) attains B. Labels are the two parities separately.
    cosets, ball_points = small_ball(2, 8, (1, 1), 9)
    assert (0, 0) not in cosets and cosets[(1, 0)] == 9
    primitive = dict(n=2, Q=8, a=2, F=(1, 1), B=9, delta=(1, 0),
                     kernel_has_point_at_most_B=False,
                     full_integer_ball_points=ball_points,
                     attained_cosets={str(k): v for k, v in cosets.items()})
    t0 = 2**100
    a, Q, f = t0, 2*t0*t0, (1,)*8
    huge = support_solve(a, Q, f)
    assert huge['minimum'] == 2*t0*t0+2 < huge['single_block_minimum'] == 4*t0*t0
    x, e = huge['minima'][0]
    z, residue = coordinates(a, Q, f, x, e)
    large = dict(n=8, a_bits=a.bit_length(), Q_bits=Q.bit_length(),
                 minimum=huge['minimum'], expected_minimum=2*t0*t0+2,
                 coarse_minimum=huge['coarse_minimum'],
                 single_block_minimum=huge['single_block_minimum'],
                 local_pairs=huge['local_pairs'], candidates=huge['candidates'],
                 gauss_steps=huge['gauss_steps'],
                 witness=dict(x=x, e=e, z=z, residue=residue),
                 modulus_enumeration=False)
    return dict(all_checks_passed=True, small_cases=records,
                primitive_promise=primitive, high_bit_case=large,
                scope='Exact SVP for H=a+(Q/2)F only; no arbitrary-graph claim.')


if __name__ == '__main__':
    print(json.dumps(replay(), indent=2))
