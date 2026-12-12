"""Standalone replay of component agreement cuts over a nonreduced comparison ring."""
from itertools import permutations, product
from math import gcd, prod

N = 4
BASE = 444
MOD = BASE**N + 1
CAP = 2
UNIT = (1, 0, 0, 0)
ZETA = (0, 1, 0, 0)
ZERO = (0, 0, 0, 0)


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def mul(x, y):
    out = [0]*N
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[(i+j) % N] += (-1 if i+j >= N else 1)*a*b
    return tuple(out)


def sigma(x):
    out = [0]*N
    for i, a in enumerate(x):
        exponent = 5*i % (2*N)
        out[exponent % N] += (-1 if exponent >= N else 1)*a
    return tuple(out)


def norm(x):
    cols = [mul(x, tuple(int(i == j) for i in range(N))) for j in range(N)]
    result = 0
    for pi in permutations(range(N)):
        inv = sum(pi[i] > pi[j] for i in range(N) for j in range(i+1, N))
        result += (-1)**inv * prod(cols[i][pi[i]] for i in range(N))
    return result


def q(x):
    return sum(a*a for a in x)


def ev(x, t):
    return sum(a*pow(t, i, MOD) for i, a in enumerate(x)) % MOD


def minor(feature, x):
    return sub(mul(feature, sigma(x)), mul(sigma(feature), x))


def member(x, y):
    return all(a % 2 == 0 for a in sub(y, mul(ZETA, x)))


def energy(x, y):
    return q(x) + q(y) + q(sub(y, mul(ZETA, x)))


def main():
    assert BASE % 2 == 0 and MOD % (17**2) == 0
    roots = [pow(BASE, j, MOD) for j in range(1, 2*N, 2)]
    assert all(pow(t, N, MOD) == MOD-1 for t in roots)
    assert all(gcd(t-u, MOD) == 1 for j, t in enumerate(roots) for u in roots[:j])
    for t in roots:
        z = sub(ZETA, (t, 0, 0, 0))
        assert z != ZERO and ev(z, t) == 0
        assert norm(z) == t**N+1 and norm(z) % MOD == 0
    # With x=u, y=zeta*u+2v the original metric is
    # 2||u||^2 + 4<zeta*u,v> + 8||v||^2 in the supplied (u,v) basis.
    assert energy(UNIT, tuple(3*a for a in ZETA)) == 14
    assert not member(UNIT, ZERO) and member(UNIT, ZETA)
    # Every word through CAP obeys q(x),q(y)<=CAP. The enumeration is complete.
    component_words = [z for z in product((-1, 0, 1), repeat=N) if q(z) <= CAP]
    count = 0
    for g in (UNIT, ZETA):
        for x in component_words:
            d = minor(g, x)
            assert abs(norm(d)) <= 6**N < MOD
            for t in roots:
                assert (ev(d, t) == 0) == (d == ZERO)
                # Independent evaluation check of the defining 2-position relation.
                c = ev(x, t)*pow(ev(g, t), -1, MOD) % MOD
                assert ((ev(x, pow(t, 5, MOD)) - c*ev(g, pow(t, 5, MOD))) % MOD == 0
                        ) == (d == ZERO)
                count += 1
    shell = {(x,y) for x in component_words for y in component_words
             if (x,y) != (ZERO,ZERO) and member(x,y) and energy(x,y) <= CAP}
    child = {(x,y) for x,y in shell if minor(UNIT,x) == minor(ZETA,y) == ZERO}
    assert min(energy(x,y) for x,y in shell) == min(energy(x,y) for x,y in child) == 2
    assert len(shell) == 8 and len(child) == 4 and (UNIT,ZETA) in child
    # Independent boundary check for a nonunit feature/target.
    for t in roots:
        g = (17,0,0,0)
        outside = UNIT
        assert gcd(ev(g,t),MOD) == 17 and minor(g,outside) == ZERO
        # Field-style inference from zero minor to modular representability would fail.
        assert ev(outside,t) % 17 != 0
    print(f'n={N} a={BASE} Q={MOD} with 17^2 dividing Q')
    print('pairwise unit root differences; boundary norm Q=', norm(sub(ZETA,(BASE,0,0,0))))
    print('bounded component/window tests', count, 'original/child minimum',2,
          'minimizer counts',len(shell),len(child),'witness', (UNIT,ZETA))


if __name__ == '__main__':
    main()
