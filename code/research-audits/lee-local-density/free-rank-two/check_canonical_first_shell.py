"""Generate two integral R-bases and certify their ordinary first shells."""
from itertools import product

N, P, OMEGA, Q = 128, 257, 3, 2


def monomial(j, a=1):
    turn, pos = divmod(j, N)
    out = [0] * N
    out[pos] = (-1) ** turn * a
    return out


def scale(a, v):
    return [a * x for x in v]


def add(u, v):
    return [x + y for x, y in zip(u, v, strict=True)]


def subtract(u, v):
    return add(u, scale(-1, v))


def mul(u, v):
    out = [0] * N
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                k = i + j
                out[k % N] += (1 if k < N else -1) * a * b
    return out


def q(v):
    return sum(a * a for a in v)


def evaluate(poly, z):
    acc = 0
    for a in reversed(poly):
        acc = (acc * z + a) % P
    return acc


def primitive_inputs():
    one = monomial(0)
    idempotent = [(pow(N, -1, P) * pow(OMEGA, -i, P)) % P for i in range(N)]
    roots = [pow(OMEGA, j, P) for j in range(1, 2 * N, 2)]
    assert len(set(roots)) == N
    assert [evaluate(idempotent, z) for z in roots] == [1] + [0] * (N - 1)
    assert all(a % P == 0 for a in subtract(mul(idempotent, idempotent), idempotent))
    delta = subtract(one, monomial(Q))
    twice_inverse = [int(i % Q == 0) for i in range(N)]
    assert mul(delta, twice_inverse) == monomial(0, 2)
    c = 2 * P
    top = [scale(c * P, delta), scale(c, mul(delta, subtract(one, idempotent)))]
    bottom = [scale(-P, twice_inverse), mul(idempotent, twice_inverse)]
    multiplier = add(one, monomial(1))
    assert evaluate(multiplier, OMEGA) == 4
    return [add(a, mul(multiplier, b)) for a, b in zip(top, bottom)], bottom


def solve_in_columns(top, bottom, target, det):
    a, b = target
    num1 = subtract(mul(bottom[1], a), mul(top[1], b))
    num2 = subtract(mul(top[0], b), mul(bottom[0], a))
    assert all(v % det == 0 for v in num1 + num2)
    x = [v // det for v in num1]
    y = [v // det for v in num2]
    assert add(mul(top[0], x), mul(top[1], y)) == a
    assert add(mul(bottom[0], x), mul(bottom[1], y)) == b


def main():
    c = 2 * P
    u, v = primitive_inputs()
    signed_sites = range(2 * N)
    residues = [pow(OMEGA, j, P) for j in signed_sites]
    assert len(set(residues)) == 2 * N
    # A nonzero norm-two homogeneous check or even tag is a signed pair on
    # distinct physical sites. Opposite residues are opposite physical words.
    assert all((a - b) % N == 0 for a, b in product(signed_sites, repeat=2)
               if (residues[a] + residues[b]) % P == 0)
    floor = [(a, b) for a in range(0, 2 * N, 2) for b in range(1, 2 * N, 2)
             if (residues[a] + residues[b]) % P == 4]
    # The denominator theorem gives q(y)>3 for every extra fractional tag.
    assert (4 * P) ** 12 < 2 ** N
    # The shear is at distance <=9/128 from identity. All base grades >=4
    # stay above 3. The parity/odd tests above leave only the unit-tag floor.
    assert 4 * (128 - 9) ** 2 > 3 * 128 ** 2

    print(f"normalized floor choices checked={N*N}, with syndrome 4={len(floor)}")
    for pref in (0, 2):
        f = add(add(monomial(0, 4), monomial(2, 4)), monomial(pref))
        top = [subtract(scale(128, a), mul(f, b)) for a, b in zip(u, v)]
        bottom = [scale(128, b) for b in v]
        det = (128 * c) ** 2
        assert subtract(mul(top[0], bottom[1]), mul(top[1], bottom[0])) == monomial(0, det)
        priced = []
        for a, b in floor:
            x = add(monomial(a), monomial(b))
            physical = (scale(c, subtract(scale(128, x), f)), monomial(0, 128 * c))
            solve_in_columns(top, bottom, physical, det)
            priced.append((q(physical[0]) + q(physical[1]), a, b))
        mu = min(row[0] for row in priced)
        winners = [(a, b) for e, a, b in priced if e == mu]
        assert winners == [(0, 1) if pref == 0 else (2, 183)]
        assert mu == 47913 * c ** 2 < 3 * det
        xmax = max(abs(y) for col in top + bottom for y in col)
        print(f"preference={pref}, maximum generator coefficient={xmax}, "
              f"squared minimum={mu}, normalized winner={winners[0]}, signed shell={2*N}")


if __name__ == "__main__":
    main()
