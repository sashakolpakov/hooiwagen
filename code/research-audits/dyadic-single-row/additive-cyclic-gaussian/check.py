"""Small exact arithmetic replay for the additively cyclic rank-two construction."""
from itertools import product
from math import gcd, isqrt

from sympy import Matrix, Rational, diag, eye, floor, kronecker_product

B = 2
U = Matrix([[1, 7], [7, 50]])
I = eye(2)
source_gram = kronecker_product(Matrix([[1, 1], [1, 2]]), I)
mix = kronecker_product(U, I)
mark = kronecker_product(I, Matrix([[0, -1], [1, 0]]))


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def mult_gaussian(t):
    return Matrix([[t, -1], [1, t]])


def energy(z):
    return int((z.T * source_gram * z)[0])


def main():
    assert U.det() == 1
    # a=z1+z2 and b=z2 have total ordinary squared energy <=B.
    bounds = [B*(1 + 6**2), B*(7**2 + 43**2)]
    assert bounds == [74, 3796]
    # Fixed increasing scan. Each rejected value is included in the transcript.
    selected, tested = [], []
    for t in range(1024, 2049):
        n = t*t + 1
        good = n > max(bounds) and (not selected or n > selected[-1][1]) and prime(n)
        tested.append((t, good))
        if good:
            selected.append((t, n))
        if len(selected) == 2:
            break
    assert len(selected) == 2
    (t1, q1), (t2, q2) = selected
    Q = q1 * q2
    def crt(r1, r2):
        return (r1 + q1 * (((r2-r1) * pow(q1, -1, q2)) % q2)) % Q
    def label(z):
        x, y, v, w = map(int, mix * z)
        return crt(x-t1*y, v-t2*w)

    F = mix.inv() * diag(mult_gaussian(t1), mult_gaussian(t2))
    assert all(a.is_Integer for a in F)
    certificate = F.T * source_gram * F - 4*B*eye(4)
    minors = [int(certificate[:j,:j].det()) for j in range(1, 5)]
    assert all(a > 0 for a in minors)
    assert F.det() == Q and all(label(v) == 0 for v in F.columnspace())
    def representative(k):
        return mix.inv() * Matrix([k, 0, k, 0])
    assert label(representative(1)) == 1
    omega = crt(-t1, -t2)
    assert omega**2 % Q == Q-1
    assert all(label(mark*v) == omega*label(v) % Q for v in eye(4).columnspace())
    inverse = F.inv()

    def decode(k):
        z = representative(k)
        u = inverse * z
        # A half-integral coordinate precludes a lift through the cap by the
        # strict Gram certificate. The following convention is also safe on ties.
        nearest = u.applyfunc(lambda a: floor(a + Rational(1, 2)))
        candidate = z - F * nearest
        assert label(candidate) == k % Q
        return tuple(map(int, candidate)) if energy(candidate) <= B else None

    words = {}
    counts = [0] * (B+1)
    coord_max = [0, 0]
    for a, b, c, d in product(range(-isqrt(B), isqrt(B)+1), repeat=4):
        q = a*a+b*b+c*c+d*d
        if q > B:
            continue
        z = Matrix([a-c, b-d, c, d])
        assert energy(z) == q
        z1,z2,z3,z4 = mix*z
        component_norms = [int(z1*z1+z2*z2),int(z3*z3+z4*z4)]
        coord_max = [max(u,v) for u,v in zip(coord_max,component_norms)]
        if q:
            assert all(0 < v <= bound for v,bound in zip(component_norms,bounds))
        k = label(z)
        assert k not in words and (not q or gcd(k,Q) == 1)
        words[k] = tuple(map(int,z))
        counts[q] += 1
    assert counts == [1, 8, 24] and all(decode(k) == z for k,z in words.items())
    challenges = [0, 1, 2, q1, q2, Q-1]
    for k in challenges:
        assert decode(k) == words.get(k)
    print("Frozen range 1024..2048; attempted t =", [t for t,_ in tested])
    print("Accepted (t, prime norm) =", selected, "Q =", Q, "omega =", omega)
    print("G =", source_gram.tolist(), "F =", F.tolist())
    print("Leading minors of F^T G F - 8I =", minors)
    print("Projected norm bounds =", bounds, "attained maxima =", coord_max)
    print("Counts by squared cost 0,1,2 =", counts, "unit labels =", len(words)-1)
    print("All 33 labels reconstructed exactly; extra checks =", [(k,decode(k)) for k in challenges])
    print("Remaining labels with no lift through 2 =", Q-len(words))


if __name__ == '__main__':
    main()
