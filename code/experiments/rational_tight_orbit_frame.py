"""Input-only dual orbit tight-frame construction on two native ideals."""
from fractions import Fraction as F
from math import lcm

from flint import fmpq, fmpq_mat, fmpz_mat

from folded_anchor_windows import integer_rows, native_basis, reduce_rows
from native_full_lane_join import energy, kernel_incumbent, orbit_carrier
from transverse_native_planes import nearest_plane, orthogonalize


def scalar(x):
    return fmpq(x.numerator, x.denominator)


def row_norm(matrix):
    return max(sum(abs(F(str(z))) for z in row) for row in matrix.tolist())


def transpose_orbit(first):
    rows = [list(first)]
    for _ in range(len(first)-1):
        last = rows[-1]
        rows.append([-last[-1], *last[:-1]])
    return fmpq_mat([[scalar(F(x)) for x in row] for row in rows])


def positive_definite(matrix):
    # Sylvester's criterion, exact rational leading minors.
    rows = matrix.tolist()
    return all(fmpq_mat([r[:k] for r in rows[:k]]).det() > 0
               for k in range(1, len(rows)+1))


def construct_frame(n, p, omega):
    weights = [pow(omega,j,p) for j in range(n)]
    original = fmpz_mat(native_basis(n,p,omega))
    cap = energy(kernel_incumbent(p, weights))
    first = orbit_carrier(p, weights)[0]
    a = transpose_orbit([F(v,p) for v in first])
    h = a*a.transpose()
    identity = fmpq_mat([[int(i==j) for j in range(n)] for i in range(n)])
    lower, upper = 1/row_norm(h.inv()), row_norm(h)
    left = F(1)
    while left*left*64**2 > lower:
        left /= 2
    while 4*left*left*64**2 <= lower:
        left *= 2
    right = F(1)
    while right*right < upper*64**2:
        right *= 2
    while right*right >= upper*128**2:
        right /= 2
    total = [F(0)]*n
    solves = 0
    # Small fixed dyadic grid for this replay. The output PSD check certifies accuracy.
    grid = 1 << 40
    while left < right:
        dt = left/64
        for j in range(64):
            t = left+j*dt
            term = (h+scalar(t*t)*identity).inv()*a
            for i in range(n):
                value = F(str(term[0,i])) * dt
                total[i] += F(round(value*grid), grid)
            solves += 1
        left *= 2
    seed = [F(2,3)*v for v in total]
    ideal = transpose_orbit(seed)
    unit = ideal*ideal.transpose()
    assert positive_definite(unit - fmpq(9,10)*identity)
    assert positive_definite(fmpq(6,5)*identity - unit)

    scaled_dual = fmpq_mat(original).inv().transpose()*p
    assert all(v.denominator==1 for v in scaled_dual.entries())
    dual = reduce_rows(integer_rows(scaled_dual),.99)
    gs = orthogonalize(dual)
    sigma = F(1,16)
    trials = 0
    while True:
        trials += 1
        target = [v*sigma*p for v in seed]
        closest = nearest_plane(target, dual, gs)
        assert all(v.denominator==1 for v in closest)
        reading = transpose_orbit([v/p for v in closest])
        gram = reading*reading.transpose()
        lo, hi = scalar(sigma*sigma*9/16), scalar(sigma*sigma*25/16)
        if positive_definite(gram-lo*identity) and positive_definite(hi*identity-gram):
            break
        sigma *= 2
    image = fmpq_mat(original)*reading.transpose()
    assert all(v.denominator==1 for v in image.entries())
    exponent = lcm(*(int(x.denominator) for x in image.inv().entries()))
    assert (exponent * image.inv()).det() != 0
    score = int(F(25,16)*sigma*sigma*cap)
    certificate = (f'n={n} p={p} cap={cap} rational solves={solves} scale trials={trials} '
                   f'sigma={sigma} reading-square cap={score} full-image exponent={exponent} '
                   f'first scaled dual row={tuple(map(int, closest))}')
    return cap, original, image, certificate


def one(n, p, omega):
    print(construct_frame(n, p, omega)[-1])


if __name__ == '__main__':
    one(8,3217,279)
    one(16,1153,194)
