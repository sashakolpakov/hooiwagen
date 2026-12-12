"""Recover a coupled degree-four graph from its two public top steps."""

from fractions import Fraction
from math import gcd, isqrt, lcm


N = 4
RANK = 2
D = N * RANK


def shift(vector):
    return [-vector[-1], *vector[:-1]]


def columns(matrix):
    return [list(col) for col in zip(*matrix)]


def center(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


def construct(base):
    # The check matrix is R-linear. Give the images of the first basis
    # element of each input track in interleaved output coordinates.
    first = [[Fraction(1, 7), Fraction(-1, 11), Fraction(1, 7), 0,
              0, 0, 0, Fraction(1, 11)],
             [Fraction(2, 7), Fraction(3, 11), 0, Fraction(1, 11),
              Fraction(-1, 7), 0, 0, 0]]
    check_columns = first.copy()
    for j in range(RANK, D):
        check_columns.append(shift(shift(check_columns[j-RANK])))
    checks = columns(check_columns)
    wrapped = [[row[j+1] if j+1 < D else -row[0] for j in range(D)]
               for row in checks]
    checks_f = [[base*checks[i][j] - wrapped[i][j] for j in range(D)]
                for i in range(D)]
    h = [[round(checks_f[i][j]) + (4001 if i == j else 0)
          for j in range(D)] for i in range(D)]
    modulus = base**D + 1
    bottom = [base**(D-1-j) for j in range(D)]
    for track in range(RANK):
        offset = 0
        while gcd(sum(a*b for a, b in zip(h[track], bottom)) +
                  offset*bottom[track], modulus) != 1:
            offset += 1
        for j in range(track, D, RANK):
            h[j][j] += offset
    top = [sum(a*b for a, b in zip(row, bottom)) % modulus for row in h]
    residual = [[h[i][j] - checks_f[i][j] for j in range(D)] for i in range(D)]
    return top[:RANK], checks, residual


def recover(base, steps):
    # Only the public top steps, base and dimensions enter this routine.
    modulus = base**D + 1
    ratio = pow(base, -RANK, modulus)
    top = [steps[j % RANK]*pow(ratio, j // RANK, modulus) % modulus
           for j in range(D)]
    bound = isqrt(isqrt(base))
    recovered = []
    errors = []
    for j in range(RANK):
        impulse = [Fraction(center(base**j*u, modulus), modulus) for u in top]
        col = [c.limit_denominator(bound) for c in impulse]
        recovered.append(col)
        errors.append([c-r for c, r in zip(impulse, col)])
    for j in range(RANK, D):
        recovered.append(shift(shift(recovered[j-RANK])))
        errors.append(shift(shift(errors[j-RANK])))
    # The errors are the columns of T F^-1. Right multiply by F=bI-S.
    tcols = []
    for j in range(D):
        nxt = errors[j+1] if j+1 < D else [-a for a in errors[0]]
        tcols.append([base*a-b for a, b in zip(errors[j], nxt)])
    return columns(recovered), columns(tcols), errors[0]


def verify_primal_digits(base, steps, checks, recovered_t, denominator):
    modulus = base**D + 1
    powers = [base**j for j in range(D)]

    def apply_f(vector):
        return [base*a-b for a, b in zip(vector, shift(vector))]

    def reading(vector):
        return sum(a*b for a, b in zip(powers, vector)) % modulus

    units = [[int(i == j) for i in range(D)] for j in range(D)]
    check_cols = columns(checks)
    h_cols = []
    e_cols = []
    for j, t_col in enumerate(columns(recovered_t)):
        next_col = check_cols[j+1] if j+1 < D else [-a for a in check_cols[0]]
        h = [t+base*a-b for t, a, b in zip(t_col, check_cols[j], next_col)]
        assert all(Fraction(a).denominator == 1 for a in h)
        h_cols.append([int(a) for a in h])
        e_cols.append([a-b for a, b in zip(h, apply_f(check_cols[j]))])
    assert e_cols != columns(recovered_t)
    row = [(-reading(col)) % modulus for col in h_cols] + powers

    def h_times(vector):
        return [sum(h_cols[j][i]*vector[j] for j in range(D)) for i in range(D)]

    bottom = [Fraction(base**(D-1-j), modulus) for j in range(D)]
    top = [Fraction(steps[j % RANK]*pow(base, -(j//RANK)*RANK, modulus)
                    % modulus, modulus) for j in range(D)]
    zero = [0]*D
    generators = [(u, zero) for u in units] + [(zero, u) for u in units]
    generators.append((bottom, top))
    for y, z in generators:
        x = apply_f(y)
        hx = h_times(x)
        lattice_shift = [a-b for a, b in zip(z, h_times(y))]
        w = [a+b for a, b in zip(hx, apply_f(lattice_shift))]
        assert all(Fraction(a).denominator == 1 for a in x+w)
        assert sum(a*b for a, b in zip(row, x+w)) % modulus == 0
        assert reading([a-b for a,b in zip(w,hx)]) == 0
    w0 = [denominator*a for a in e_cols[0]]
    assert all(Fraction(a).denominator == 1 for a in w0)
    assert sum(a*b for a,b in zip(row, [denominator]+[0]*(D-1)+w0)) % modulus == 0
    print(f"primal scalar check verified on {len(generators)} generators and a source lift")
    print("nonzero commutator verified")

def check():
    base = 2**256
    steps, original, true_t = construct(base)
    checks, recovered_t, first_error = recover(base, steps)
    assert recovered_t == true_t
    assert all((Fraction(a)-b).denominator == 1 for row, old in zip(checks, original)
               for a, b in zip(row, old))
    denom = lcm(*(x.denominator for row in checks for x in row))
    assert denom == 77
    modulus = base**D + 1
    bottom = [Fraction(base**(D-1-j), modulus) for j in range(D)]
    witness_cost = denom**2 * sum(x*x for x in [*bottom, *first_error])
    norm_bound = sum(abs(x) for row in recovered_t for x in row)
    certificate = denom**2 * (1+norm_bound)**2 * witness_cost
    assert certificate < Fraction(1, 2**400)
    print(f"degree={N}, source rank={RANK}, modulus bits={modulus.bit_length()}")
    print(f"public top steps={len(steps)}, impulse labels queried={RANK}")
    print(f"recovered denominator={denom}, exact graph and membership checks verified")
    print("first-shell separation certificate < 2^-400")
    verify_primal_digits(base, steps, checks, recovered_t, denom)


if __name__ == "__main__":
    check()
