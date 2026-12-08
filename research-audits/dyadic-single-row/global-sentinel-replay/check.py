"""Build three actual rounded sentinel graphs and certify the parity gaps."""
from collections import Counter
from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from hashlib import sha256
from itertools import product
import json
from math import isqrt, lcm
from pathlib import Path

from sympy import Matrix, Rational, diag, eye, zeros


LANES, N, D = 3, 2, 6
GRID = 2**20
J = Matrix([[0, -1], [1, 0]])
MARK = diag(J, J, J)
Q = 4
H = eye(2) + 2*J


def scalar(z):
    return (z, 0)


def embed(i, j, mat):
    block = zeros(6)
    block[2*i:2*i+2, 2*j:2*j+2] = mat
    return block


def rounded(entries, upper):
    out = GRID * eye(6)
    mod_two = zeros(6)
    for i, j in product(range(3), repeat=2):
        if not (i < j if upper else j < i):
            continue
        unit = int(abs(i-j) == 1)
        coeffs = entries.get((i, j), (0, 0))
        rounded_coeff = []
        for a, parity in zip(coeffs, (unit, 0)):
            quotient = (GRID*Decimal(a) - parity) / 2
            rounded_coeff.append(2*int(quotient.to_integral_value(rounding=ROUND_HALF_EVEN))+parity)
        out += embed(i, j, rounded_coeff[0]*eye(2)+rounded_coeff[1]*J)
        mod_two += embed(i, j, unit*eye(2))
    assert out % 2 == mod_two
    return out


def factors(s):
    with localcontext() as ctx:
        ctx.prec = 90
        scale = (Decimal(64*s)**(-Decimal(1)/3)).sqrt()
        factors = [{}, {(2, 0):(-1, 0), (2, 1):(0, 2)}]
        for i, t in enumerate((scale*Decimal(s).sqrt(), scale**2*Decimal(2*s).sqrt())):
            factors.extend([{(i, i+1):scalar(t-1)}, {(i+1, i):scalar(1)},
                            {(i, i+1):scalar(1/t-1)}, {(i+1, i):scalar(-t)}])
        return [rounded(f, k % 2 == 0) for k, f in enumerate(factors)]


def scale_bracket(s):
    denom = 2**80
    lo, hi = 0, denom
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 * (64*s) <= denom**3:
            lo = mid
        else:
            hi = mid
    assert lo**3 * (64*s) <= denom**3 < hi**3 * (64*s)
    return Rational(lo, denom), Rational(hi, denom)


def positive_minors(mat):
    common = lcm(*(int(a.q) for a in mat))
    integer = (common*mat).applyfunc(int)
    minors = [int(integer[:k, :k].det()) for k in range(1, D+1)]
    assert min(minors) > 0
    return [v.bit_length() for v in minors]


def source_check():
    visits = 0
    counts = Counter()
    for digits in product(range(-2, 3), repeat=4):
        visits += 1
        x, w = Matrix(digits[:2]), Matrix(digits[2:])
        g = sum(a*a for a in digits)
        if g <= 4 and (w-H*x) % Q == zeros(2, 1):
            counts[g] += 1
    assert min(i for i in counts if i) == 4
    return dict(box_visits=visits, candidate_grades=dict(counts))


def check(b):
    s = 2*b+1
    fs = factors(s)
    c = eye(6)+embed(2, 0, eye(2))+embed(2, 1, eye(2))
    m = c
    for f in fs:
        m = m*f
    t = GRID**len(fs)
    modulus = t**3
    assert m.det() == modulus**N and m*MARK == MARK*m
    pivot = m[:4, :4]
    assert pivot % 2 == eye(4)
    inverse = eye(4)
    precision = 2
    steps = 0
    while precision < modulus:
        precision = min(modulus, precision**2)
        inverse = (inverse*(2*eye(4)-pivot*inverse)) % precision
        steps += 1
    assert (pivot*inverse) % modulus == eye(4)
    row = (m[4:, :4]*inverse) % modulus
    assert (row*m[:4, :] - m[4:, :]) % modulus == zeros(2, 6)
    assert row % 2 == Matrix.hstack(eye(2), eye(2))
    assert J*row % modulus == row*diag(J, J) % modulus
    residue_checks = 0
    for z in product(range(2), repeat=6):
        w = m*Matrix(z)
        assert tuple(a % 2 for a in w[:2]) == z[:2]
        residue_checks += 1
    g = eye(6) + embed(2, 1, H) + embed(2, 2, 3*eye(2))
    source = g.T*diag(s, s, 2, 2, 2, 2)*g
    alpha_lo, alpha_hi = scale_bracket(s)
    eps = Rational(1, 100*(s+2))
    low, high = t**2 * alpha_hi*(1-eps)**2, t**2 * alpha_lo*(1+eps)**2
    gram = m.T*m
    lower = positive_minors(gram-low*source)
    upper = positive_minors(high*source-gram)
    # The lower check uses the UPPER bracket and conversely for the upper
    # check. Both advertised relative inequalities thus hold at the true scale.
    cap = s+2
    small, large = isqrt(cap//s), isqrt(cap//2)
    choices = [range(-small, small+1)]*2 + [range(-large, large+1)]*4
    work = Counter()
    records = []
    for digits in product(*choices):
        work["box"] += 1
        energy = s*sum(t*t for t in digits[:2])+2*sum(t*t for t in digits[2:])
        if energy > cap:
            work["energy_rejected"] += 1
            continue
        y, x, w = [Matrix(digits[i:i+2]) for i in (0, 2, 4)]
        residue = w-H*x
        if residue % Q != zeros(2, 1):
            work["membership_rejected"] += 1
            continue
        work["accepted"] += 1
        z = y.col_join(x).col_join(residue/Q)
        v = m*z
        assert (z.T*source*z)[0, 0] == energy
        assert v[:2, :] % 2 == y % 2
        assert (row*v[:4, :]-v[4:, :]) % modulus == zeros(2, 1)
        if energy:
            records.append((energy, int(v.dot(v)), int(sum(v[:2]) % 2)))
    assert work["box"] == sum(work.values())-work["box"]
    e = min(a for a, _, _ in records)
    expected = int(4 > b)
    assert e == min(8, s) and all(t == expected for a, _, t in records if a == e)
    first = [min(q for _, q,bit in records if bit == j) for j in (0, 1)]
    assert first[expected] < first[1-expected] < low*(cap+1)
    assert 16*first[expected] <= (16*e+1)*t**2*alpha_lo
    assert 16*first[1-expected] >= (16*e+15)*t**2*alpha_hi
    assert t**2*alpha_lo >= 4*D+16
    assert (1-eps)**2-4*eps*e >= Rational(1,2)
    return dict(cutoff=b, source_min_grade=e, winning_bit=expected,
                source_min_count=sum(a==e for a,_,_ in records),
                precision_bits=20, alternating_factors=len(fs),
                modulus_exponent=int(modulus.bit_length()-1),
                determinant_index_exponent=N*(modulus.bit_length()-1),
                verified_graph_columns=D, newton_steps=steps,
                parity_residues=residue_checks, cost=dict(work),
                omitted_source_grade_at_least=cap+1,
                lower_minor_bits=lower, upper_minor_bits=upper,
                physical_first_grade_by_bit=list(map(str,first)),
                physical_shell_size_by_bit=[sum(q==first[j] and bit==j for _,q,bit in records)
                                            for j in (0,1)],
                exact_sentinel_energy=2*b+1,
                wrong_weight_over_one_correct_word_bound="1/255")


def main():
    folder = Path(__file__).resolve().parent
    print(json.dumps(dict(source=source_check(), cases=[check(b) for b in (3,4,5)],
                          hashes={k:sha256((folder/k).read_bytes()).hexdigest()
                                  for k in ("check.py","PROTOCOL.md")}), indent=2))


if __name__ == "__main__":
    main()
