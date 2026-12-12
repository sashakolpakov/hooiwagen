"""Compile three fixed half-center searches and verify exact closest points."""
import json
import sys
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path

from sympy import Matrix, Rational, diag, eye, zeros

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_global_theta_parity import four_shears, root_interval


N, LANES, Q, STEP = 4, 5, 64, 2**48
D = N * LANES
S, W, F = 5, 6, 18
J = Matrix([[0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
I, Z4 = eye(N), zeros(N)
FIRST = I[:, 0]
ALL = sum((J**i for i in range(N)), Z4)


def block(i, j, value):
    result = zeros(D)
    result[N*i:N*(i+1), N*j:N*(j+1)] = value
    return result


def cleared(upper, entries):
    """Round the strict blocks to prescribed Jordan residues in R/4R."""
    out = STEP * eye(D)
    for i, j in product(range(LANES), repeat=2):
        if not (i < j if upper else j < i):
            continue
        target = entries.get((i, j), Z4)
        value = zeros(N)
        for degree in range(N):
            residue = int(abs(j-i) == 1 and degree == 0)
            scaled = STEP*target[degree, 0]
            coeff = 4*int((scaled-residue+2)//4) + residue
            value += coeff*J**degree
        out += block(i, j, value)
    return out


def compile_graph(source_slope):
    # sigma^10 = 1 / ((4 W 2 Q)^2 S). Every interval endpoint is rational.
    denom = (4 * W * 2 * Q)**2 * S
    weights = [S, 2, 2*Q**2, 4*W, 4*W]
    intervals = [root_interval(Rational(v**5, denom), 10, 112) for v in weights]
    low = {(2, 1): source_slope/Q}
    for i in (3, 4):
        low.update({(i, 0): I/2, (i, 1): I/2, (i, 2): J/2})
    k = eye(D) + sum((block(i, j, val) for (i, j), val in low.items()), zeros(D))
    v = eye(D) + block(3, 4, ALL)
    c = eye(D) + sum((block(4, i, I) for i in range(4)), zeros(D))
    fs = [(True, {}), (False, {(4, i): -I for i in range(4)})]
    t = Rational(1)
    for i in range(4):
        lo, hi = intervals[i]
        t *= (lo+hi)/2
        for upper, row, col, value in four_shears(i, i+1, t, 1/t):
            fs.append((upper, {(row, col): value*I}))
    fs.extend([(True, {}), (False, low), (True, {(3, 4): ALL}), (False, {})])
    m = c
    for j, (upper, entries) in enumerate(fs):
        assert upper == (j % 2 == 0)
        m = m * cleared(upper, entries)
    scale = STEP ** len(fs)
    cutoff = D-N
    assert m % 4 == (c * diag(eye(cutoff), Z4)) % 4
    # Certify an operator error by bounding the Frobenius norm. Each
    # column's remaining diagonal scaling lies in its positive interval.
    approx = m * v.inv() * k.inv() / scale
    error_sq = Rational(0)
    for i, j in product(range(D), repeat=2):
        target = int(i == j)
        error_sq += max(abs(approx[i, j]/d-target) for d in intervals[j//N])**2
    assert error_sq < Rational(1, 100*(F+S+2))**2
    lambda_lower = scale**2 * root_interval(Rational(1, denom), 5, 112)[0]
    assert lambda_lower > 2*(D*(1+2*(F+S+1)).bit_length()+8)
    modulus = scale**LANES
    pivot = m[:cutoff, :cutoff]
    inv, prec = eye(cutoff), 4
    while prec < modulus:
        prec = min(prec**2, modulus)
        inv = (inv*(2*eye(cutoff)-pivot*inv)) % prec
    assert pivot*inv % modulus == eye(cutoff)
    row = (m[cutoff:, :cutoff]*inv) % modulus
    assert (m[cutoff:, :]-row*m[:cutoff, :]) % modulus == zeros(N, D)
    assert row % 4 == Matrix.hstack(I, I, I, I)
    assert m*diag(*([J]*LANES)) == diag(*([J]*LANES))*m
    # The triangular factors certify det_Z(M)=modulus^N.
    center = zeros(D, 1)
    center[cutoff] = modulus//2
    delta = m[:, cutoff]/2-center
    assert (delta[cutoff:, :]-row*delta[:cutoff, :]) % modulus == zeros(N, 1)
    assert delta[:N, :] % 2 == zeros(N, 1)
    return m, v, row, delta, center, modulus


def base_minimum(a, b):
    """Independent complete search through the energy of a centered axis lift."""
    cap = 1 + ((a+Q//2) % Q-Q//2)**2 + b*b
    radius = isqrt(cap)
    best = cap
    winners = set()
    for x, z, u, v in product(range(-radius, radius+1), repeat=4):
        energy = x*x+z*z+u*u+v*v
        if not 0 < energy <= best:
            continue
        if (u-a*x+b*z) % Q or (v-b*x-a*z) % Q:
            continue
        if energy < best:
            best, winners = energy, set()
        winners.add((x, z, u, v))
    return best, winners


def closest_options(d, goal):
    """All integer v attaining the minimum of (2v+d-goal)^2."""
    quotient, rem = divmod(int(goal-d), 2)
    return (quotient, quotient+1) if rem else (quotient,)


def replay(name, a, b):
    h = a*I+b*J**2
    source_min, source_shell = base_minimum(a, b)
    m, v, row, delta, center, modulus = compile_graph(h)
    m_inv = m.inv()
    all_lifts = []
    visits = accepted = 0
    for raw in product((-1, 0, 1), repeat=2*N):
        visits += 1
        payload = 2*sum(k*k for k in raw)
        # F is a lower bound even after both auxiliary rows vary.
        if payload > S:
            continue
        x, e = Matrix(raw[:N]), Matrix(raw[N:])
        if (e-h*x) % Q != zeros(N, 1):
            continue
        accepted += 1
        z = (e-h*x)/Q
        for y in [zeros(N, 1), *(sign*I[:, j] for j in range(N) for sign in (-1, 1))]:
            if payload+S*y.dot(y) > S:
                continue
            d = y+x+J*z
            if d[0] % 2 == 0:
                continue
            opts = [closest_options(d[i], goal[i]) for goal in (ALL[:, 0], FIRST)
                    for i in range(N)]
            # Non-nearest auxiliary choices add at least 4W>S.
            for vs in product(*opts):
                raw_parameter = Matrix.vstack(y, x, z, Matrix(vs))
                param = raw_parameter.copy()
                param[3*N:4*N, :] -= ALL*raw_parameter[4*N:, :]
                assert v*param == raw_parameter
                w = m*param-delta
                assert (w[4*N:, :]-row*w[:4*N, :]) % modulus == zeros(N, 1)
                difference = w-center
                bit = int(sum(w[:N, :]) % 2)
                assert bit == sum(y) % 2
                all_lifts.append((int(F+payload+S*y.dot(y)), int(difference.dot(difference)), bit, w))
    ground = min(x[0] for x in all_lifts)
    cost = min(x[1] for x in all_lifts)
    output = [x for x in all_lifts if x[1] == cost]
    decision_bit = int(source_min > 2)
    assert ground == F+min(2*source_min, S)
    recovered = set()
    for grade, _, bit, w in output:
        assert grade == ground and bit == decision_bit
        decoded = v*m_inv*(w+delta)
        if decision_bit:
            assert not any(decoded[N:3*N, :])
            continue
        assert not any(decoded[:N, :])
        x, z = decoded[N:2*N, :], decoded[2*N:3*N, :]
        e = h*x+Q*z
        blocks = [tuple(x[j::2])+tuple(e[j::2]) for j in range(2)]
        active = [w for w in blocks if any(w)]
        assert len(active) == 1 and active[0] in source_shell
        recovered.add(active[0])
    # The uniform error and gap bound certify completeness above the cap.
    return dict(slope=name, source_minimum=source_min, source_shell=len(source_shell),
                output_dimension=D, modulus_bits=int(modulus).bit_length(),
                payload_box=visits, payload_passes=accepted, lifts_through_reference=len(all_lifts),
                lifts_at_first_source_grade=sum(x[0] == ground for x in all_lifts),
                compiled_closest_points=len(output), decoded_source_words=len(recovered),
                expected_bit=decision_bit, gaussian_failure_bound="1/255",
                public_row_sha256=sha256(str(row.tolist()).encode()).hexdigest())


if __name__ == '__main__':
    print(json.dumps([replay(*s) for s in (("1", 1, 0), ("63", 63, 0),
                                           ("1+2X", 1, 2))], indent=2))
