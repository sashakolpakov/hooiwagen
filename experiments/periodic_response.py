"""Exact diagonal Schur responses with fixed binary syndrome rank.

This is a conditional-response oracle, not an optimizer over the exterior
variable.  A supplied integral orthogonalization is checked exactly.  All
arithmetic, including rounding and the positive-semidefinite certificate,
uses fractions.  There is no floating point or period-sized enumeration.
"""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
import hashlib
import random


def matrix(a):
    return tuple(tuple(Q(x) for x in row) for row in a)


def ident(d):
    return matrix([[int(i == j) for j in range(d)] for i in range(d)])


def trans(a):
    return tuple(zip(*a))


def mul(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in trans(b)) for row in a)


def mv(a, x):
    return tuple(sum(u * v for u, v in zip(row, x)) for row in a)


def quad(a, x):
    return sum(u * v for u, v in zip(x, mv(a, x)))


def inverse(a):
    d = len(a)
    if any(len(row) != d for row in a):
        raise ValueError("expected a square matrix")
    aug = [list(row) + list(e) for row, e in zip(matrix(a), ident(d))]
    for i in range(d):
        pivot = next((j for j in range(i, d) if aug[j][i]), None)
        if pivot is None:
            raise ValueError("singular matrix")
        aug[i], aug[pivot] = aug[pivot], aug[i]
        scale = aug[i][i]
        aug[i] = [x / scale for x in aug[i]]
        for j in range(d):
            if j != i:
                scale = aug[j][i]
                aug[j] = [x - scale * y for x, y in zip(aug[j], aug[i])]
    return tuple(tuple(row[d:]) for row in aug)


def psd_pivots(a):
    """Exact semidefinite LDL/Schur certificate, rejecting negative pivots."""
    a = matrix(a)
    d = len(a)
    if any(len(row) != d for row in a) or a != trans(a):
        raise ValueError("expected a symmetric square matrix")
    work = [list(row) for row in a]
    pivots = []
    for k in range(d):
        p = work[k][k]
        if p < 0 or (p == 0 and any(work[k][j] for j in range(k + 1, d))):
            raise ValueError("matrix is not positive semidefinite")
        pivots.append(p)
        if p:
            for i in range(k + 1, d):
                for j in range(k + 1, d):
                    work[i][j] -= work[i][k] * work[k][j] / p
    return tuple(pivots)


def _integer(x):
    x = Q(x)
    if x.denominator != 1:
        raise ValueError("expected an integer")
    return int(x)


def _binary_data(phi, syndrome, d):
    if len(phi) != len(syndrome) or any(len(row) != d for row in phi):
        raise ValueError("inconsistent syndrome dimensions")
    return (tuple(tuple(_integer(x) % 2 for x in row) for row in phi),
            tuple(_integer(x) % 2 for x in syndrome))


def syndrome_of(phi, z):
    return tuple(sum(h * x for h, x in zip(row, z)) % 2 for row in phi)


def nearest_parity(t, epsilon):
    """A nearest integer to rational t in epsilon+2Z; lower tie wins."""
    k = (Q(t) - epsilon) // 2
    low = 2 * k + epsilon
    return low if Q(t) - low <= low + 2 - Q(t) else low + 2


def nearest_coset(diag, target, phi, syndrome):
    """Return (minimum, witness) for Phi z=syndrome mod 2, or None.

    The objective is sum_i diag[i]*(z[i]-target[i])^2.  For h syndrome
    equations, this uses O(d*2^h) exact rational operations and storage,
    with O(d*2^h) back pointers.  The equations need not be independent
    or surjective.  Witness coordinates and operation bit lengths are
    polynomial in the supplied rational input bit length.
    """
    diag, target = tuple(map(Q, diag)), tuple(map(Q, target))
    d = len(diag)
    if len(target) != d or any(w <= 0 for w in diag):
        raise ValueError("expected matching dimensions and positive weights")
    phi, syndrome = _binary_data(phi, syndrome, d)
    h = len(phi)
    wanted = sum(bit << j for j, bit in enumerate(syndrome))
    states, back = {0: Q(0)}, []
    for i, (weight, t) in enumerate(zip(diag, target)):
        column = sum(phi[j][i] << j for j in range(h))
        choices = tuple((nearest_parity(t, e), e) for e in (0, 1))
        following, links = {}, {}
        for state in states:
            for z, e in choices:
                nxt = state ^ (column if e else 0)
                cost = states[state] + weight * (z - t) ** 2
                if nxt not in following or cost < following[nxt]:
                    following[nxt] = cost
                    links[nxt] = (state, z)
        states = following
        back.append(links)
    if wanted not in states:
        return None
    state, witness = wanted, [0] * d
    for i in range(d - 1, -1, -1):
        state, witness[i] = back[i][state]
    witness = tuple(witness)
    assert state == 0 and syndrome_of(phi, witness) == syndrome
    assert states[wanted] == sum(w * (z - t) ** 2
                                 for w, z, t in zip(diag, witness, target))
    return states[wanted], witness


def schur_response(a, c, d, b, phi_a, phi_b, syndrome,
                   orthogonalization=None):
    """Minimize [x;b]^T [[A,C],[C^T,D]] [x;b] over integral x.

    Constraints are Phi_a x + Phi_b b = syndrome mod 2.  By default A
    must be positive diagonal.  Otherwise orthogonalization=(U,weights)
    must certify A=U^T diag(weights) U with U integral unimodular.  The
    wrapper checks this identity and the full block Gram PSD certificate
    A>0, S=D-C^T A^-1 C >=0.  It does not require a cyclotomic action.
    """
    a, c, d = matrix(a), matrix(c), matrix(d)
    da, db = len(a), len(d)
    if (any(len(row) != da for row in a)
            or len(c) != da or any(len(row) != db for row in c)
            or any(len(row) != db for row in d) or len(b) != db):
        raise ValueError("inconsistent block dimensions")
    b = tuple(_integer(x) for x in b)
    phi_a, syndrome = _binary_data(phi_a, syndrome, da)
    phi_b, _ = _binary_data(phi_b, syndrome, db)
    if orthogonalization is None:
        if any(a[i][j] for i in range(da) for j in range(da) if i != j):
            raise ValueError("A requires a supplied integral orthogonalization")
        u, weights = ident(da), tuple(a[i][i] for i in range(da))
    else:
        u, weights = matrix(orthogonalization[0]), tuple(map(Q, orthogonalization[1]))
    if len(u) != da or any(len(row) != da for row in u) or len(weights) != da:
        raise ValueError("inconsistent orthogonalization dimensions")
    if any(w <= 0 for w in weights) or any(x.denominator != 1 for row in u for x in row):
        raise ValueError("expected positive weights and an integral U")
    uinv = inverse(u)
    if any(x.denominator != 1 for row in uinv for x in row):
        raise ValueError("U is not integral unimodular")
    diagonal = tuple(tuple(weights[i] if i == j else Q(0)
                           for j in range(da)) for i in range(da))
    if mul(trans(u), mul(diagonal, u)) != a:
        raise ValueError("incorrect integral orthogonalization")
    p = mul(inverse(a), c)
    removed = mul(trans(c), p)
    schur = tuple(tuple(d[i][j] - removed[i][j] for j in range(db))
                  for i in range(db))
    pivots = psd_pivots(schur)
    # z=Ux, target=-UPb, and Phi_a x=(Phi_a U^-1)z.
    transformed_phi = tuple(tuple(_integer(x) % 2 for x in row)
                            for row in mul(matrix(phi_a), uinv))
    adjusted = tuple((bit - sum(h * y for h, y in zip(row, b))) % 2
                     for bit, row in zip(syndrome, phi_b))
    target = tuple(-x for x in mv(u, mv(p, b)))
    closest = nearest_coset(weights, target, transformed_phi, adjusted)
    if closest is None:
        return None
    correction, z = closest
    x = tuple(_integer(y) for y in mv(uinv, z))
    lower_value = quad(schur, b)
    value = lower_value + correction
    assert tuple((x + y) % 2 for x, y in zip(syndrome_of(phi_a, x),
                                            syndrome_of(phi_b, b))) == syndrome
    direct = quad(a, x) + 2 * sum(v * w for v, w in zip(x, mv(c, b))) + quad(d, b)
    assert value == direct
    return {"value": value, "witness_a": x, "correction": correction,
            "schur_value": lower_value, "schur_matrix": schur,
            "schur_psd_pivots": pivots, "target": target}


def brute_nearest(diag, target, phi, syndrome):
    """Independent finite comparator: every parity has a representative here."""
    best = None
    boxes = [range(Q(t).__floor__() - 2, Q(t).__floor__() + 4) for t in target]
    for z in product(*boxes):
        if syndrome_of(phi, z) == tuple(syndrome):
            value = sum(w * (x - t) ** 2 for w, x, t in zip(diag, z, target))
            if best is None or value < best:
                best = value
    return best


def power(a, exponent):
    result = ident(len(a))
    while exponent:
        if exponent & 1:
            result = mul(result, a)
        a = mul(a, a)
        exponent >>= 1
    return result


def main():
    rng = random.Random(20261201)
    cases, witnesses = 0, 0
    explicit = [((Q(1), Q(2)), (Q(1, 2), Q(-3, 2)), ((1, 1),), (1,)),
                ((Q(1), Q(1)), (Q(0), Q(0)), ((1, 1), (0, 0)), (0, 1)),
                ((Q(2),), (Q(3, 2),), (), ())]
    random_cases = []
    for _ in range(65):
        size, rank = rng.randint(1, 5), rng.randint(0, 3)
        diag = tuple(Q(rng.randint(1, 5), rng.randint(1, 4)) for _ in range(size))
        target = tuple(Q(rng.randint(-8, 8), rng.randint(1, 6)) for _ in range(size))
        phi = tuple(tuple(rng.randrange(2) for _ in range(size)) for _ in range(rank))
        syndrome = tuple(rng.randrange(2) for _ in range(rank))
        random_cases.append((diag, target, phi, syndrome))
    for diag, target, phi, syndrome in explicit + random_cases:
        actual = nearest_coset(diag, target, phi, syndrome)
        expected = brute_nearest(diag, target, phi, syndrome)
        assert (None if actual is None else actual[0]) == expected
        cases += 1
        witnesses += actual is not None

    # A nontrivial unimodular U changes both the target and the parity equations.
    u = matrix(((1, 2, 0), (0, 1, -1), (0, 0, 1)))
    weights = (Q(2, 3), Q(5, 2), Q(7, 3))
    diagonal = matrix(((weights[0], 0, 0), (0, weights[1], 0), (0, 0, weights[2])))
    a = mul(trans(u), mul(diagonal, u))
    p = matrix(((Q(1, 3), Q(-1, 2)), (Q(2, 3), Q(1, 4)), (Q(-1, 5), Q(2, 7))))
    c = mul(a, p)
    s = matrix(((Q(3, 2), Q(1, 3)), (Q(1, 3), Q(4, 3))))
    ptap = mul(trans(p), mul(a, p))
    d = tuple(tuple(s[i][j] + ptap[i][j] for j in range(2)) for i in range(2))
    pa, pb, syn = ((1, 0, 1), (1, 1, 0)), ((1, 1), (0, 1)), (1, 0)
    wrapper_cases = 0
    for b in ((0, 0), (1, -1), (-2, 1), (3, 2)):
        answer = schur_response(a, c, d, b, pa, pb, syn, (u, weights))
        best = None
        for x in product(range(-12, 13), repeat=3):
            if tuple((v + w) % 2 for v, w in zip(syndrome_of(pa, x), syndrome_of(pb, b))) != syn:
                continue
            value = quad(a, x) + 2 * sum(v * w for v, w in zip(x, mv(c, b))) + quad(d, b)
            best = value if best is None else min(best, value)
        assert answer["value"] == best
        assert answer["schur_matrix"] == s
        wrapper_cases += 1

    # Pell unit powers: enormous rational period, still only four parity costs.
    unit_inverse = matrix(((-1, 1, 0, -1), (1, -1, 1, 0),
                           (0, 1, -1, 1), (-1, 0, 1, -1)))
    pell = []
    for exponent in (1, 2, 8, 64, 512, 2048):
        aa, bb = 1, 0
        for _ in range(exponent):
            aa, bb = 3 * aa + 4 * bb, 2 * aa + 3 * bb
        assert aa * aa - 2 * bb * bb == 1 and aa % 2 == 1
        child = matrix(((aa, 0), (0, aa)))
        cross = matrix(((bb, -bb), (bb, bb)))
        v = tuple(_integer(row[0]) for row in power(unit_inverse, exponent))
        b = (v[1], v[3])
        answer = schur_response(child, cross, child, b, ((1, 1),), ((1, 1),), (1,))
        assert answer["value"] == 1
        assert answer["schur_matrix"] == matrix(((Q(1, aa), 0), (0, Q(1, aa))))
        # A second exterior point has coefficient height comparable to the period.
        exterior = (aa // 2, -bb // 3)
        second = schur_response(child, cross, child, exterior, ((1, 1),), ((1, 1),), (1,))
        pell.append({"unit_exponent": exponent, "A_bits": aa.bit_length(),
                     "fractional_target_image_order_bits": (aa * aa).bit_length(),
                     "syndrome_states_at_most": 2, "coordinate_parity_costs": 4,
                     "shortest_projection_response": str(answer["value"]),
                     "parent_kernel_minimum_from_unit_isometry": 2,
                     "second_response_numerator_bits": abs(second["value"].numerator).bit_length(),
                     "second_response_denominator_bits": second["value"].denominator.bit_length(),
                     "both_parent_energy_identities_exact": True})

    rejected = 0
    for thunk in (
        lambda: nearest_coset((0,), (0,), ((1,),), (0,)),
        lambda: schur_response(((1,),), ((2,),), ((1,),), (1,), ((1,),), ((0,),), (0,)),
        lambda: schur_response(((4,),), ((0,),), ((1,),), (0,), ((1,),), ((0,),), (0,),
                               (((2,),), (1,))),
        lambda: schur_response(((1, 1), (1, 2)), ((0,), (0,)), ((1,),), (0,),
                               ((1, 1),), ((0,),), (0,))):
        try:
            thunk()
        except ValueError:
            rejected += 1
        else:
            raise AssertionError("invalid input was accepted")
    # Semidefinite full block metrics are supported, without a strict gap claim.
    semidefinite = schur_response(((1,),), ((1,),), ((1,),), (3,), ((1,),), ((1,),), (0,))
    assert semidefinite["value"] == 0 and semidefinite["schur_psd_pivots"] == (0,)

    report = {"status": "exact conditional-response implementation; no exterior optimizer",
              "arithmetic": "integer and Fraction only",
              "nearest_coset_bruteforce_cases": cases,
              "feasible_witness_cases": witnesses,
              "unimodular_wrapper_parent_bruteforce_cases": wrapper_cases,
              "invalid_inputs_rejected": rejected,
              "ties_and_nonsurjective_syndromes_checked": True,
              "full_block_psd_schur_certificate_checked": True,
              "zero_schur_pivot_checked": True,
              "pell_large_height_cases": pell,
              "scope": "No closure under another minimization or quantum sampling success bound is claimed."}
    report["all_checks_passed"] = True
    report["source_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in (
        "nearest_coset_bruteforce_cases", "unimodular_wrapper_parent_bruteforce_cases",
        "all_checks_passed")}))


if __name__ == "__main__":
    main()
