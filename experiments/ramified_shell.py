"""Exact sparse-shell search after a certified ramified scalar change.

Works with the supplied integral action J, including nonfree modules and
noncanonical bases. Every positive result is replayed in the ORIGINAL basis.
Large radii or explicit candidate caps return RESOURCE_LIMIT, never NO.
All arithmetic is exact; no external process or shortest-vector oracle runs.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import hashlib
import json
import time

from scalar_schur import (add, congruence, identity, inverse, matmul,
                          matrix_vector, power, scale, shift_matrix, transpose)
from exact_svp import energy, ldl
from weak_scalar_collapse import psd_certificate, standard_action


def integral(v):
    return all(Q(x).denominator == 1 for x in v)


def integer_matrix(a):
    if not all(integral(row) for row in a):
        raise ValueError("matrix is not integral")
    return tuple(tuple(int(x) for x in row) for row in a)


def binary_nullspace(rows, dimension):
    """A complete F2 nullspace, with integer bit-vector rows."""
    work = [sum((int(z) & 1) << i for i, z in enumerate(row)) for row in rows]
    pivot_columns = []
    rank = 0
    for column in range(dimension):
        pivot = next((i for i in range(rank, len(work)) if (work[i] >> column) & 1), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for i in range(len(work)):
            if i != rank and (work[i] >> column) & 1:
                work[i] ^= work[rank]
        pivot_columns.append(column)
        rank += 1
    result = []
    for free in range(dimension):
        if free not in pivot_columns:
            v = 1 << free
            for i, pivot in enumerate(pivot_columns):
                if (work[i] >> free) & 1:
                    v |= 1 << pivot
            result.append(v)
    assert all(not (a & b).bit_count() % 2 for a in work for b in result)
    return tuple(result)


def syndrome(checks, v):
    bits = sum((int(x) & 1) << i for i, x in enumerate(v))
    return sum(((row & bits).bit_count() & 1) << i for i, row in enumerate(checks))


def binary_preimage(checks, target, dimension):
    """At most len(checks) coordinate columns represent every syndrome."""
    basis = {}
    for column in range(dimension):
        label = sum(((row >> column) & 1) << i for i, row in enumerate(checks))
        combination = 1 << column
        while label:
            pivot = label.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (label, combination)
                break
            label ^= basis[pivot][0]
            combination ^= basis[pivot][1]
    assert len(basis) == len(checks)
    label, combination = target, 0
    while label:
        pivot = label.bit_length() - 1
        label ^= basis[pivot][0]
        combination ^= basis[pivot][1]
    result = tuple((combination >> i) & 1 for i in range(dimension))
    assert sum(result) <= len(checks) and syndrome(checks, result) == target
    return result


def global_witness(checks, dimension):
    # Unit vectors and duplicate syndrome columns often improve the universal
    # 2e_0 witness. This is only an upper-bound improvement, not an optimizer.
    labels = {}
    for i in range(dimension):
        e = tuple(int(j == i) for j in range(dimension))
        label = syndrome(checks, e)
        if label == 0:
            return e
        if label in labels:
            j = labels[label]
            return tuple(int(k == i) - int(k == j) for k in range(dimension))
        labels[label] = i
    return (2,) + (0,) * (dimension - 1)


def squared_norm(v):
    return sum(x * x for x in v)


def sparse_ball(dimension, radius_squared):
    """Each integer point in the closed Euclidean ball, exactly once."""
    vector = [0] * dimension

    def visit(start, remaining):
        yield tuple(vector)
        for i in range(start, dimension):
            for magnitude in range(1, isqrt(remaining) + 1):
                for sign in (-1, 1):
                    vector[i] = sign * magnitude
                    yield from visit(i + 1, remaining - magnitude * magnitude)
            vector[i] = 0

    yield from visit(0, radius_squared)


def prepare(g, j, n, lower, upper, delta=None):
    d = len(g)
    if n < 2 or n & (n - 1) or not d or d % n:
        raise ValueError("n>=2 must be a power of two dividing dimension")
    if any(len(row) != d for row in g) or len(j) != d or any(len(row) != d for row in j):
        raise ValueError("square matrix dimensions must agree")
    g, j = integer_matrix(g), integer_matrix(j)
    if g != transpose(g):
        raise ValueError("Gram must be symmetric")
    lower, upper = Q(lower), Q(upper)
    if not 0 < lower <= upper:
        raise ValueError("require 0<lower<=upper")
    if power(j, n) != scale(-1, identity(d)) or congruence(g, j) != g:
        raise ValueError("invalid cyclotomic action or invariant metric")
    ldl(g)
    p = add(identity(d), j)
    pi = add(identity(d), scale(-1, j))
    s = add(identity(d), scale(-1, matmul(j, j)))
    pinv, sinv = inverse(p), inverse(s)
    assert matmul(p, pi) == s
    assert all(integral(row) for row in scale(2, pinv))
    assert all(integral(row) for row in scale(2, sinv))
    transformed = congruence(g, pinv)
    below = psd_certificate(add(transformed, scale(-lower, identity(d))))
    above = psd_certificate(add(scale(upper, identity(d)), scale(-1, transformed)))
    if not below["ok"] or not above["ok"]:
        return {"status": "REJECTED_SPECTRAL_CERTIFICATE", "lower_certificate": below,
                "upper_certificate": above}
    if delta is None:
        checks = binary_nullspace(transpose(p), d)
        assert len(checks) == d // n
        target = 0
        witness = global_witness(checks, d)
        offset = (0,) * d
        membership_inverse = pinv
    else:
        if len(delta) != d or not integral(delta):
            raise ValueError("integral delta must have full dimension")
        delta = tuple(int(x) for x in delta)
        if integral(matrix_vector(inverse(pi), delta)):
            raise ValueError("primitive class must be nonzero modulo (I-J)L")
        checks = binary_nullspace(transpose(s), d)
        assert len(checks) == 2 * (d // n)
        offset = matrix_vector(p, delta)
        target = syndrome(checks, offset)
        witness = binary_preimage(checks, target, d)
        membership_inverse = sinv
    assert any(witness) and syndrome(checks, witness) == target
    assert integral(matrix_vector(membership_inverse, tuple(x-y for x, y in zip(witness, offset))))
    original_witness = matrix_vector(pinv, witness)
    assert integral(original_witness)
    witness_energy = energy(transformed, witness)
    # Exact witness energy improves the universal upper * ||witness||^2.
    radius = witness_energy / lower
    radius_squared = radius.numerator // radius.denominator
    assert squared_norm(witness) <= radius_squared
    return {"status": "CERTIFIED", "dimension": d, "ring_rank": d // n,
            "mode": "global" if delta is None else "primitive_coset", "action": j,
            "gram": g, "P": p, "P_inverse": pinv, "S_inverse": sinv,
            "image_inverse": membership_inverse, "offset": offset, "delta": delta,
            "transformed_gram": transformed, "checks": checks, "target": target,
            "binary_codimension": len(checks), "witness": witness,
            "witness_norm_squared": squared_norm(witness), "witness_energy": witness_energy,
            "radius_squared": radius_squared, "condition_bound": upper / lower,
            "lower_certificate": below, "upper_certificate": above}


def solve(g, j, n, lower, upper, delta=None, max_radius=32, max_candidates=500000):
    data = prepare(g, j, n, lower, upper, delta)
    if data["status"] != "CERTIFIED":
        return data
    radius, d = data["radius_squared"], data["dimension"]
    public = {key: data[key] for key in ("dimension", "ring_rank", "mode", "binary_codimension",
              "condition_bound", "witness", "witness_norm_squared", "witness_energy", "radius_squared")}
    if max_radius is not None and radius > max_radius:
        return dict(public, status="RESOURCE_LIMIT", reason="certified radius exceeds configured limit")
    best, best_y = data["witness_energy"], data["witness"]
    examined = feasible = 0
    for y in sparse_ball(d, radius):
        examined += 1
        if max_candidates is not None and examined > max_candidates:
            return dict(public, status="RESOURCE_LIMIT", reason="candidate cap reached",
                        candidates_examined=examined-1)
        if not any(y) or syndrome(data["checks"], y) != data["target"]:
            continue
        feasible += 1
        value = energy(data["transformed_gram"], y)
        if (value, y) < (best, best_y):
            best, best_y = value, y
    x = matrix_vector(data["P_inverse"], best_y)
    assert integral(x)
    x = tuple(int(z) for z in x)
    assert any(x) and energy(g, x) == best
    assert integral(matrix_vector(data["image_inverse"], tuple(a-b for a,b in zip(best_y,data["offset"]))))
    if delta is not None:
        pi = add(identity(d), scale(-1, data["action"]))
        assert integral(matrix_vector(inverse(pi), tuple(a-b for a,b in zip(x,delta))))
    return dict(public, status="SOLVED", minimum=best, vector=x, transformed_vector=best_y,
                candidates_examined=examined, feasible_candidates=feasible,
                original_energy_and_coset_replayed=True, complete_radius_enumeration=True)


def jsonable(value):
    if isinstance(value, Q):
        return [value.numerator, value.denominator]
    if isinstance(value, dict):
        return {k: jsonable(v) for k,v in value.items()}
    if isinstance(value, (tuple,list)):
        return [jsonable(v) for v in value]
    return value


def main():
    start = time.monotonic()
    scalar_cases = []
    global_cases = []
    for n in (4,8,16):
        j = shift_matrix(n)
        delta_parameter, a = 3, 3*n*n
        g = add(scale(2*a-delta_parameter, identity(n)), scale(a, add(j,transpose(j))))
        lo, hi = Q(3*a,4), Q(a)
        delta = (1,)+(0,)*(n-1)
        answer = solve(g,j,n,lo,hi,delta)
        assert answer["status"] == "SOLVED"
        assert answer["minimum"] == 2*a-delta_parameter*(n-1)
        assert squared_norm(answer["vector"]) == n-1
        scalar_cases.append({"degree":n,"answer":answer})
        global_answer=solve(g,j,n,lo,hi)
        assert global_answer["status"]=="SOLVED" and global_answer["minimum"]==answer["minimum"]
        global_cases.append({"degree":n,"answer":global_answer})
    # Dense cross-module perturbation, genuine rank-two affine target.
    n,r=4,2
    j=standard_action(n,r)
    d=n*r
    u=(1,2,-1,0,2,0,1,-1)
    h=tuple(tuple(0 for _ in range(d)) for _ in range(d))
    for k in range(n):
        v=matrix_vector(power(j,k),u)
        h=add(h,tuple(tuple(x*y for y in v) for x in v))
    bound=sum(h[i][i] for i in range(d))
    a=bound*n*n
    p=add(identity(d),j)
    g=add(scale(a,matmul(transpose(p),p)),scale(-1,h))
    target=(1,0,0,0,1,0,0,0)
    dense=solve(g,j,n,Q(3*a,4),a,target)
    assert dense["status"]=="SOLVED" and dense["binary_codimension"]==4
    brute_min=None
    # Independent root-product replay: root shell2 in each nonzero module,
    # by the separate dense-H theorem. This is not a full coordinate box.
    roots=[]
    for i in range(n):
        for k in range(i+1,n):
            for si in (-1,1):
                for sk in (-1,1):
                    roots.append(tuple(si*int(t==i)+sk*int(t==k) for t in range(n)))
    pinv=inverse(p)
    piinv=inverse(add(identity(d),scale(-1,j)))
    for left in roots:
        for right in roots:
            x=matrix_vector(pinv,left+right)
            if integral(x) and integral(matrix_vector(piinv,tuple(a-b for a,b in zip(x,target)))):
                value=energy(g,x)
                brute_min=value if brute_min is None else min(brute_min,value)
    assert dense["minimum"]==brute_min
    dense_global=solve(g,j,n,Q(3*a,4),a)
    assert dense_global["status"]=="SOLVED"
    root_min=min(energy(g,matrix_vector(pinv,(0,)*n+root)) for root in roots)
    root_min=min(root_min,min(energy(g,matrix_vector(pinv,root+(0,)*n)) for root in roots))
    assert dense_global["minimum"]==root_min
    # An actual noncanonical integral module basis: J is not monomial.
    n=4
    basis=((1,1,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))
    jj=integer_matrix(matmul(inverse(basis),matmul(shift_matrix(n),basis)))
    base_g=congruence(identity(n),basis)
    pp=add(identity(n),jj)
    gg=congruence(base_g,pp)
    basis_case=solve(gg,jj,n,Q(1,3),3,(1,0,0,0))
    assert basis_case["status"]=="SOLVED" and basis_case["minimum"]==2
    # Existing nonfree order17 ideal: verify all code identities and a valid
    # sparse representative, with an honest resource refusal if radiuslarge.
    nf=json.loads(Path(__file__).with_name('nonfree_class.json').read_text())
    nf_g,nf_j=tuple(map(tuple,nf['gram'])),tuple(map(tuple,nf['action']))
    nf_p=add(identity(32),nf_j)
    nf_original=congruence(nf_g,nf_p)
    # For SPD H, 1/tr(H^-1) <=lambda_min(H), lambda_max(H)<=tr(H).
    nf_inv=inverse(nf_g)
    nf_lo=1/sum(nf_inv[i][i] for i in range(32))
    nf_hi=sum(nf_g[i][i] for i in range(32))
    nf_delta=tuple(nf['norm_three_witness'])
    nf_prepared=prepare(nf_original,nf_j,32,nf_lo,nf_hi,nf_delta)
    assert nf_prepared['status']=='CERTIFIED' and nf_prepared['binary_codimension']==2
    assert nf_prepared['witness_norm_squared']<=2
    nf_limited=solve(nf_original,nf_j,32,nf_lo,nf_hi,nf_delta,max_radius=2)
    assert nf_limited['status']=='RESOURCE_LIMIT'
    rejected=solve(((2,0),(0,2)),shift_matrix(2),2,10,11,(1,0))
    assert rejected['status']=='REJECTED_SPECTRAL_CERTIFICATE'
    capped=solve(((2,0),(0,2)),shift_matrix(2),2,1,1,(1,0),max_candidates=1)
    assert capped['status']=='RESOURCE_LIMIT'
    source=Path(__file__)
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
            [source,source.with_name('weak_scalar_collapse.py'),source.with_name('nonfree_class.json')]}
    report={"all_checks_passed":True,"scalar_strong_edges":scalar_cases,
            "global_scalar_cases":global_cases,"dense_rank_two_global_case":dense_global,
            "dense_rank_two_primitive_case":dense,"independent_root_product_minimum":brute_min,
            "noncanonical_integral_basis":basis_case,
            "nonfree_binary_certificate":{k:nf_prepared[k] for k in ['binary_codimension','witness','witness_norm_squared','radius_squared','condition_bound']},
            "nonfree_resource_limit":nf_limited,"rejected_spectral_certificate":rejected,
            "candidate_cap_is_not_NO":capped,
            "hashes":hashes,"elapsed_seconds":round(time.monotonic()-start,3),
            "scope":"Exact global/primitive search only when spectral certificate and configured resource limits permit. No universal conditioning theorem or nonfree full-enumeration claim."}
    source.with_suffix('.json').write_text(json.dumps(jsonable(report),indent=2)+'\n')
    print(json.dumps({"all_checks_passed":True,"scalar_degrees":[x['degree'] for x in scalar_cases],
                      "arbitrary_basis_and_nonfree_code_certificates_checked":True,
                      "elapsed_seconds":report['elapsed_seconds']}))


if __name__=='__main__':
    main()
