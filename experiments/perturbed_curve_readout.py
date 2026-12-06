"""List-decode ordinary perturbed scalar prices along one modular moment curve.

Run python3 experiments/perturbed_curve_readout.py (python-flint). At each grade
both scalar oracles keep two of seven intermediate residue colors. One uses
the original prime counter and one only a modulus-seven relaxation. Both
return a single integer or zero. The anchor,
queries and list threshold are fixed using the input before the shell audit.
The small fixture was studied previously. The relaxation is a separate control
selected after the first run. Its agreement frequency on other inputs is unknown.
"""

import json
from itertools import product
from math import isqrt
from random import Random

from flint import nmod_mat, nmod_mpoly_ctx

from perturbed_carry_readout import centered, dot, exact_shell, scalar_carry, stability_audit


def least_prime(lower):
    p = lower
    while any(p % j == 0 for j in range(2,isqrt(p)+1)):
        p += 1
    return p


def curve_input(n,p,omega):
    bound = 1+omega**2                       # X-omega is native
    q = least_prime(max(2*isqrt(bound)+1, 64*n))
    anchor_box = 1024*n*bound*q               # Selected before querying any grade
    generator = Random(p)
    anchor = tuple(generator.randrange(1,anchor_box+1) for _ in range(n))
    offsets = [tuple(pow(point,j,q) for j in range(1,n+1)) for point in range(q)]
    return bound,q,anchor,offsets


def monomials(n,q):
    weighted_degree = 0
    while True:
        powers = [(i,j) for j in range(weighted_degree//n+1)
                  for i in range(weighted_degree-n*j+1)]
        if len(powers)>q:
            return weighted_degree,powers
        weighted_degree += 1


def evaluate(coefficients,x,q):
    value = 0
    for c in reversed(coefficients):
        value = (value*x+c) % q
    return value


def sudan(outputs, n, q):
    # Any degree-n curve matching more than D symbol pairs divides every
    # nonzero interpolant of weighted degree <=D through the received points.
    degree,powers = monomials(n,q)
    matrix = nmod_mat([[pow(x,i,q)*pow(s,j,q)%q for i,j in powers]
                       for x,s in enumerate(outputs)],q)
    basis,nullity = matrix.nullspace()
    assert nullity>0
    ideal = nmod_mpoly_ctx.get(("x","y"),q)
    coefficients = [int(basis[i,0]) for i in range(len(powers))]
    poly = ideal.from_dict({key:c for key,c in zip(powers,coefficients) if c})
    assert poly and all(sum(c*pow(x,i,q)*pow(outputs[x],j,q)
                            for c,(i,j) in zip(coefficients,powers))%q == 0 for x in range(q))
    content,factors = poly.factor()
    product = ideal.constant(content)
    candidates = []
    for factor,multiplicity in factors:
        product *= factor**multiplicity
        data = {key:int(c) for key,c in factor.to_dict().items()}
        y_coefficient = data.get((0,1),0)
        if not y_coefficient or any(j and (i,j)!=(0,1) for i,j in data):
            continue
        if any(i>n for i,j in data):
            continue
        vector = tuple(-data.get((i,0),0)*pow(y_coefficient,-1,q)%q for i in range(n+1))
        agreement = sum(evaluate(vector,x,q)==s for x,s in enumerate(outputs))
        if agreement>degree:
            candidates.append((vector,agreement))
    assert product == poly
    return candidates, {"weighted_degree":degree,"agreement_required":degree+1,
                        "matrix_rows":q,"matrix_cols":len(powers), "nullity":nullity,
                        "irreducible_factors":len(factors), "listed":len(candidates)}


def auxiliary_carry(weights,p,grade,tags,colors):
    """Keep only a small residue counter; a final interval bounds the raw carry."""
    max_carry = isqrt(dot(weights,weights)*grade)//p
    # The emitted set is also obtainable in O(colors) without a carry scan.
    targets = ({j*p % colors for j in range(-max_carry,max_carry+1)}
               if 2*max_carry+1 < colors else set(range(colors)))
    assert p % colors              # The fixture uses distinct prime moduli.
    layer = {(0,0): 0}
    steps,peak = 0,1
    tag_sum = sum(tags)
    for i,(h,t) in enumerate(zip(weights,tags)):
        following = {}
        for (e,a),value in layer.items():
            radius = isqrt(grade-e)
            for digit in range(-radius,radius+1):
                steps += 1
                b = (a+digit*h)%colors
                if i+1==len(weights)//2 and (b-tag_sum)%colors >= 2:
                    continue
                key = e+digit**2,b
                next_value = value+digit*(h+p*t)
                if key not in following or next_value < following[key]:
                    following[key] = next_value
        layer = following
        peak = max(peak,len(layer))
    raw = min((price for (e,b),price in layer.items() if e==grade and b in targets),default=0)
    return raw//p,steps,peak


def replay(price=scalar_carry):
    n,p,omega = 4,41,3
    assert pow(omega,n,p) == p-1
    weights = tuple(centered(pow(omega,i,p),p) for i in range(n))
    bound,q,anchor,offsets = curve_input(n,p,omega)
    stages = []
    for grade in range(1,bound+1):
        raw = []
        work = 0
        peak = 0
        for u in offsets:
            tags = tuple(a+b for a,b in zip(anchor,u))
            scalar,visits,state_count = price(weights,p,grade,tags,7)
            raw.append(scalar)
            work += visits
            peak = max(peak,state_count)
        candidates, decoder = sudan([v%q for v in raw],n,q)
        verified = []
        for poly,agreement in candidates:
            digits = tuple(centered(c,q) for c in poly[1:])
            if dot(digits,digits)==grade and dot(digits,weights)%p==0:
                verified.append((digits,poly[0],agreement))
        stages.append({"grade":grade,"queries":q,"scalar_dp_transitions":work,
                       "peak_dp_states":peak,"decoder":decoder,"physically_verified":verified})
        if verified:
            break
    else:
        raise AssertionError("No verified native word in the input-derived cap")

    # Separate reference check. No winning site, digits, intercept, agreement
    # pattern, or shell was supplied to the price circuit or the list decoder.
    native = exact_shell(weights,p,grade)
    assert all(not exact_shell(weights,p,e) for e in range(1,grade))
    winner,intercept,margin = stability_audit(native,weights,p,anchor,q)
    truth = [intercept+dot(winner,u) for u in offsets]
    good = sum(a==b for a,b in zip(raw,truth))
    good_mod = sum((a-b)%q==0 for a,b in zip(raw,truth))
    assert (winner,intercept%q,good_mod) in verified
    assert good>decoder["weighted_degree"] and 2*good<q
    unrestricted = min((x for x in product(range(-isqrt(grade),isqrt(grade)+1),repeat=n)
                        if dot(x,x)==grade),
                       key=lambda x:dot(weights,x)+p*dot(anchor,x))
    all_native_agreements = {str(x):sum((value-dot(x,u)-dot(anchor,x)-dot(weights,x)//p)%q==0
                                          for value,u in zip(raw,offsets)) for x in native}
    return {
        "input": [n,p,omega], "counter":p if price is scalar_carry else 7, "native_input_bound":bound,"curve_field":q,
        "anchors_tested":1,"anchor":anchor,"stride":1,"transfer_colors_kept":[0,1],
        "transfer_color_modulus":7,"stages":stages,"total_ordinary_queries":q*len(stages),
        "total_dp_transitions":sum(s["scalar_dp_transitions"] for s in stages),
        "full_physical_audit":{"native_box_points_scanned_through_grade":
                               sum((2*isqrt(e)+1)**n for e in range(1,grade+1)),
                               "extra_unrestricted_anchor_box_points":(2*isqrt(grade)+1)**n,
                               "unrestricted_anchor_minimizer_matches_native":unrestricted==winner,
                               "minimum":grade,"native_grade_size":len(native),
                               "full_offset_cube_stability_margin":margin,"stable_winner":winner,
                               "true_intercept_mod_q":intercept%q,"exactly_correct_scalar_queries":good,
                               "correct_mod_q_queries":good_mod,
                               "distinct_error_residues":len(set((v-t)%q for v,t in zip(raw,truth))),
                               "native_word_agreements_at_their_true_intercepts":all_native_agreements}
    }


if __name__ == "__main__":
    print(json.dumps({"native_counter":replay(), "auxiliary_counter":replay(auxiliary_carry)},indent=2))
