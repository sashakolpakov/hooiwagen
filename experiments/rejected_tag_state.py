"""Prepare Fourier states using only certificates that an affine tag is absent.

Run python3 experiments/rejected_tag_state.py (NumPy for the independent FFT
check). Input (n,p,omega) fixes cap 1+omega**2. A uniform choice of grade and
maximum oriented digit precedes every query. The rule keeps a necessary
small-modulus raw carry and computes no minimum. The full query needs only
the bit for its input (u,s); the cheaper variant fixes s=0 and measures a
projective slope. The shell congruence can reduce its scale checks to two.
The graded cap, auxiliary moduli, and small-input cost are explicit. The
native fixture has been used in earlier experiments.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import isqrt

import numpy as np


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def center(x,p):
    return (x+p//2)%p-p//2


def shift(mask,a,q):
    a %= q
    return ((mask<<a) | (mask>>(q-a))) & ((1<<q)-1)


def price(weights, p, e, first, u, q, target=None):
    """All surviving symbol bits, or just a Boolean for one requested symbol."""
    # Alternate two independently necessary raw-carry tests by a known function
    # of u. Every native word of this orientation survives whichever is chosen.
    aux = (5,7)[sum(u)%2]
    limit = isqrt(e*dot(weights,weights))//p
    allowed = {p*j%aux for j in range(-min(limit,aux),min(limit,aux)+1)}
    layer = {(first**2,weights[0]*first%aux):1}
    visits,peak = 0,1
    for h,tag in zip(weights[1:-1],u[:-1],strict=True):
        following = {}
        for (used,a),mask in layer.items():
            radius = min(first,isqrt(e-used))
            for digit in range(-radius,radius+1):
                visits += 1
                key = used+digit**2,(a+h*digit)%aux
                following[key] = following.get(key,0) | shift(mask,digit*tag,q)
        layer = following
        peak = max(peak,len(layer))
    answer = 0
    for (used,a),mask in layer.items():
        d = isqrt(e-used)
        if d*d!=e-used or d>first:
            continue
        for digit in ((0,) if d==0 else (-d,d)):
            visits += 1
            if (a+weights[-1]*digit)%aux not in allowed:
                continue
            if target is None:
                answer |= shift(mask,u[-1]*digit,q)
            elif (mask >> ((target-u[-1]*digit)%q)) & 1:
                return True,visits,peak
    return (answer if target is None else False),visits,peak


def direction(v,q):
    lead = next(x for x in v if x)
    return tuple(x*pow(lead,-1,q)%q for x in v)


def law(absent, size, q):
    # absent[j] counts negative answers at the tested symbol difference j.
    return Fraction(4*(q*sum(c*c for c in absent)-sum(absent)**2),size**2)


def arm(weights,p,e,first,q):
    d = len(weights)-1
    us = list(product(range(q),repeat=d))
    nr = len(us)
    masks = []
    sparse_absent = []
    full_cost = sparse_cost = peak = 0
    full_max = sparse_max = 0
    for u in us:
        mask,cost,width = price(weights,p,e,first,u,q)
        full_cost += cost
        full_max = max(full_max,cost)
        peak = max(peak,width)
        present,scost,_ = price(weights,p,e,first,u,q,0)
        sparse_cost += scost
        sparse_max = max(sparse_max,scost)
        assert present == bool(mask&1)
        masks.append(mask)
        sparse_absent.append(not present)
    rejections = [q-mask.bit_count() for mask in masks]
    joint_size = nr*q
    delta = Fraction(sum(rejections),joint_size)
    delta0 = Fraction(sum(sparse_absent),nr)
    # Exact classical audits of the ideal circuits. A physical run performs the
    # negative test, flips the phase, uncomputes, applies the Fourier transform
    # and verifies only its measured frequency or up to q-1 rescalings.
    failed_tag_register = Fraction(sum((q-2*c)**2 for c in rejections),nr*q*q)
    full_law,sparse_law = {},{}
    for x in us:
        hist = [0]*q
        sparse_hist = [0]*q
        for u,mask,neg in zip(us,masks,sparse_absent):
            b = dot(u,x)%q
            for j in range(q):
                hist[j] += not ((mask>>((b+j)%q))&1)
            if neg:
                sparse_hist[b] += 1
        full_law[x] = law(hist,joint_size,q)
        if any(x) and direction(x,q)==x:
            sparse_law[x] = law(sparse_hist,nr,q)
    zero_outcome = (1-2*delta0)**2
    assert sum(full_law.values())+failed_tag_register == 1
    assert sum(sparse_law.values())+zero_outcome == 1
    # Independent signed DFT of both actual phase arrays (all frequencies).
    phases = np.array([[1 if mask&(1<<s) else -1 for s in range(q)]
                       for mask in masks]).reshape((q,)*(d+1))
    spectrum = abs(np.fft.fftn(phases)/joint_size)**2
    sparse_spectrum = abs(np.fft.fftn(phases[...,0])/nr)**2
    for x,probability in full_law.items():
        total = sum(spectrum[tuple(-k*y%q for y in x)+(k,)] for k in range(1,q))
        assert abs(total-float(probability))<1e-12
    for x,probability in sparse_law.items():
        total = sum(sparse_spectrum[tuple(k*y%q for y in x)] for k in range(1,q))
        assert abs(total-float(probability))<1e-12

    native = []
    real_lines = set()
    for x,probability in full_law.items():
        word = (first,)+tuple(center(y,q) for y in x)
        if max(map(abs,word))>first or dot(word,word)!=e or dot(weights,word)%p:
            continue
        # A zero tail is handled directly at that arm by testing the axis.
        # It does not occur in this fixture, since first<p and h[0]=1.
        assert any(x)
        assert all((mask>>(dot(x,u)%q))&1 for u,mask in zip(us,masks))
        assert probability >= 4*delta**2/(q-1)
        native.append((word,probability))
        line = direction(x,q)
        assert sparse_law[line] >= 4*delta0**2/(q-1)
        real_lines.add(line)
    # For each measured direction solve its true shell condition in the field.
    # This tiny replay tabulates the square roots once per q. Equivalently use
    # modular square roots without scanning q on a larger odd prime.
    square_roots = {}
    for scale in range(1,q):
        square_roots.setdefault(scale*scale%q,[]).append(scale)
    rhs = (e-first**2)%q
    cost_by_direction = Counter()
    verified_lines = set()
    for w in sparse_law:
        norm = dot(w,w)%q
        if norm:
            scales = square_roots.get(rhs*pow(norm,-1,q)%q,[])
        else:
            scales = () if rhs else range(1,q)
        cost_by_direction[len(scales)] += 1
        for scale in scales:
            candidate = (first,)+tuple(center(scale*v,q) for v in w)
            if max(map(abs,candidate))<=first and dot(candidate,candidate)==e and dot(weights,candidate)%p==0:
                verified_lines.add(w)
    assert verified_lines == real_lines
    if rhs:
        assert max(cost_by_direction)<=2
    success = sum((v for _,v in native),Fraction(0))
    sparse_success = sum((sparse_law[a] for a in real_lines),Fraction(0))
    return {"e":e,"first":first,"q":q,"uniform_u":nr,"joint_sign_slots":joint_size,
            "coherent_forward_price_max_transitions":[full_max,sparse_max],
            "classical_cached_transition_audit":[full_cost,sparse_cost],"peak_counters":peak,
            "rejection_density":str(delta),"sparse_rejection_density":str(delta0),
            "per_native_ground_bound":str(4*delta**2/(q-1)),
            "per_native_projective_line_bound":str(4*delta0**2/(q-1)),
            "unconditional_native_mass":str(success),"sparse_unconditional_native_mass":str(sparse_success),
            "wrong_slope_mass":str(1-failed_tag_register-success),"failure_tag_frequency_zero":str(failed_tag_register),
            "sparse_scale_checks_per_projective_direction":dict(cost_by_direction),
            "sparse_wrong_line_mass":str(1-zero_outcome-sparse_success),"sparse_zero_frequency_mass":str(zero_outcome),
            "native_output_words":[(a,str(v)) for a,v in native]}


def replay():
    n,p,omega = 4,41,3
    assert pow(omega,n,p)==p-1
    weights = tuple(center(pow(omega,i,p),p) for i in range(n))
    cap = 1+omega**2
    # These are all possible maximum absolute digits at each grade. Rotate and
    # negate any native word to place one maximum with positive sign at zero.
    schedules = []
    for e in range(1,cap+1):
        q = 5 if 2*isqrt(e)<5 else 7
        sub = [arm(weights,p,e,a,q) for a in range(1,isqrt(e)+1) if n*a*a>=e]
        schedules.append(sub)
    # Separate exhaustive physical control, including a direct small-chart
    # alternative: verify each orientation candidate in the original prime.
    checks = 0
    counts = Counter()
    for x in product(range(-isqrt(cap),isqrt(cap)+1),repeat=n):
        checks += 1
        grade = dot(x,x)
        if 1<=grade<=cap and dot(weights,x)%p == 0:
            counts[grade] += 1
    mu = min(counts)
    selected = schedules[mu-1]
    assert mu==7 and len(selected)==1
    a=selected[0]["first"]
    direct = [x for x in product(range(-a,a+1),repeat=n)
              if x[0]==a and dot(x,x)==mu]
    assert len(direct)==8
    cohorts = {}
    for aux in (5,7):
        limit = isqrt(mu*dot(weights,weights))//p
        allowed = {p*j%aux for j in range(-limit,limit+1)}
        cohorts[aux] = {x for x in direct if dot(weights,x)%aux in allowed}
    intersection = set.intersection(*cohorts.values())
    actual = {x for x in direct if dot(weights,x)%p==0}
    assert all(actual < records for records in cohorts.values())
    assert {word for word,_ in selected[0]["native_output_words"]}==actual
    return {"input":[n,p,omega],"cap_from_X_minus_omega":cap,"grade_prior":"uniform 1..cap",
            "orientation_prior":"uniform over listed maximum digits of each grade",
            "arms_priced":sum(map(len,schedules)),
            "all_grades_cached_forward_price_transitions":[sum(a["classical_cached_transition_audit"][i]
                for arms in schedules for a in arms) for i in range(2)],
            "minimum_grade":mu,"minimum_arms": selected,
            "unconditional_ground_with_grade_prior":[str(sum((Fraction(a[key]) for a in selected),
                start=Fraction(0))/(cap*len(selected))) for key in ("unconditional_native_mass","sparse_unconditional_native_mass")],
            "physical_audit":{"cube_scanned":checks,"minimum_shell_words":counts[mu],
               "oriented_physical_grade_size":len(direct),"native_oriented":len(actual),
               "outer_grade_sizes":{a:len(v) for a,v in cohorts.items()},
               "direct_outer_intersection_size":len(intersection),
               "foreign_in_direct_intersection":len(intersection-actual)}}


if __name__=="__main__":
    print(json.dumps(replay(),indent=2))
