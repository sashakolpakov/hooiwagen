"""Deterministic trace-symbol lists and affine Reed--Solomon readout.

Run python3 experiments/trace_curve_targets.py. Two free physical digits are
packed into an element of F_(q^2), and a third digit is the linear coefficient.
The same input-dependent negative tests as in rejected_tag_state.py price
every curve position, using a small raw-carry counter and the tested tag.
No physical word or correctly predicted site is supplied to interpolation.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import isqrt

from rejected_tag_state import center, dot, price


class QuadraticField:
    """a+T*b with T^2 a fixed nonsquare, represented by a+q*b."""
    def __init__(self,q):
        self.q = q
        self.order = q*q
        self.discriminant = next(d for d in range(2,q) if pow(d,(q-1)//2,q)==q-1)

    def pack(self,a,b=0):
        return a % self.q + self.q*(b % self.q)

    def add(self,x,y):
        return self.pack(x%self.q+y%self.q, x//self.q+y//self.q)

    def sub(self,x,y):
        return self.pack(x%self.q-y%self.q, x//self.q-y//self.q)

    def mul(self,x,y):
        a,b = x%self.q,x//self.q
        c,d = y%self.q,y//self.q
        return self.pack(a*c+self.discriminant*b*d,a*d+b*c)

    def inverse(self,x):
        a,b = x%self.q,x//self.q
        scale = pow((a*a-self.discriminant*b*b)%self.q,-1,self.q)
        return self.pack(a*scale,-b*scale)

    def trace(self,x):
        return (2*x)%self.q


def decode_arm(weights,p,e,first,q):
    field = QuadraticField(q)
    points = range(field.order)
    theta = field.pack(0,1)
    assert all(field.mul(v,field.inverse(v))==1 for v in points if v)
    trace_rows = [tuple(field.trace(field.mul(b,v)) for v in points) for b in points]
    # The native input alone fixes all trial arms, trace weights and lists.
    # Cache the complete q-bit mask returned by one unmarked DP computation.
    cache = {}
    lists = []
    scalar_symbols = set()
    trace_probes = transitions = peak = 0
    for lam in points:
        possible = set(points)
        for b in points:
            u = (field.trace(b),field.trace(field.mul(b,theta)),trace_rows[b][lam])
            if u not in cache:
                mask,work,width = price(weights,p,e,first,u,q)
                cache[u] = mask
                transitions += work
                peak = max(peak,width)
            keep = set()
            for v in possible:
                s = trace_rows[b][v]
                trace_probes += 1
                scalar_symbols.add((u,s))
                if cache[u] & (1<<s):
                    keep.add(v)
            possible = keep
        lists.append(possible)

    # Affine outer code: two distinct positions determine BOTH coefficients.
    # Interpolate at two smallest lists; test other positions by membership.
    histogram = dict(sorted(Counter(len(L) for L in lists).items()))
    result = {"grade":e,"first":first,"q":q,"extension_order":field.order,
              "nonsquare":field.discriminant,"list_size_histogram":histogram,
              "inner_direction_visits":field.order**2,"inner_tested_symbols":trace_probes,
              "distinct_binary_predicates":len(scalar_symbols),"distinct_unmarked_mask_calls":len(cache),
              "scalar_dp_transitions":transitions,"peak_dp_counters":peak,
              "interpolations":0,"outer_list_checks":0,"passing_outer_curves":0,
              "physical_grade_candidates":0,"native_words":[]}
    if not all(lists):
        return result
    mass = sum(Fraction(1,len(L)) for L in lists)
    result["reciprocal_list_sum"] = str(mass)
    if mass>1:
        # Sum all pair collisions at the Q positions. Distinct affine functions
        # coincide at most once, giving (mass-1)*num_curves <= Q-1.
        bound = (field.order-1)/(mass-1)
        result["curve_count_bound"] = bound.numerator//bound.denominator
    l0,l1 = sorted(points,key=lambda x:(len(lists[x]),x))[:2]
    denom_inverse = field.inverse(field.sub(l1,l0))
    result["interpolation_positions"] = [l0,l1]
    result["interpolation_list_sizes"] = [len(lists[l0]),len(lists[l1])]
    for v0,v1 in product(sorted(lists[l0]),sorted(lists[l1])):
        result["interpolations"] += 1
        slope = field.mul(field.sub(v1,v0),denom_inverse)
        intercept = field.sub(v0,field.mul(l0,slope))
        for lam in points:
            result["outer_list_checks"] += 1
            if field.add(intercept,field.mul(lam,slope)) not in lists[lam]:
                break
        else:
            result["passing_outer_curves"] += 1
            # The second block has a single free digit, hence zero padding.
            if slope//q:
                continue
            w = (first,center(intercept%q,q),center(intercept//q,q),center(slope,q))
            if max(map(abs,w))>first or dot(w,w)!=e:
                continue
            result["physical_grade_candidates"] += 1
            if dot(w,weights)%p==0:
                result["native_words"].append(w)
    assert mass<=1 or result["passing_outer_curves"] <= result["curve_count_bound"]
    return result


def replay():
    n,p,omega = 4,41,3
    assert pow(omega,n,p)==p-1
    weights = tuple(center(pow(omega,i,p),p) for i in range(n))
    cap = 1+omega**2
    stages = []
    for e in range(1,cap+1):
        q = 5 if 2*isqrt(e)<5 else 7
        # Any nonzero native word can be signed and rotated to have this
        # maximum digit in its first coordinate; no location is prescribed.
        arms = [decode_arm(weights,p,e,a,q) for a in range(1,isqrt(e)+1) if n*a*a>=e]
        stages.extend(arms)
        if any(a["native_words"] for a in arms):
            break
    else:
        raise AssertionError("No verified candidate through the input cap")

    # Independent small control, executed once search has already returned.
    reference = set()
    visits = 0
    for w in product(range(-isqrt(e),isqrt(e)+1),repeat=n):
        visits += 1
        if any(w) and dot(w,w)<=e and dot(w,weights)%p==0:
            assert dot(w,w)==e
            reference.add(w)
    canonical = {w for w in reference if w[0]==max(map(abs,w))}
    assert {w for row in stages for w in row["native_words"]} == canonical
    assert len(reference)==8 and e==7
    return {"native_input":[n,p,omega],"cap_from_X_minus_omega":cap,"stages":stages,
            "all_priced_arms":len(stages),"total_work":{
                key:sum(row[key] for row in stages) for key in
                ("inner_direction_visits","inner_tested_symbols","distinct_binary_predicates",
                 "distinct_unmarked_mask_calls","scalar_dp_transitions","interpolations","outer_list_checks")},
            "audited_minimum":e,"reference_cube_visits":visits,"signed_minimum_shell_size":len(reference)}


if __name__=="__main__":
    print(json.dumps(replay(),indent=2))
