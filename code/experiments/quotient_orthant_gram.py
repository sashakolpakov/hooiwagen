"""Orthant-pair preparation on Z/17 x (Z/2)^2.

A scalar character transfer computes each chart norm, with two digit-dependent
character choices. A final independent enumeration checks every chart, the
global normalization, signed rotations, the minimum and its probability.
Requires python-flint. Run with --source-only to omit the final enumeration.
"""

import argparse
from functools import cache
from itertools import product
from math import isqrt

from flint import acb, arb, ctx
from joint_orthant_state import ChildEnvelope


N = 4
INCUMBENT = (4, -2, 0, 0)
EVALUATIONS = (1, 2, 4, 8)
FEATURES = tuple(product((0, 1, 2, 4), range(2), range(2)))
CHARTS = tuple(product(range(N), (-1, 1), (False, True)))


def norm(word):
    return sum(t*t for t in word)


def syndrome(word):
    prime = sum(h*t for h,t in zip(EVALUATIONS,word)) % 17
    return prime, sum(word[::2]) % 2, sum(word[1::2]) % 2


def orthant_signs(pivot, sign, is_left):
    return tuple(sign if i == pivot else
                 (1 if (i > pivot) == is_left else -1) for i in range(N))


@cache
def phase(exponent):
    # Every character of this quotient has order dividing 34.
    return (acb(2*(exponent % 34))/34).exp_pi_i()


def geometric(z, length):
    """Return (z^length, 1 + ... + z^(length-1)) by binary doubling."""
    if not length:
        return acb(1),acb(0)
    a,s = geometric(z,length//2)
    squared, combined = a*a, s*(1+a)
    if length % 2:
        return squared*z, combined+squared
    return squared,combined


def effective(character, left_positive, right_positive):
    g, even, odd = character
    if g == 2 and left_positive:
        g = 5
    if g == 4 and right_positive:
        g = 7
    return g,even,odd


def difference(a,b):
    return ((a[0]-b[0]) % 17,(a[1]-b[1]) % 2,(a[2]-b[2]) % 2)


class ChartTransfer:
    def __init__(self, threshold):
        self.envelope = ChildEnvelope(N, threshold)
        self.arm_calls = 0

    @cache
    def arm(self, signs, character, limits):
        self.arm_calls += 1
        costs = self.envelope
        k = costs.buckets
        prev = [acb(1)] + [acb(0)]*k
        g, even, odd = character
        for i,h in enumerate(EVALUATIONS):
            lo,hi = limits[i]
            z = phase(signs[i]*(2*g*h + 17*(odd if i%2 else even)))
            cur = [acb(0) for _ in range(k+1)]
            for cost,width in costs.occupied:
                first = max(lo,costs.starts[cost])
                last = min(hi,costs.starts[cost]+width-1)
                if last < first:
                    continue
                coefficient = geometric(z,first)[0]*geometric(z,last-first+1)[1]
                for q in range(cost,k+1):
                    cur[q] += coefficient*prev[q-cost]
            prev = cur
        return sum(prev,acb(0))

    def chart_norm(self, chart, first_left_bound=None):
        pivot,sign,left_zero = chart
        max_digit = self.envelope.starts[-1]-1
        left_signs = orthant_signs(pivot,sign,True)
        right_signs = orthant_signs(pivot,sign,False)
        total = arb(0)
        for left_positive,right_positive in product((False,True),repeat=2):
            left = [(0,max_digit)]*N
            right = [(0,max_digit)]*N
            left[pivot] = (0,0) if left_zero else (1,max_digit)
            right[pivot] = (1,max_digit) if left_zero else (0,max_digit)
            left[(pivot+1)%N] = (1,max_digit) if left_positive else (0,0)
            right[(pivot+2)%N] = (1,max_digit) if right_positive else (0,0)
            if first_left_bound is not None:
                lo,hi = left[0]
                left[0] = max(lo,first_left_bound[0]),min(hi,first_left_bound[1])
            if any(lo>hi for lo,hi in left+right):
                continue
            active = [effective(c,left_positive,right_positive) for c in FEATURES]
            for j,c in enumerate(active):
                for k,d in enumerate(active[:j+1]):
                    f = difference(c,d)
                    value = (self.arm(left_signs,f,tuple(left))*
                             self.arm(right_signs,f,tuple(right))).real
                    total += (1 if j==k else 2)*value
        return total/(len(FEATURES)**2)


def audit(threshold, norms, denominator):
    # Use the original signed coefficient lattice to identify the minimum.
    width = isqrt(threshold)
    native = [x for x in product(range(-width,width+1),repeat=N)
              if 0 < norm(x) <= threshold and syndrome(x) == (0,0,0)]
    minimum = min(map(norm,native))
    ground = {x for x in native if norm(x) == minimum}
    assert minimum < threshold
    x0 = min(ground)
    orbit = set()
    for _ in range(2*N):
        orbit.add(x0)
        x0 = (-x0[-1],)+x0[:-1]
    assert len(orbit) == 2*N and orbit <= ground

    # The two parity characters sum to zero unless the full parity check passes.
    # This independent evaluation uses an explicit original word and four phases.
    @cache
    def direct_weight(r,left_positive,right_positive):
        primes = (0,1,5 if left_positive else 2,7 if right_positive else 4)
        amplitude = sum((phase(2*g*r) for g in primes),acb(0))/4
        return amplitude.real**2+amplitude.imag**2

    half = (threshold+1)//2
    magnitudes = [a for a in product(range(isqrt(half)+1),repeat=N) if norm(a)<=half]
    successful = 0
    proposals = 0
    two_flags = 0
    found = set()
    for chart in CHARTS:
        i,sign,left_zero = chart
        direct = arb(0)
        for a in magnitudes:
            if (a[i] == 0) != left_zero:
                continue
            for b in magnitudes:
                if left_zero and not b[i]:
                    continue
                proposals += 1
                # Direct construction uses complementary signs off the pivot.
                x = tuple((b[j]-a[j] if j<i else a[j]-b[j]) if j!=i
                          else sign*(a[j]+b[j]) for j in range(N))
                r,even,odd = syndrome(x)
                if even or odd:
                    continue
                direct += direct_weight(r,bool(a[(i+1)%N]),bool(b[(i+2)%N]))
                if r or norm(a)+norm(b)+2*a[i]*b[i] > threshold:
                    continue
                assert x in native
                two_flags += 1
                if norm(x) == minimum:
                    successful += 1
                    found.add(x)
        assert direct.overlaps(norms[chart]), (chart,direct,norms[chart])
    assert found == ground and successful >= 2*N
    print(f"independent signed minimum {minimum}, {len(ground)} distinct ground words, "
          f"{proposals} chart proposals, {two_flags} pairs passing both flags, "
          f"{successful} ground pairs, measured mass {arb(successful)/denominator}")


def run(source_only):
    # These three lifts prove that the source quotient really is the product.
    assert syndrome((18,0,0,0)) == (1,0,0)
    assert syndrome((17,0,0,0)) == (0,1,0)
    assert syndrome((0,17,0,0)) == (0,0,1)
    assert syndrome(INCUMBENT) == (0,0,0) and any(INCUMBENT)
    threshold = norm(INCUMBENT)
    transfer = ChartTransfer(threshold)
    norms = {chart:transfer.chart_norm(chart) for chart in CHARTS}
    denominator = sum(norms.values(),arb(0))
    root_calls = transfer.arm_calls
    assert denominator > 0
    print(f"subgroup checks (17,2,2), feasible input {INCUMBENT}, T={threshold}, "
          f"{len(CHARTS)} labeled chart versions, {len(FEATURES)} features, "
          f"{root_calls} distinct scalar arm transfers")
    print(f"input-computed Z {denominator}, pre-audit ground bound {arb(2*N)/denominator}")

    # Check the two children of the leading left magnitude bit over every chart.
    limit = transfer.envelope.starts[-1]-1
    pivot = 1<<(limit.bit_length()-1)
    for chart in CHARTS:
        low = transfer.chart_norm(chart,(0,pivot-1))
        high = transfer.chart_norm(chart,(pivot,limit))
        assert (low+high).overlaps(norms[chart])
    print(f"all first-bit partitions agree, {transfer.arm_calls-root_calls} extra "
          "distinct scalar arm transfers")
    if not source_only:
        audit(threshold,norms,denominator)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-only",action="store_true")
    args = parser.parse_args()
    ctx.prec = 128
    run(args.source_only)
