"""Price a native pivot state with word-dependent signed-root decompositions.

Each signed root v participates when q(v+x) <= q(x)+1. The trial word
x=(a,y) pays the coherent chirp |sum_v chi(g E(v) E(x))|^2. Sum out a,
and append the actual native digit. Gauge selection sees only total weights.
Direct enumeration below is an independent final mass audit. Requires python-flint;
the optional trained and shell modes also use numpy.
"""

import argparse
from collections import Counter
from functools import cache
from math import isqrt

from flint import acb, arb, ctx
from fourier_shell_selection import validate_native
from native_full_lane_join import energy, integer_ball, kernel_incumbent
from native_interval_progressions import centered


class SelfJoin:
    def __init__(self, n, p, root, cap):
        self.prime = p
        self.weights = [pow(root, i, p) for i in range(n)]
        self.cap = cap
        self.tags = [(i, s, s * h % p) for i, h in enumerate(self.weights)
                     for s in (-1, 1)]
        assert len(set(h for _, _, h in self.tags)) == len(self.tags)
        self.cost = Counter()

    @cache
    def phase(self, t):
        return (acb(2 * t) / self.prime).exp_pi_i()

    def transfer(self, tail_prefix, frequency, gates, by_energy=False):
        """Real part of the signed-window Fourier coefficient of the input ball."""
        by_site = {}
        for index, sign, strict in gates:
            by_site.setdefault(index, []).append((sign, strict))

        def allowed(index, digit):
            return all(digit*sign < 0 if strict else digit*sign <= 0
                       for sign, strict in by_site.get(index, ()))

        prev = [acb(1)] + [acb(0)] * self.cap
        for i, h in enumerate(self.weights):
            cur = [acb(0) for _ in range(self.cap+1)]
            choices = ([tail_prefix[i-1]] if 1 <= i <= len(tail_prefix)
                       else range(-isqrt(self.cap), isqrt(self.cap)+1))
            for digit in choices:
                if not allowed(i,digit):
                    continue
                phase = self.phase((frequency*h*digit) % self.prime)
                q = digit*digit
                for e in range(q, self.cap+1):
                    cur[e] += prev[e-q] * phase
            prev = cur
        if not any(tail_prefix) and all(allowed(i,0) for i in range(1,len(self.weights))):
            for a in range(-isqrt(self.cap), isqrt(self.cap)+1):
                if allowed(0,a):
                    prev[a*a] -= self.phase((frequency*a) % self.prime)
        self.cost["tag_pair_transfers"] += 1
        if by_energy:
            return [value.real for value in prev]
        return sum(prev,acb(0)).real

    def branch_mass(self, tail_prefix, gauge):
        total = arb(0)
        self.cost["prefix_calls"] += 1
        for j, (i1, s1, r1) in enumerate(self.tags):
            for k, (i2, s2, r2) in enumerate(self.tags[:j+1]):
                frequency = gauge * (r1-r2) % self.prime
                value = self.transfer(tail_prefix, frequency,
                                      [(i1,s1,False),(i2,s2,False)])
                total += (1 if j == k else 2) * value
        return total

    def gram(self, gauges, prefix=(), by_energy=False):
        """Entry for pooled correcting-root features at two input gauges."""
        n = len(self.weights)
        blocks = [[[arb(0) for _ in gauges] for _ in gauges]
                  for _ in range(self.cap+1 if by_energy else 1)]
        for j,g in enumerate(gauges):
            for k,h in enumerate(gauges[:j+1]):
                totals = [arb(0) for _ in blocks]
                for i,s,r in self.tags:
                    for l,t,u in self.tags:
                        if i == l and s != t:
                            continue
                        freq = (g*r-h*u) % self.prime
                        values = self.transfer(prefix,freq,[(i,s,s<0),(l,t,t<0)],by_energy)
                        if by_energy:
                            for e,value in enumerate(values):
                                totals[e] += value
                        else:
                            totals[0] += values
                for matrix,total in zip(blocks,totals):
                    matrix[j][k] = matrix[k][j] = total/(n*n)
        return blocks if by_energy else blocks[0]

    @staticmethod
    def fit(gram):
        import numpy as np
        size = len(gram)
        numeric = np.array([[float(v) for v in row] for row in gram])
        if not np.any(numeric):
            return [arb(1)] + [arb(0)]*(size-1), gram[0][0]
        ridge = 1e-10*float(np.trace(numeric))/size
        coeffs = np.linalg.solve(numeric+ridge*np.eye(size),np.ones(size))
        coeffs /= np.sum(coeffs)
        denom = 1<<24
        nums = [round(denom*v) for v in coeffs]
        nums[0] += denom-sum(nums)
        assert sum(nums) == denom
        weights = [arb(int(num))/denom for num in nums]
        norm = sum(gram[j][k]*weights[j]*weights[k]
                   for j in range(size) for k in range(size))
        return weights,norm

    def train(self, gauges, shells, check_prefix):
        if shells:
            blocks = self.gram(gauges,by_energy=True)
            gram = [[sum(matrix[j][k] for matrix in blocks) for k in range(len(gauges))]
                    for j in range(len(gauges))]
            norms = [self.fit(matrix)[1] for matrix in blocks[1:]]
            assert all(z.upper() >= 0 for z in norms)
            excluded = [e for e,z in enumerate(norms,1) if z < 2*len(self.weights)]
            print(f"trained shell norms {[round(float(z),4) for z in norms]}, "
                  f"pre-audit empty shells {excluded}")
        else:
            gram = self.gram(gauges)
        weights,norm = self.fit(gram)
        assert norm > 0
        print(f"normalized correcting-root Gram, {len(gauges)} gauges, "
              f"smallest single norm {min(float(gram[j][j]) for j in range(len(gauges))):.6f}, "
              f"certified trained norm {norm}, work {dict(self.cost)}")
        assert self.cap < self.prime**2
        print(f"pre-audit ground mass >= {arb(2*len(self.weights))/norm} "
              f"from the signed-rotation orbit and input normalization")
        if check_prefix:
            children = [self.gram(gauges,(digit,)) for digit in
                        range(-isqrt(self.cap),isqrt(self.cap)+1)]
            combined = sum(matrix[j][k]*weights[j]*weights[k] for matrix in children
                           for j in range(len(gauges)) for k in range(len(gauges)))
            assert combined.overlaps(norm)
            print(f"trained first digit normalized, work {dict(self.cost)}")
        return weights,norm

    def trained_audit(self, gauges, weights, norm):
        n = len(self.weights)
        minimum = min(energy(x) for x in integer_ball(n,self.cap)
                      if any(x) and sum(z*h for z,h in zip(x,self.weights))%self.prime==0)
        @cache
        def digit_contribution(index, positive, defect):
            label = self.weights[index]*(-1 if positive else 1)
            return sum((weight*self.phase((g*label*defect)%self.prime)
                        for g,weight in zip(gauges,weights)), acb(0))/n

        total = arb(0)
        full = arb(0)
        aligned = 0
        for x in integer_ball(n,self.cap):
            if not any(x[1:]):
                continue
            defect = sum(z*h for z,h in zip(x,self.weights)) % self.prime
            native_digit = centered(x[0]-defect,self.prime)
            amplitude = sum((digit_contribution(i,digit>0,defect)
                             for i,digit in enumerate(x)),acb(0))
            squared = amplitude.real**2+amplitude.imag**2
            full += squared
            if native_digit**2 + energy(x[1:]) == minimum:
                total += squared
                aligned += defect == 0
        assert full.overlaps(norm), (full,norm)
        print(f"independent physical minimum {minimum}, {aligned} aligned trial words, "
              f"ground mass >= {arb(aligned)/norm}, actual mass {total/norm}")

    def audit(self, gauge, predicted):
        # Source work finished before entering this routine.
        n = len(self.weights)
        rows = Counter()
        levels = {}
        wc = Counter()
        # Direct autocorrelations use phases at true native words exactly.
        for x in integer_ball(n, self.cap):
            if not any(x[1:]):
                continue
            d = sum(t*h for t,h in zip(x,self.weights)) % self.prime
            active = [r for i,s,r in self.tags if s*x[i] <= 0]
            word = (centered(x[0]-d,self.prime),)+tuple(x[1:])
            assert sum(z*h for z,h in zip(word,self.weights)) % self.prime == 0
            physical_cost = energy(word)
            wc[physical_cost] += 1
            if physical_cost not in levels:
                levels[physical_cost] = arb(0)
            phase = sum((self.phase((gauge*r*d)%self.prime) for r in active), acb(0))
            levels[physical_cost] += phase.real**2 + phase.imag**2
            rows["native_trial" if not d else "foreign_trial"] += 1
            rows["correct_true" if not d else "wrong_mean"] += (
                len(active)**2 if not d else len(active))
            if not d:
                rows[("aligned",physical_cost)] += len(active)**2
        minimum = min(levels)
        denominator = sum(levels.values(), arb(0))
        assert denominator.overlaps(predicted)
        min_original = min(energy(x) for x in integer_ball(n,self.cap)
                           if any(x) and sum(z*h for z,h in zip(x,self.weights))%self.prime==0)
        assert minimum == min_original
        ordinary = sum(wc.values())
        random_bound = arb(rows["aligned",minimum])/(rows["correct_true"]+rows["wrong_mean"])
        print(f"independent physical minimum {minimum}, native trials {rows['native_trial']},"
              f" ordinary trials {ordinary}, unweighted pivot mass {wc[minimum]/ordinary:.8g}")
        print(f"proved random-gauge ground mass >= {random_bound},"
              f" fixed selected gauge physical mass {levels[minimum]/predicted}")


def run(n,p,root,skip_audit,train,shells,check_prefix):
    validate_native(n,p,root)
    cap = energy(kernel_incumbent(p,[pow(root,i,p) for i in range(n)]))
    source = SelfJoin(n,p,root,cap)
    # A fixed schedule depending on p only, including its ungauged control.
    gauges = sorted({0} | {pow(2,j,p) for j in range(p.bit_length())})
    if train:
        print(f"native {n} {p} {root}, LLL cap {cap}")
        weights,norm = source.train(gauges,shells,check_prefix)
        if not skip_audit:
            source.trained_audit(gauges,weights,norm)
        return
    masses = [(g,source.branch_mass((),g)) for g in gauges]
    gauge,best = min(masses, key=lambda gm:float(gm[1]))
    assert best > 0
    for g,z in masses:
        if not best < z:
            # Exact equality may follow from symmetry. A certified approximate
            # minimizer is enough, including in a true tie.
            assert best < z + arb(1)/(1<<40)
    print(f"native {n} {p} {root}, LLL cap {cap}, {len(gauges)} input gauges,"
          f" selected {gauge}, norm {best}, zero-gauge norm {dict(masses)[0]}")
    # Validate a full first-digit partition without listing source words.
    xs = range(-isqrt(cap), isqrt(cap)+1)
    branches = [source.branch_mass((v,),gauge) for v in xs]
    assert sum(branches,arb(0)).overlaps(best)
    print(f"normalized first-digit partition verified, work {dict(source.cost)}")
    if not skip_audit:
        source.audit(gauge,best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",nargs=3,type=int,default=(8,337,191))
    parser.add_argument("--source-only",action="store_true")
    parser.add_argument("--train",action="store_true")
    parser.add_argument("--shells",action="store_true")
    parser.add_argument("--check-prefix",action="store_true")
    args = parser.parse_args()
    ctx.prec = 128
    run(*args.input,args.source_only,args.train or args.shells or args.check_prefix,
        args.shells,args.check_prefix)
