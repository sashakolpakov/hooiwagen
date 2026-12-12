"""Train an ordinary punctured-shell source and reconstruct the native pivot.

Use python3 experiments/pivot_overlap_training.py. A positive-pivot certificate
comes from Fourier suffix transfers before any physical completions are queried.
The same bounds round exact prefix counts for the conditioned native state.
The independent full-ball and raw-source audits run last. Requires python-flint.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, isqrt

from flint import arb, ctx

from fourier_shell_selection import validate_native
from native_full_lane_join import energy, integer_ball, kernel_incumbent
from native_interval_progressions import centered
from tower_seed import evaluate


def canonical(frequency, p):
    return abs(centered(frequency, p))


def integer_endpoint(x, upper):
    rational = (x.upper() if upper else x.lower()).fmpq()
    a, b = int(rational.p), int(rational.q)
    return a // b if upper else -((-a) // b)


class PuncturedTransfers:
    """Signed cosine transfers for digits 1..n-1 at requested frequencies."""

    def __init__(self, n, p, omega, length, step):
        self.p = p
        self.weights = tuple(pow(omega, i, p) for i in range(1, n))
        self.length = length
        self.step = step
        self.work = Counter()
        self.mass_coeffs = Counter()
        self.leak_coeffs = Counter()
        powers = [1 << j for j in range(p.bit_length())]
        for j in range(1-length, length):
            weight = length-abs(j)
            base = j*step
            frequency = canonical(base, p)
            self.mass_coeffs[frequency] += weight
            self.leak_coeffs[frequency] += len(powers)*weight
            # The opposite shift has the same summed expectation by j -> -j.
            for u in powers:
                self.leak_coeffs[canonical(base+u, p)] -= weight
        self.frequencies = sorted(self.mass_coeffs.keys() | self.leak_coeffs.keys())

    @cache
    def cosine(self, residue):
        return (arb(2*residue) / self.p).cos_pi()

    @cache
    def suffix(self, depth, budget, frequency):
        if depth == len(self.weights):
            return arb(int(budget == 0))
        value = self.suffix(depth+1, budget, frequency)
        for digit in range(1, isqrt(budget)+1):
            phase = self.cosine(frequency*digit*self.weights[depth] % self.p)
            value += 2*phase*self.suffix(depth+1, budget-digit*digit, frequency)
            self.work["signed_suffix_pairs"] += 1
        return value

    @cache
    def bounds(self, depth, budget, defect):
        """C <= U and U-C <= E, where C counts exact native completions."""
        self.work["prefix_bounds"] += 1
        mass, leakage = arb(0), arb(0)
        for t in self.frequencies:
            value = self.cosine(t*defect % self.p)*self.suffix(depth, budget, t)
            mass += self.mass_coeffs[t]*value
            leakage += self.leak_coeffs[t]*value
        mass /= self.length**2
        leakage /= 2*self.length**2
        if mass.rad() >= arb(1)/32 or leakage.rad() >= arb(1)/32:
            # Bound the number of ambiguous prefixes by their *true* additive
            # leakage even when a large exact population requires more precision.
            ctx.prec *= 2
            self.work["precision_doublings"] += 1
            self.cosine.cache_clear()
            self.suffix.cache_clear()
            self.bounds.cache_clear()
            return self.bounds(depth,budget,defect)
        return mass, leakage

    @cache
    def count(self, depth, budget, defect):
        mass, leakage = self.bounds(depth, budget, defect)
        low = max(0, integer_endpoint(mass-leakage, False))
        high = integer_endpoint(mass, True)
        assert low <= high
        if low == high:
            self.work["rounded_counts"] += 1
            return low
        self.work["ambiguous_counts"] += 1
        if depth == len(self.weights):
            return int(budget == 0 and defect % self.p == 0)
        return sum(self.count(*child) for _, child in self.children(depth, budget, defect))

    def children(self, depth, budget, defect):
        for x in range(-isqrt(budget), isqrt(budget)+1):
            yield x, (depth+1, budget-x*x, (defect+x*self.weights[depth]) % self.p)

    def unrank(self, budget, pivot, rank):
        state = (0, budget, pivot % self.p)
        assert 0 <= rank < self.count(*state)
        word = [pivot]
        while len(word) <= len(self.weights):
            for digit, child in self.children(*state):
                size = self.count(*child)
                if rank < size:
                    word.append(digit)
                    state = child
                    break
                rank -= size
            else:
                raise AssertionError("conditional rank exceeds prefix count")
        assert rank == 0 and state[1:] == (0, 0)
        return tuple(word)

    def rank(self, word):
        state = (0, energy(word[1:]), word[0] % self.p)
        address = 0
        for digit in word[1:]:
            for candidate, child in self.children(*state):
                if candidate == digit:
                    state = child
                    break
                address += self.count(*child)
            else:
                raise AssertionError("word has an illegal digit")
        assert state[1:] == (0, 0)
        return address

    def raw_weight(self, defect):
        total = sum(weight*self.cosine(t*defect % self.p)
                    for t, weight in self.mass_coeffs.items())
        return total / self.length**2


def verify_result(n, p, omega, energy_cap, q, pivot, transfers, mass, words):
    """Direct audit of raw physical energies, target populations and original minimum."""
    physical_q_mass = arb(0)
    raw_norm = arb(0)
    target = set()
    for x in integer_ball(n-1, q-pivot*pivot):
        if energy(x) != q-pivot*pivot:
            continue
        native_digit = centered(-sum(h*z for h,z in zip(transfers.weights,x)), p)
        w = (native_digit,)+tuple(x)
        assert evaluate(w, omega, p) == 0
        weight = transfers.raw_weight(pivot-native_digit)
        raw_norm += weight
        if energy(w) == q:
            physical_q_mass += weight
        if native_digit == pivot:
            target.add(w)
    assert raw_norm.overlaps(mass)
    assert target == set(words)
    original_minimum = min(energy(x) for x in integer_ball(n, energy_cap)
                           if any(x) and evaluate(x, omega, p) == 0)
    print(f"independent original minimum {original_minimum}, "
          f"total raw physical probability at energy {q}: {physical_q_mass/mass}")


def exact_leverage_check():
    """Verify globally normalized rational weights and all prefix transitions."""
    n,p,omega=4,17,2
    weights=tuple(pow(omega,i,p) for i in range(n))
    cap=energy(kernel_incumbent(p,weights))
    pivot=isqrt(cap)
    budget=cap-pivot*pivot
    assert (cap,pivot,budget)==(5,2,1)

    @cache
    def completions(left,e):
        if not left:
            return int(e==0)
        return sum(completions(left-1,e-x*x) for x in range(-isqrt(e),isqrt(e)+1))

    # Source features are 1 and the first nonpivot digit, independent of the readout.
    first=completions(n-1,budget)
    second=sum(x*x*completions(n-2,budget-x*x) for x in range(-isqrt(budget),isqrt(budget)+1))
    assert (first,second)==(6,2)

    def mass(prefix,e):
        if not prefix:
            return Fraction(2)
        return completions(n-1-len(prefix),e)*(Fraction(1,first)+Fraction(prefix[0]**2,second))

    distribution={}
    def descend(prefix,e,prob):
        if len(prefix)==n-1:
            digit=centered(-sum(h*x for h,x in zip(weights[1:],prefix)),p)
            output=(digit,)+prefix
            assert evaluate(output,omega,p)==0 and output not in distribution
            distribution[output]=prob
            return
        total=mass(prefix,e)
        children=[(x,mass(prefix+(x,),e-x*x)) for x in range(-isqrt(e),isqrt(e)+1)]
        assert sum(w for _,w in children)==total
        for x,w in children:
            if w:
                descend(prefix+(x,),e-x*x,prob*w/total)
    descend((),budget,Fraction(1))
    assert sum(distribution.values())==1
    for word,prob in distribution.items():
        assert prob==(Fraction(1,first)+Fraction(word[1]**2,second))/2
    prescribed=sum(prob for w,prob in distribution.items() if w[0]==pivot)
    on_shell=sum(prob for w,prob in distribution.items() if energy(w)==cap)
    assert (prescribed,on_shell)==(Fraction(1,3),Fraction(2,3))
    print(f"separate exact rational leverage replay {(n,p,omega)}: Gram diagonal "
          f"{(first,second)}, one root rank 2, prescribed-pivot mass {prescribed}, "
          f"physical energy-{cap} mass {on_shell}")
    # A single centered gauge suffices for this exact nullspace test.
    # This integer polynomial clears the denominators of the two squared
    # finite products with integer zeros -2,-1,0,1,2.
    coeff=[1]
    for signed_pivot in [pivot,-pivot]:
        for shift in range(-2,3):
            for _ in range(2):
                root=shift*p-signed_pivot
                expanded=[0]*(len(coeff)+1)
                for k,value in enumerate(coeff):
                    expanded[k]-=root*value
                    expanded[k+1]+=value
                coeff=expanded
    degree=len(coeff)-1
    foreign=[]
    for feature_power in range(3):
        # Each transfer carries the raw moments of the original integer row.
        tab=[[0]*(degree+1) for _ in range(budget+1)]
        tab[0][0]=1
        for i,h in enumerate(weights[1:]):
            out=[[0]*(degree+1) for _ in range(budget+1)]
            for e,previous in enumerate(tab):
                for x in range(-isqrt(budget-e),isqrt(budget-e)+1):
                    value=centered(h,p)*x
                    weight=x**feature_power if i==0 else 1
                    for k in range(degree+1):
                        out[e+x*x][k]+=weight*sum(comb(k,j)*value**(k-j)*previous[j]
                                                  for j in range(k+1))
            tab=out
        foreign.append(sum(a*b for a,b in zip(coeff,tab[budget])))
    # The computed nullspace is the second feature, x_1.
    assert foreign[0]>0 and foreign[1:]==[0,0]
    trained={word:Fraction(word[1]**2,second) for word in distribution}
    assert sum(trained.values())==1
    assert sum(prob for word,prob in trained.items() if energy(word)==cap)==1
    print(f"rational two-sign detector: one centered gauge, degree {degree}, "
          f"foreign rank 1, trained source physical energy-{cap} mass one")


def uniform_shell(q,n,p,omega,transfers,source_only):
    """Concatenate the signed pivot ranges and erase the trial pivot using the native digit."""
    slices=[]
    total=0
    for a in range(isqrt(q)+1):
        budget=q-a*a
        if not budget:
            continue
        count=transfers.count(0,budget,a)
        if not count:
            continue
        for sign in ([1,-1] if a else [1]):
            slices.append((total,count,a,sign))
            total+=count
    assert total

    def unrank(rank):
        for start,count,a,sign in slices:
            if start<=rank<start+count:
                positive=transfers.unrank(q-a*a,a,rank-start)
                return tuple(sign*x for x in positive)
        raise IndexError("shell rank out of range")

    def rank(word):
        assert centered(-sum(w*x for w,x in zip(transfers.weights,word[1:])),p)==word[0]
        for start,_,a,sign in slices:
            if sign*a==word[0]:
                return start+transfers.rank(tuple(sign*x for x in word))
        raise ValueError("pivot is absent")

    for i in sorted({0,total//2,total-1}):
        word=unrank(i)
        assert evaluate(word,omega,p)==0 and energy(word)==q and rank(word)==i
    print(f"full uniform shell: {total} distinct native words, each with probability 1/{total}; "
          f"work including the three rank checks {dict(transfers.work)}")
    if not source_only:
        direct={tuple(x) for x in integer_ball(n,q) if energy(x)==q and evaluate(x,omega,p)==0}
        assert {unrank(i) for i in range(total)}==direct


def high_precision_polynomial_check():
    """Certify the Taylor remainder and the rounding of all rational coefficients."""
    ctx.prec=256
    radius,order,degree=3,6,64
    epsilon=arb(1)/(1<<32)
    scale=1<<80
    denominator=[Fraction(1)]
    for j in range(1,order+1):
        factor=Fraction(-radius**2,j*j)
        denominator=[x+factor*y for x,y in zip(denominator+[0],[0]+denominator)]
    # Series variable is w², with z=radius*w.
    quotient=[]
    rounded=[]
    numerator=arb(1)
    for k in range(degree//2+1):
        if k:
            numerator*=-(arb.pi()*radius)**2/((2*k)*(2*k+1))
        q=numerator
        for j in range(1,min(k,order)+1):
            h=denominator[j]
            q-=arb(h.numerator)/h.denominator*quotient[k-j]
        quotient.append(q)
        midpoint=q.mid().fmpq()
        value=(int(midpoint.p)*scale+int(midpoint.q)//2)//int(midpoint.q)
        assert abs(q-arb(value)/scale)<arb(1)/scale
        rounded.append(Fraction(value,scale))
    worst=(arb(4*radius**2)/order).exp()/(1<<degree)+arb(len(rounded))/scale
    assert worst<epsilon*(-arb(2*radius**2)/order).exp()
    samples={Fraction(k,17) for k in range(-17*radius,17*radius+1)}
    samples.update(Fraction(k)+Fraction(1,1<<48) for k in range(-radius,radius))
    for z in samples:
        w=z/radius
        approximation=Fraction(0)
        for coeff in reversed(rounded):
            approximation=approximation*w*w+coeff
        polynomial=z*approximation
        for j in range(1,order+1):
            polynomial*=1-z*z/(j*j)
        if z.denominator==1:
            assert polynomial==0
        else:
            exact=(arb(z.numerator)/z.denominator).sin_pi()/arb.pi()
            actual=arb(polynomial.numerator)/polynomial.denominator
            assert abs(actual/exact-1)<epsilon
    print(f"high-precision rational polynomial: relative error below 2^-32 on [-3,3], "
          f"global Taylor/rounding enclosure and {len(samples)} exact-zero or ratio checks")


def run(n, p, omega, source_only=False, exact_shell_search=False, full_shell_state=False):
    validate_native(n, p, omega)
    ctx.prec = 160
    cap = energy(kernel_incumbent(p, [pow(omega, i, p) for i in range(n)]))
    if 4*cap>=p*p:
        raise ValueError("the centered-pivot replay requires its input cap to be below p²/4")
    length = min(p, 8*n)
    transfers = PuncturedTransfers(n, p, omega, length, 1)
    for q in range(1, cap+1):
        for pivot in range(min(isqrt(q),p//2), -1, -1):
            budget = q-pivot*pivot
            if budget == 0:
                continue
            mass, leakage = transfers.bounds(0, budget, pivot)
            if exact_shell_search:
                if transfers.count(0,budget,pivot)==0:
                    continue
            elif not mass-leakage > 0:
                continue
            print(f"input {(n,p,omega)}, LLL cap {cap}, first certified shell {q}, "
                  f"pivot {pivot}, other energy {budget}, AP length {length}, step 1")
            print(f"input frequencies {len(transfers.frequencies)}, normalization {mass}, "
                  f"foreign mass upper bound {leakage}")
            if mass-leakage > 0:
                print(f"certified raw prescribed-pivot probability >= {1-leakage/mass}")
            else:
                print("root leakage lower bound is zero; integer prefix counts resolve this trial")
            count = transfers.count(0, budget, pivot)
            assert count > 0
            for j in sorted({0, count//2, count-1}):
                word = transfers.unrank(budget,pivot,j)
                assert evaluate(word, omega, p) == 0 and energy(word) == q
                assert centered(-sum(h*z for h,z in zip(transfers.weights,word[1:])),p)==word[0]
                assert transfers.rank(word)==j
            print(f"exact prescribed-pivot probability {count/mass}, {count} conditioned words, "
                  f"exact conditional mass one at energy {q}; work {dict(transfers.work)}")
            if exact_shell_search:
                # Negation covers negative pivots; a nonzero one-coordinate native
                # multiple of p cannot occur under the centered input cap.
                print(f"all smaller original energies excluded by prefix counts: minimum {q}")
            if full_shell_state:
                uniform_shell(q,n,p,omega,transfers,source_only)
            if not source_only:
                words = [transfers.unrank(budget,pivot,j) for j in range(count)]
                verify_result(n, p, omega, cap, q, pivot, transfers, mass, words)
            return
    print(f"input {(n,p,omega)}, cap {cap}, length {length}: no positive leakage certificate")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", nargs=3, type=int, default=(8,337,191))
    parser.add_argument("--source-only", action="store_true", help="omit the independent ball audits")
    parser.add_argument("--leverage-check", action="store_true",
                        help="also run the separate exact rational degree-four control")
    parser.add_argument("--exact-shell-search",action="store_true",
                        help="resolve ambiguous counts in the full scan through the minimum")
    parser.add_argument("--full-shell-state",action="store_true",
                        help="prepare all signed pivots at the certified minimum")
    args = parser.parse_args()
    run(*args.input, args.source_only, args.exact_shell_search or args.full_shell_state,
        args.full_shell_state)
    if args.leverage_check:
        exact_leverage_check()
        high_precision_polynomial_check()
