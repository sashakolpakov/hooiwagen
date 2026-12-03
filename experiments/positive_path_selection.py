"""Replay minimum selection with incomplete counts and a canonical signed-rotation prefix."""
from collections import Counter
from itertools import product
from math import isqrt
from random import Random

from cyclic_target_jumps import capped_count, marked, transfer
from gaussian_terminal import gaussian_target, price


def canonical(n, energy, prefix, domain):
    """Count a word once when its lexicographically least signed rotation starts with prefix."""
    if not prefix:
        return transfer(n, energy, (), domain)
    digits = range(-isqrt(energy), isqrt(energy) + 1)
    smaller = {prefix[:j] + (a,) for j, digit in enumerate(prefix) for a in digits if a < digit}
    forbidden = frozenset(smaller | {tuple(-a for a in word) for word in smaller})
    matching = frozenset((prefix, tuple(-a for a in prefix)))
    return (transfer(n, energy, forbidden, domain)
            - transfer(n, energy, forbidden | matching, domain))


def finite_bin_caps(n, p, omega, bound):
    """Rearrangement upper bound using just one half; no matching of residue labels."""
    hist = [Counter() for _ in range(bound + 1)]
    powers = [pow(omega, j, p) for j in range(n // 2)]
    digits = range(-isqrt(bound), isqrt(bound) + 1)
    for word in product(digits, repeat=n // 2):
        cost = sum(a*a for a in word)
        if cost <= bound:
            hist[cost][sum(v*w for v, w in zip(word, powers)) % p] += 1
    frequencies = [sorted(row.values(), reverse=True) for row in hist]
    return [sum(sum(a*b for a, b in zip(frequencies[i], frequencies[e-i]))
                for i in range(e+1)) for e in range(bound+1)]


def select(n, p, omega, multiplier, energy_bound, work_cap, bin_caps, rng):
    """One capped trial per energy. Return the least verified candidate, if any."""
    certified, inconclusive = [], []
    for e in range(1, energy_bound+1):
        prefix = ()
        while len(prefix) < n:
            remaining = e-sum(a*a for a in prefix)
            if remaining == 0:
                prefix += (0,)*(n-len(prefix))
                break
            positive = []
            for a in range(-isqrt(remaining), isqrt(remaining)+1):
                child = prefix+(a,)
                value = capped_count(n, p, omega, multiplier, e, child, bin_caps[e],
                                     certified, (work_cap,), canonical)
                if value is None:
                    inconclusive.append((e,child))
                elif value:
                    positive.append((child,value))
            if not positive:
                break
            pick = rng.randrange(sum(weight for _, weight in positive))
            for child, weight in positive:
                if pick < weight:
                    prefix = child
                    break
                pick -= weight
        if (len(prefix) == n and sum(a*a for a in prefix) == e
                and sum(a*pow(omega,j,p) for j,a in enumerate(prefix)) % p == 0):
            return (e, prefix), certified, inconclusive
    return None, certified, inconclusive


def reference(n, p, omega, bound):
    """Independent enumeration of physical words, used only after selection."""
    counts = Counter()
    minima = {}
    def visit(prefix, energy, residue):
        if len(prefix) == n:
            if not residue and energy:
                doubled = prefix + tuple(-a for a in prefix) + prefix
                least = min(doubled[i:i+n] for i in range(2*n))
                for k in range(n+1):
                    counts[energy,least[:k]] += 1
                minima.setdefault(energy,prefix)
            return
        for a in range(-isqrt(bound-energy), isqrt(bound-energy)+1):
            visit(prefix+(a,), energy+a*a, (residue+a*pow(omega,len(prefix),p)) % p)
    visit((),0,0)
    return counts,min(minima)


def replay():
    n, p, omega, g, bound, cap = 8, 337, 191, 248, 6, 18
    assert pow(omega,n,p)==p-1 and all(pow(g,(p-1)//q,p)!=1 for q in (2,3,7))
    bin_caps = finite_bin_caps(n,p,omega,bound)
    assert 2*max(bin_caps) < p
    result, certificates, unknown = select(n,p,omega,g,bound,cap,bin_caps,Random(2026))
    assert result is not None
    e, word = result
    gauge, label = gaussian_target(p,omega,word)
    assert price(n//2,gauge,label)[0] == e

    # The decision that defeated the same cap is checked separately and after the search.
    assert capped_count(n,p,omega,g,5,(),bin_caps[5],[],(cap,),marked) is None
    previous = []
    assert capped_count(n,p,omega,g,5,(),bin_caps[5],previous,(cap+1,),marked)==0
    assert previous[0][2]==cap+1
    exact, minimum = reference(n,p,omega,bound)
    assert e == minimum
    for energy, prefix, _, value in certificates:
        assert value == exact[energy,prefix]
    assert unknown == [(5, (-1,))]
    assert all(prefix for _, prefix, _, _ in certificates)
    print(dict(degree=n, prime=p, omega=omega, energy=e, word=word, gauge=gauge, label=label,
               jumps_allowed=cap, jumps_at_energy_five=previous[0][2], verified=len(certificates),
               inconclusive=len(unknown), unmarked_shell_queries_during_selection=0))


if __name__ == "__main__":
    replay()
