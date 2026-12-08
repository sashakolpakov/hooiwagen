"""Exact independent first-shell checks; standard Python, JSON stdout, no writes.

Enumerates physical words through energy two, not whole cycle-state boxes.
This checks mathematics and is not a quantum runtime experiment.
"""
from itertools import combinations, product
from math import isqrt
import json


def local_price(v, h):
    q = (h * v) // (1 + h * h)
    return min((v - h*y)**2 + y*y for y in (q, q+1))


def physical_ball(d):
    yield (0,) * d
    for support in (1, 2):
        for sites in combinations(range(d), support):
            for signs in product((-1, 1), repeat=support):
                word = [0] * d
                for site, sign in zip(sites, signs):
                    word[site] = sign
                yield tuple(word)


def cycle_preimage(z, t):
    n = len(z)
    numerator = t**(n-1)*z[0] - sum(t**(j-1)*z[j] for j in range(1,n))
    u0, rem = divmod(numerator, t**n+1)
    assert rem == 0
    result = [u0]
    for value in z[1:]:
        nxt, rem = divmod(value + result[-1], t)
        assert rem == 0
        result.append(nxt)
    assert t*result[0] + result[-1] == z[0]
    return tuple(result)


def check(n, t):
    h = t**n
    modulus = h+1
    D = isqrt(2*(1+h*h) // ((t-1)**2))
    minor_size = D//t + 1
    count = 0
    winners, cycles = set(), set()
    for word in physical_ball(2*n):
        count += 1
        x, y = word[:n], word[n:]
        residue = sum((a+h*b)*t**j for j,(a,b) in enumerate(zip(x,y)))
        if residue % modulus or not any(word):
            continue
        assert x == y and sum(a*a for a in word) == 2
        z = tuple(a+h*b for a,b in zip(x,y))
        u = cycle_preimage(z,t)
        emissions = (t*u[0]+u[-1],) + tuple(t*u[j]-u[j-1] for j in range(1,n))
        assert emissions == z
        assert sum(local_price(v,h) for v in emissions) == 2
        assert max(map(abs,u)) <= D
        winners.add(word)
        cycles.add(u)
    assert len(winners) == len(cycles) == 2*n
    entries_checked = 0
    if minor_size <= 200:
        for i in range(minor_size):
            for j in range(minor_size):
                v = t*(j-i)
                price = local_price(v,h)
                m = 1+h*h
                center = (h*v+m//2) % m - m//2
                assert price*m == v*v+center*center
                assert (min(price,3) == 0) == (i == j)
                entries_checked += 1
    return {
        "n": n, "t": t, "h": h, "physical_words_checked": count,
        "squared_minimum": 2, "signed_minimizers": len(winners),
        "cycle_state_bound": D, "factorization_dimension_lower_bound": minor_size,
        "minor_entries_checked": entries_checked,
    }


if __name__ == "__main__":
    print(json.dumps({
        "cases": [check(n,t) for n,t in [(2,2),(4,2),(4,3),(8,2),(16,2),(32,2)]],
        "scope": "Exact small-energy checks; rank bound concerns full boundary-preserving tables, not all algorithms.",
    }, indent=2))
