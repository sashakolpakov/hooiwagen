"""Exact CVP at integer and rational binomial roots. Run with Python 3 and PARI/GP."""

from fractions import Fraction
from itertools import product
from math import gcd, prod
from random import Random
from subprocess import run


def certify_prime(p):
    result = run(["gp", "-q", "-f", "-s", "256000000"],
                 input=f"print(isprime({p}))\nquit;\n", capture_output=True, text=True)
    if result.returncode or result.stderr.strip() or result.stdout.strip() != "1":
        raise ValueError(f"PARI did not certify the modulus: {result.stderr}")


def target_coordinates(a, b, nums):
    """Numerators of (a-bX)^(-1) nums with denominator a^n+b^n."""
    n = len(nums)
    norm = a**n + b**n
    inverse = [a**(n-1-i)*b**i for i in range(n)]
    first = inverse[0]*nums[0] - sum(inverse[n-i]*nums[i] for i in range(1, n))
    coordinates = [first]
    for value in nums[1:]:
        q, r = divmod(norm*value + b*coordinates[-1], a)
        assert not r
        coordinates.append(q)
    assert a*first + b*coordinates[-1] == norm*nums[0]
    return coordinates, inverse


def coset_alphabets(a, b, p, h, nums, den):
    n = len(nums)
    norm = p*h
    centers, inverse = target_coordinates(a, b, nums)
    # At a minimum of this coset, moving any coordinate by +/-1 cannot
    # improve the cost. Diagonal dominance bounds its difference from u.
    radius = Fraction(a*a+b*b, 2*(abs(a)-abs(b))**2)
    # Very close |a|,|b| can instead use kappa < 2n and sqrt(n)/2 <= n/2.
    radius = min(radius, n*n)
    centers = [Fraction(value, den*norm) for value in centers]
    for k in range(h):
        rows = []
        for i, center in enumerate(centers):
            # k*p/(a-bX) is one of h cosets of the integer chart.
            residue = (k*inverse[i]) % h
            offset = Fraction(residue, h)
            low = -(-(center - offset - radius) // 1)
            high = (center - offset + radius) // 1
            rows.append([residue+h*j for j in range(low, high+1)])
        yield rows


def price_cycle(rows, a, b, nums, den, h, *, witness=False):
    """Condition on the first symbol, price integer residuals and close the cycle."""
    n = len(rows)
    edges = []
    for i in range(1, n):
        edges.append([[(den*(a*x-b*y)-h*nums[i])**2 for y in rows[i-1]]
                      for x in rows[i]])
    best, count, best_word = None, 0, None
    for first_index, first in enumerate(rows[0]):
        # Only the chosen source is reachable in the first layer.
        costs = [entry[first_index] for entry in edges[0]]
        ways = [1]*len(costs)
        history = [[first_index]*len(costs)] if witness else []
        for layer in edges[1:]:
            new_costs, new_ways, pointers = [], [], []
            for row in layer:
                least, multiplicity, parent = None, 0, 0
                for j, (previous, edge) in enumerate(zip(costs, row)):
                    candidate = previous + edge
                    if least is None or candidate < least:
                        least, multiplicity, parent = candidate, ways[j], j
                    elif candidate == least:
                        multiplicity += ways[j]
                new_costs.append(least)
                new_ways.append(multiplicity)
                if witness:
                    pointers.append(parent)
            costs, ways = new_costs, new_ways
            if witness:
                history.append(pointers)
        for last_index, last in enumerate(rows[-1]):
            score = costs[last_index] + (den*(a*first+b*last)-h*nums[0])**2
            if best is None or score < best:
                best, count = score, 0
                if witness:
                    index = last_index
                    word = []
                    for i in range(n-1, 0, -1):
                        word.append(rows[i][index])
                        index = history[i-1][index]
                    assert index == first_index
                    best_word = [first, *reversed(word)]
            if score == best:
                count += ways[last_index]
    return best, count, best_word


def decode(a, b, p, nums, den):
    """Return witness, squared distance, number of optima, largest alphabet, coset."""
    n = len(nums)
    if n < 2 or n & (n-1) or not a*b or gcd(a, b) != 1 or den < 1 or p <= 2:
        raise ValueError("expected a dyadic degree, coprime nonzero pair, and odd prime")
    h, remainder = divmod(a**n+b**n, p)
    if remainder or not h:
        raise ValueError("the modulus must divide the binomial norm")
    root = a*pow(b, -1, p) % p
    assert pow(root, n, p) == p-1
    best, multiplicity, maximum = None, 0, 0
    for k, rows in enumerate(coset_alphabets(a, b, p, h, nums, den)):
        maximum = max(maximum, max(map(len, rows)))
        cost, count, _ = price_cycle(rows, a, b, nums, den, h)
        if best is None or cost < best:
            best, multiplicity, best_rows, best_coset = cost, 0, rows, k
        if cost == best:
            multiplicity += count
    cost, _, z = price_cycle(best_rows, a, b, nums, den, h, witness=True)
    physical = [a*z[0]+b*z[-1], *(a*z[i]-b*z[i-1] for i in range(1,n))]
    assert all(v % h == 0 for v in physical)
    word = [v//h for v in physical]
    assert sum(x*pow(root,i,p) for i,x in enumerate(word)) % p == 0
    assert cost == best == h*h*sum((den*x-y)**2 for x,y in zip(word, nums))
    return word, Fraction(best, (den*h)**2), multiplicity, maximum, best_coset


def exhaustive(p, root, nums, den):
    """Enumerate every residue word by choosing all coordinates except the constant."""
    columns = [pow(root, j, p) for j in range(1, len(nums))]
    tables = []
    for target in nums:
        row = []
        for residue in range(p):
            lower = (target-den*residue)//(den*p)
            costs = [(target-den*(residue+p*j))**2 for j in (lower, lower+1)]
            row.append((min(costs), costs.count(min(costs))))
        tables.append(row)
    best, count = None, 0
    for tail in product(range(p), repeat=len(nums)-1):
        head = -sum(c*x for c,x in zip(columns, tail)) % p
        choices = [row[r] for row,r in zip(tables, (head,*tail))]
        score = sum(v for v,_ in choices)
        if best is None or score < best:
            best, count = score, 0
        if score == best:
            count += prod(m for _,m in choices)
    return Fraction(best, den*den), count


def gram_check(a, b, nums, den, rows):
    """Independently price the tridiagonal Gram form, conditioned on the last digit."""
    n = len(nums)
    diag = den*den*(a*a+b*b)
    interaction = 2*den*den*a*b
    dual = [a*nums[i]-b*nums[i+1] for i in range(n-1)]
    dual.append(a*nums[-1]+b*nums[0])
    best = None
    for last in rows[-1]:
        costs = {z: diag*z*z - 2*den*dual[0]*z + interaction*z*last for z in rows[0]}
        for i in range(1, n):
            allowed = [last] if i == n-1 else rows[i]
            costs = {z: diag*z*z - 2*den*dual[i]*z +
                        min(v - interaction*y*z for y,v in costs.items()) for z in allowed}
        best = costs[last] if best is None else min(best, costs[last])
    return Fraction(best + sum(t*t for t in nums), den*den)


def main():
    for n,a,b,p,targets in [
        (4, 2, -1, 17, [([7,-4,9,12], 5), ([2,1,0,0], 2), ([2,1,2,1], 2)]),
        (2, -3, 4, 5, [([-5,11], 7), ([0,5], 2), ([3,-1], 2)]),
    ]:
        certify_prime(p)
        for nums,den in targets:
            _, cost, count, width, k = decode(a,b,p,nums,den)
            assert (cost,count) == exhaustive(p,a*pow(b,-1,p)%p,nums,den)
            print(f"n={n} a={a} b={b} p={p} cost={cost} ties={count} alphabet={width} k={k}")

    for n,a,b,h in [(128,3,2,257), (256,14,5,1), (512,13,2,1)]:
        p, rem = divmod(a**n+b**n,h)
        assert not rem
        certify_prime(p)
        rng = Random(20261205+n)
        nums = [rng.randint(-1000,1000) for _ in range(n)]
        den = 37
        _, cost, count, width, k = decode(a,b,p,nums,den)
        if h == 1:
            rows = next(coset_alphabets(a,b,p,h,nums,den))
            assert cost == gram_check(a,b,nums,den,rows)
        print(f"n={n} a={a} b={b} h={h} physical_width_bits={p.bit_length()} "
              f"cost={cost} ties={count} alphabet={width} k={k}")


if __name__ == "__main__":
    main()
