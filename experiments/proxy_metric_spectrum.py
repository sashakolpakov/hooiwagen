#!/usr/bin/env python3
"""Read coupled original energies on a padded orthogonal proxy DAG using moments.

The homogeneous example is the actual degree-eight split-prime lattice. The
two odd-digit examples are affine cosets of the rank-one dyadic ring, with
respectively a tridiagonal and a fully populated invariant original Gram.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb


def floor_ratio(a, b):
    return a // b


def solve(matrix, rhs):
    a = [[Fraction(x) for x in row] + [Fraction(y)] for row, y in zip(matrix, rhs)]
    for j in range(len(a)):
        pivot = next(i for i in range(j, len(a)) if a[i][j])
        a[j], a[pivot] = a[pivot], a[j]
        val = a[j][j]
        a[j] = [x/val for x in a[j]]
        for i in range(len(a)):
            if i != j:
                val = a[i][j]
                a[i] = [x-val*y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def lag(x, j):
    n = len(x)
    return sum(x[i] * x[(i+j) % n] * (1 if i+j < n else -1) for i in range(n))


def native_case():
    n, p, omega, a = 8, 17, 3, 2**85+1
    digits = (-1, 0, 1)
    src, dst = (0, False), (0, True)
    layers, costs = [], {src: (0, ())}
    for i in range(n):
        next_costs = {}
        edges = []
        for state, (cost, prefix) in costs.items():
            for x in digits:
                new = ((state[0]+x*pow(omega, i, p)) % p, state[1] or x != 0)
                candidate = cost + a*x*x, prefix+(x,)
                if new not in next_costs or candidate < next_costs[new]:
                    next_costs[new] = candidate
                edges.append((state, new, x, candidate[0]))
        out = defaultdict(list)
        for state, new, x, next_cost in edges:
            out[state].append((x, new, next_cost-next_costs[new][0]))
        layers.append(out)
        costs = next_costs
    nu, canonical = costs[dst]
    assert nu < 4*a  # Digits of magnitude >=2 cannot improve the proxy minimum.

    def residual(x):
        return 2*sum(j*lag(x, j) for j in (1, 2, 3))

    incumbent = nu + residual(canonical)
    c = Fraction(a-12, a)  # Absolute off-diagonal row sum is 12.
    h = Fraction(incumbent, c)-nu
    delta = h/(2*(2*n-1))
    limit = floor_ratio(h, delta)
    assert 0 < h and nu+3*h/2 < 4*a
    affordable = [{s: [(x, t, floor_ratio(d, delta)) for x, t, d in edges
                       if floor_ratio(d, delta) <= limit] for s, edges in level.items()}
                  for level in layers]
    zero = (0,)*n

    @cache
    def mark(exponents, prefix):
        states = {(src, 0): 1}
        for i, layer in enumerate(affordable):
            nxt = defaultdict(int)
            for (s, spent), count in states.items():
                for x, t, price in layer[s]:
                    if spent+price <= limit and (i >= len(prefix) or prefix[i] == x):
                        weight = x**exponents[i]
                        if weight:
                            nxt[t, spent+price] += count*weight
            states = nxt
        return sum(cnt for (s, _), cnt in states.items() if s == dst)

    terms = Counter()
    for j in (1, 2, 3):
        for i in range(n):
            exponents = [0]*n
            exponents[i] = exponents[(i+j) % n] = 1
            terms[tuple(exponents)] += 2*j*(1 if i+j < n else -1)
    powers = [{zero: 1}]
    moments = []

    def moment(order):
        while len(powers) <= order:
            fresh = Counter()
            for lhs, a0 in powers[-1].items():
                for rhs, b0 in terms.items():
                    # Ternary digit powers collapse to odd/even indicators.
                    exp = tuple(0 if x+y == 0 else 1+(x+y+1) % 2 for x, y in zip(lhs, rhs))
                    if sum(k != 0 for k in exp) <= nu//a:
                        fresh[exp] += a0*b0
            powers.append(fresh)
        while len(moments) <= order:
            moments.append(sum(v*mark(exp, ()) for exp, v in powers[len(moments)].items()))
        return moments[order]

    for k in range(1, 10):
        moment(2*k)
        coeff = solve([[moments[i+j] for j in range(k)] for i in range(k)],
                      [-moments[i+k] for i in range(k)]) + [1]
        norm = sum(coeff[i]*coeff[j]*moments[i+j] for i in range(k+1) for j in range(k+1))
        if norm == 0:
            break
    else:
        raise AssertionError("spectral rank budget exhausted")
    rad = int(12*nu//a)
    roots = [v for v in range(-rad, rad+1) if sum(b*v**i for i, b in enumerate(coeff)) == 0]
    assert len(roots) == k
    counts = solve([[v**j for v in roots] for j in range(k)], moments[:k])
    distribution = {nu+v: int(m) for v, m in zip(roots, counts)}
    assert k == 2

    @cache
    def min_count(prefix):
        count = mark(zero, prefix)
        first = sum(v*mark(exp, prefix) for exp, v in terms.items())
        return (first - roots[1]*count)//(roots[0]-roots[1])

    def unrank(index):
        prefix = ()
        for _ in range(n):
            for x in digits:
                size = min_count(prefix+(x,))
                if index < size:
                    prefix += (x,)
                    break
                index -= size
            else:
                raise AssertionError("prefix failed")
        assert index == 0
        return prefix

    recovered = set()
    for i in range(min_count(())):
        word = unrank(i)
        rank = sum(min_count(word[:j]+(x,)) for j in range(n) for x in digits if x < word[j])
        assert rank == i
        recovered.add(word)
    actual = Counter()
    winners = set()
    for x in product(digits, repeat=n):
        q0 = a*sum(t*t for t in x)
        if q0 != nu or sum(x[i]*pow(omega, i, p) for i in range(n)) % p:
            continue
        energy = q0 + residual(x)
        actual[energy] += 1
        if energy == min(distribution):
            winners.add(x)
    assert actual == distribution and recovered == winners
    assert a*4*c > incumbent and incumbent > min(distribution)
    print(f"native n8/p17: Q minimum={nu}, canonical={canonical}, "
          f"canonical original residual={incumbent-nu}, H={h}, delta={delta}")
    print(f"  exact residual spectrum={[(v, int(m)) for v,m in zip(roots,counts)]}, "
          f"moments used={len(moments)}, physical marked transfers={mark.cache_info().misses}, "
          f"minimizers unranked={len(recovered)}, original audit=3^8")


def affine_case():
    n, a, unit = 32, 15, 2**80
    nu = unit*a*n
    incumbent = unit*(a*n+2*(n-2))  # First proxy minimizer, all digits -1.
    c = Fraction(a-2, a)
    h = Fraction(incumbent, c)-nu
    delta = h/(2*(2*n-1))
    limit = floor_ratio(h, delta)
    digits = (-3, -1, 1, 3)
    price = {x: floor_ratio(unit*a*(x*x-1), delta) for x in digits}
    assert price[3] <= limit < 2*price[3]
    assert nu+3*h/2 < unit*a*(n+24)  # No odd digit of magnitude >=5.
    # v=(G/unit-a*n+18*n)/4. Each site contributes a*(x²-1)/4.
    # Each signed bond contributes (bond+9)/2, a nonnegative integer.
    # Because at most one magnitude-3 site passes, the sum of absolute
    # bonds is at most n+4. This supplies a range without an energy table.
    low = (18*n - 2*(n+4))//4
    high = (18*n + 2*(n+4) + 8*a)//4
    degree = high-low
    width = 2*n + 9*n + 2*a + 3
    base = 1 << width
    ring = 1 << ((degree+1)*width)
    mask = ring-1
    blocks = 0

    @cache
    def shift(exponent):
        return pow(1+base, exponent, ring)

    @cache
    def suffix(i, first, prev, room):
        nonlocal blocks
        if i == n:
            return shift((-prev*first+9)//2)
        value = 0
        for x in digits:
            if room >= price[x]:
                cost = a*(x*x-1)//4 + ((prev*x+9)//2 if i else 0)
                value += shift(cost)*suffix(i+1, first if i else x, x, room-price[x])
                blocks += 1
        # Each uncarried coefficient is <4^n*2^(9n+2a). Padding makes
        # this a truncated polynomial multiplication in a single integer.
        return value & mask

    def coeffs(packed):
        return [(packed >> (j*width)) & (base-1) for j in range(degree+1)]

    root = coeffs(suffix(0, 0, 0, limit))
    # Translate binomial moments from v to v-low, then invert the triangular
    # binomial transform. These operations never enumerate a sign pattern.
    negative = [(-1)**j*comb(low+j-1, j) for j in range(degree+1)]
    translated = [sum(negative[j-i]*root[i] for i in range(j+1)) for j in range(degree+1)]
    masses = {r: sum((-1)**(j-r)*comb(j,r)*translated[j] for j in range(r,degree+1))
              for r in range(degree+1)}
    assert min(masses.values()) >= 0
    spectrum = {unit*(a*n-18*n+4*(low+r)): count for r,count in masses.items() if count}
    smallest_r = min(r for r,mass in masses.items() if mass)
    projector = [sum((-1)**(j-smallest_r)*comb(j,smallest_r)*negative[j-i]
                     for j in range(max(i,smallest_r),degree+1)) for i in range(degree+1)]

    @cache
    def conditional(i, first, prev, room, prefix_sum):
        packed = (shift(prefix_sum)*suffix(i, first, prev, room)) & mask
        return sum(w*value for w,value in zip(projector, coeffs(packed)))

    def unrank(index):
        digits_out = []
        first = prev = prefix_sum = 0
        room = limit
        for i in range(n):
            for x in digits:
                if price[x] > room:
                    continue
                inc = a*(x*x-1)//4 + ((prev*x+9)//2 if i else 0)
                first_x = first if i else x
                size = conditional(i+1, first_x, x, room-price[x], prefix_sum+inc)
                if index < size:
                    digits_out.append(x)
                    first, prev, room, prefix_sum = first_x, x, room-price[x], prefix_sum+inc
                    break
                index -= size
            else:
                raise AssertionError("missing physical prefix")
        assert index == 0
        return tuple(digits_out)

    def rank(word):
        first = prev = prefix_sum = 0
        room, result = limit, 0
        for i, chosen in enumerate(word):
            for x in digits:
                if x > chosen:
                    break
                if price[x] > room:
                    continue
                inc = a*(x*x-1)//4 + ((prev*x+9)//2 if i else 0)
                first_x = first if i else x
                if x == chosen:
                    first, prev, room, prefix_sum = first_x, x, room-price[x], prefix_sum+inc
                    break
                result += conditional(i+1, first_x, x, room-price[x], prefix_sum+inc)
        return result

    winners = set()
    for i in range(spectrum[min(spectrum)]):
        word = unrank(i)
        assert rank(word) == i
        winners.add(word)
    assert all(unit*(a*sum(x*x for x in word)+2*lag(word,1)) == min(spectrum)
               for word in winners)
    independent = Counter()
    for j in range(1,n+1,2):
        independent[unit*(a*n+2*(n-2*j))] += 2*comb(n,j)
    for i in range(3):
        for j in range(n-1):
            if (i+j)%2:
                energy = unit*(a*(n+8)+2*(n+4-2*(3*i+j)))
                independent[energy] += 2*n*comb(2,i)*comb(n-2,j)
    assert independent == spectrum and len(winners) == 2*n
    assert sum(spectrum.values()) == (n+1)*2**n
    print(f"rank-one affine n32: proxy ties={2**n}, cap={incumbent//unit} units, "
          f"rounded charge for |3|={price[3]}/{limit}, "
          f"padded assignments={sum(spectrum.values())}")
    print(f"  binomial moments={degree+1}, original levels={len(spectrum)}, "
          f"min={min(spectrum)//unit} units ({len(winners)} words), "
          f"suffix states={suffix.cache_info().misses}, child transitions={blocks}, "
          f"conditional moment reads={conditional.cache_info().misses}; full binomial-law audit passed")


def dense_affine_case():
    n, m, unit = 16, 8, 2**92+1
    a = n-2 + 3*n*(n-2)//20
    nu = unit*a*n
    incumbent = unit*(a*n + n*(n-2)//2)
    c = Fraction(a-n+2, a)
    h = Fraction(incumbent, c)-nu
    delta = h/(2*(2*n-1))
    limit = h//delta
    prices = {x: unit*a*(x*x-1)//delta for x in (-3, -1, 1, 3)}
    assert prices[3] <= limit < 2*prices[3] and nu+3*h/2 < unit*a*(n+24)
    choices = [(x,y,prices[x]+prices[y]) for x,y in product(prices, repeat=2)
               if prices[x]+prices[y] <= limit]
    # The integer moment variable is the residual energy divided by four,
    # shifted at each layer so every increment is nonnegative.
    shifts = [3*(i+2) for i in range(m)]
    shift_total = sum(shifts)
    radius = (n-2)*(n+8)//4
    low, high = shift_total-radius, shift_total+radius+2*a
    degree = high-low
    width = 2*n + 2*shift_total + 2*a + 3
    base = 1 << width
    ring = 1 << ((degree+1)*width)
    mask = ring-1
    edges = 0

    @cache
    def translate(value):
        return pow(1+base, value, ring)

    def step(i, x, y, left_sum, right_sum):
        lag_part = ((x-y)*left_sum + (x+y)*right_sum)//2
        site_part = a*(x*x+y*y-2)//4
        return shifts[i]+site_part+lag_part

    @cache
    def suffix(i, left_sum, right_sum, room):
        nonlocal edges
        if i == m:
            return 1
        total = 0
        for x, y, price in choices:
            if price <= room:
                inc = step(i, x, y, left_sum, right_sum)
                assert inc >= 0
                total += translate(inc)*suffix(i+1, left_sum+x, right_sum+y, room-price)
                edges += 1
        return total & mask

    def coefficients(packed):
        return [(packed >> (j*width)) & (base-1) for j in range(degree+1)]

    root = coefficients(suffix(0,0,0,limit))
    minus_low = [(-1)**j*comb(low+j-1, j) for j in range(degree+1)]
    moments = [sum(root[i]*minus_low[j-i] for i in range(j+1)) for j in range(degree+1)]
    spectrum = Counter()
    for r in range(degree+1):
        count = sum((-1)**(j-r)*comb(j,r)*moments[j] for j in range(r,degree+1))
        assert count >= 0
        if count:
            spectrum[a*n+4*(low+r-shift_total)] = count
    min_scalar = (min(spectrum)-a*n)//4+shift_total-low
    projector = [sum((-1)**(j-min_scalar)*comb(j,min_scalar)*minus_low[j-i]
                     for j in range(max(i,min_scalar),degree+1)) for i in range(degree+1)]

    @cache
    def conditional(i, s, t, room, prefix):
        packed = translate(prefix)*suffix(i,s,t,room)
        return sum(w*c for w,c in zip(projector, coefficients(packed & mask)))

    def unrank(index):
        left, right = [], []
        s = t = prefix = 0
        room = limit
        for i in range(m):
            for x, y, price in choices:
                if price > room:
                    continue
                inc = step(i, x, y, s, t)
                block = conditional(i+1, s+x, t+y, room-price, prefix+inc)
                if index < block:
                    left.append(x)
                    right.append(y)
                    s, t, prefix, room = s+x, t+y, prefix+inc, room-price
                    break
                index -= block
            else:
                raise AssertionError("missing dense prefix")
        assert index == 0
        return tuple(left+right)

    # Separate audit by iterating the 2^n unit signs. Recover each of its n
    # one-heavy neighbors by the exact single-site quadratic energy increment.
    actual = Counter()
    for signs in product((-1,1), repeat=n):
        us, vs = signs[:m], signs[m:]
        su, sv = sum(us), sum(vs)
        pu = pv = 0
        local = []
        for u, v in zip(us,vs):
            bal_v = 2*pv+v-sv
            bal_u = 2*pu+u-su
            local.extend((u*(su-u+bal_v), v*(sv-v-bal_u)))
            pu, pv = pu+u, pv+v
        energy = a*n+sum(local)
        actual[energy] += 1
        for contribution in local:
            actual[energy+8*a+4*contribution] += 1
    assert spectrum == actual and sum(spectrum.values()) == (n+1)*2**n
    population = spectrum[min(spectrum)]
    outputs = [unrank(i) for i in range(population)]
    assert len(set(outputs)) == population
    for index, word in enumerate(outputs):
        s = t = prefix = rank = 0
        room = limit
        for i, pair in enumerate(zip(word[:m],word[m:])):
            for x,y,price in choices:
                if price > room:
                    continue
                inc = step(i, x, y, s, t)
                if (x,y) == pair:
                    s, t, prefix, room = s+x, t+y, prefix+inc, room-price
                    break
                rank += conditional(i+1, s+x, t+y, room-price, prefix+inc)
        assert rank == index
    assert all(a*sum(z*z for z in x)+2*sum(lag(x,j) for j in range(1,m)) == min(spectrum)
               for x in outputs)
    print(f"dense rank-one affine n16: proxy ties={2**n}, original off-diagonal "
          f"support={n-2} per row, cap={incumbent//unit} units, |3| charge={prices[3]}/{limit}")
    print(f"  padded={sum(spectrum.values())}, binomial moments={degree+1}, distinct levels={len(spectrum)}, "
          f"min={min(spectrum)} units ({population} words), suffix states={suffix.cache_info().misses}, "
          f"child transitions={edges}, rank/unrank checks={len(outputs)}; full independent spectrum matched")


if __name__ == "__main__":
    native_case()
    affine_case()
    dense_affine_case()
