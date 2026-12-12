"""Native eight-coefficient state from Gaussian norms and quartic angle gcds.

Higher grades can have several inequivalent Gaussian representations of one
norm. All of them are read from the input cap. There is no prime-sized table.
"""

from collections import Counter, defaultdict
from itertools import product
from math import comb, isqrt


def trim(poly, p):
    out = [c % p for c in poly]
    while out and not out[-1]:
        out.pop()
    return out


def poly_gcd(left, right, p):
    left, right = trim(left,p), trim(right,p)
    while right:
        rem = left[:]
        inv = pow(right[-1],-1,p)
        while len(rem) >= len(right):
            ratio = rem[-1]*inv % p
            shift = len(rem) - len(right)
            for i, coeff in enumerate(right):
                rem[shift+i] = (rem[shift+i]-ratio*coeff) % p
            while rem and not rem[-1]:
                rem.pop()
        left, right = right, rem
    unit = pow(left[-1],-1,p)
    return tuple(c*unit % p for c in left)


def quotient_monic(left, right, p):
    rem = list(left)
    q = [0] * (len(left)-len(right)+1)
    while len(rem) >= len(right):
        shift = len(rem)-len(right)
        coeff = rem[-1]
        q[shift] = coeff
        for j,b in enumerate(right):
            rem[shift+j] = (rem[shift+j]-coeff*b) % p
        while rem and not rem[-1]:
            rem.pop()
    assert not rem
    return tuple(q)


def multiplicity_layers(poly, p):
    layers = []
    while len(poly) > 1:
        derivative = [j*poly[j] for j in range(1,len(poly))]
        repeated = poly_gcd(poly,derivative,p)
        layers.append(quotient_monic(poly,repeated,p))
        poly = repeated
    return tuple(layers)


def zero_count(poly):
    return next(i for i,value in enumerate(poly) if value)


def value(poly, x, p):
    out = 0
    for c in reversed(poly):
        out = (out*x+c) % p
    return out


def angle_polynomial(x, y, p):
    # Power sums of (x+u*y)^4 for u^4=1; no independent phase choices here.
    a,b = pow(x,4,p),pow(y,4,p)
    sums = [0]
    coefs = [1]
    for k in range(1,5):
        sums.append(4*sum(comb(4*k,4*j)*pow(a,k-j,p)*pow(b,j,p) for j in range(k+1)) % p)
        coefs.append(-sum(coefs[k-j]*sums[j] for j in range(1,k+1))*pow(k,-1,p) % p)
    return tuple(reversed(coefs))


def rotate(pair, turn):
    x,y = pair
    return ((x,y),(-y,x),(-x,-y),(y,-x))[turn % 4]


def orbit_catalog(cap):
    out = defaultdict(set)
    radius = isqrt(cap)
    for x,y in product(range(-radius,radius+1), repeat=2):
        e = x*x+y*y
        if e <= cap:
            out[e].add(min(rotate((x,y),i) for i in range(4)))
    return dict(sorted(out.items()))


def state_from_input(p, omega):
    n = 8
    assert p > 3 and pow(omega,n,p) == p-1
    a = 1
    while (a+1)**n <= p:
        a += 1
    cap = n*a*a
    catalog = orbit_catalog(cap)
    iota = pow(omega,4,p)
    powers = [pow(iota,i,p) for i in range(4)]
    forms = {}
    stats = Counter()

    def form(x,y):
        key = pow(x,4,p),pow(y,4,p)
        if key not in forms:
            forms[key] = angle_polynomial(x,y,p)
            stats["quartic forms erected"] += 1
        return forms[key]

    for E in range(1,cap+1):
        answers = set()
        measured_count = measured_oriented = 0
        winning = []
        for a in catalog:
            if a > E:
                break
            for b in catalog:
                if a+b > E:
                    break
                for c in catalog:
                    d = E-a-b-c
                    if d < 0:
                        break
                    if d not in catalog:
                        continue
                    for z in product(catalog[a],catalog[b],catalog[c],catalog[d]):
                        s = [pow(omega,j,p)*(x+iota*y) % p for j,(x,y) in enumerate(z)]
                        left, right = form(s[0],s[2]),form(s[1],s[3])
                        g = poly_gcd(left,right,p)
                        stats["angle gcds"] += 1
                        if len(g) <= 1:
                            continue
                        ls,rs = multiplicity_layers(left,p),multiplicity_layers(right,p)
                        relative = sum(len(poly_gcd(l,r,p))-1 for l in ls for r in rs)
                        stats["multiplicity-layer gcds"] += len(ls)*len(rs)
                        both_zero = zero_count(left)*zero_count(right)
                        effective = relative + 3*both_zero
                        gauge = 4**sum(pair == (0,0) for pair in z)
                        assert (4*effective)%gauge == 0 and (a*effective)%gauge == 0
                        measured_count += 4*effective//gauge
                        measured_oriented += a*effective//gauge
                        stats["compatible orbit plans"] += 1
                        winning.append((z,s,g))
        if measured_count:
            # The shell count and the oriented single-site measurement above
            # are fixed BEFORE resolving any relative phases or any words.
            for z,s,g in winning:
                # Resolve only the surviving relative phases; the
                # right absolute phase follows from the actual prime.
                for u_index, u in enumerate(powers):
                    l = (s[0]+u*s[2]) % p
                    if value(g,pow(l,4,p),p):
                        continue
                    for v_index, v in enumerate(powers):
                        r = (s[1]+v*s[3]) % p
                        if pow(l,4,p) != pow(r,4,p):
                            continue
                        for i, phase in enumerate(powers):
                            right_indices = range(4) if r == 0 else (
                                powers.index(-phase*l*pow(r,-1,p) % p),)
                            for j in right_indices:
                                stats["gauge completions verified"] += 1
                                turns = (i,j,i+u_index,j+v_index)
                                pairs = [rotate(pair,turn) for pair,turn in zip(z,turns)]
                                word = tuple(x for x,y in pairs) + tuple(y for x,y in pairs)
                                assert sum(x*x for x in word) == E
                                assert sum(x*pow(omega,k,p) for k,x in enumerate(word)) % p == 0
                                answers.add(word)
        if answers:
            state = sorted(answers)
            ranks = {w:i for i,w in enumerate(state)}
            assert all(ranks[state[i]] == i for i in range(len(state)))
            oriented = sum(max(0,w[0])**2 for w in state)
            assert len(state) == measured_count and oriented == measured_oriented
            assert oriented == E*len(state)//(2*n)
            return E, state, stats, oriented
    raise AssertionError("pigeonhole cap exhausted")


def independent(p,w,bound):
    shells = Counter()
    survivors = set()
    def visit(i,word,e,r):
        if i == 8:
            if e and r % p == 0:
                shells[e] += 1
                survivors.add(tuple(word))
            return
        rad = isqrt(bound-e)
        for x in range(-rad,rad+1):
            visit(i+1,word+[x],e+x*x,r+x*pow(w,i,p))
    visit(0,[],0,0)
    return shells,survivors


if __name__ == "__main__":
    for p,w in [(17,3),(97,8),(881,767)]:
        grade, state, stats, oriented = state_from_input(p,w)
        shells,check = independent(p,w,grade)
        assert check == set(state) and dict(shells) == {grade:len(state)}
        supports = Counter(sum(x!=0 for x in word) for word in state)
        keys = Counter((sum(x*x for x in word[::2]),
                        sum(word[i]*pow(w,i,p) for i in range(0,8,2)) % p) for word in state)
        print("native (n,p,omega):", (8,p,w), "minimum:",grade,"physical count:",len(state))
        print("  support sizes:",dict(supports),"oriented single-site energy sum:",oriented)
        print("  occupied balanced keys:",len(keys),"key multiplicity histogram:",dict(Counter(keys.values())))
        print("  input search:",dict(stats))
