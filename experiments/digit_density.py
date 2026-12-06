"""Exhaustive unit-multiplier distributions for Euclidean digit graphs."""
from collections import Counter, defaultdict
from math import gcd, isqrt


def ball(dim, cap):
    def visit(w,left):
        if len(w)==dim:
            yield cap-left,w
            return
        for a in range(-isqrt(left),isqrt(left)+1):
            yield from visit(w+(a,),left-a*a)
    return visit((),cap)


def evaluate(w,b,q):
    value = 0
    for a in reversed(w):
        value = (b*value+a)%q
    return value


def rotations(w):
    out = set()
    for _ in range(2*len(w)):
        out.add(w)
        w = (-w[-1],)+w[:-1]
    return out


def distribution(n,b,h):
    assert (b**n+1)%h==0 and h in (1,2)
    q = (b**n+1)//h
    carry = b*b+1
    half = n*((b-1)//2)**2+b if h==2 else carry+1
    cap = min(carry,half)
    expected = set()
    if cap==carry:
        expected.update(rotations((b,-1)+(0,)*(n-2)))
    if cap==half:
        expected.update(rotations(((b+1)//2,)+((b-1)//2,)*(n-1)))
    costs, shell = {},set()
    for s,w in ball(n,cap):
        if s==0:
            continue
        t = evaluate(w,b,q)
        if t==0:
            assert s==cap
            shell.add(w)
        elif s<costs.get(t,cap+1):
            costs[t] = s
    assert shell==expected
    H = {pow(b,j,q) for j in range(2*n)}
    # Either word can be rotated independently. Check costs on the full orbit.
    local = defaultdict(list)
    unseen = set(costs)
    while unseen:
        y = next(iter(unseen))
        orbit = {y*a%q for a in H}
        assert all(costs[z]==costs[y] for z in orbit)
        unseen.difference_update(orbit)
        local[costs[y]].append(y)
    units = {a for a in range(1,q) if gcd(a,q)==1}
    label = {}
    for a in units:
        if a not in label:
            label.update((a*t%q,a) for t in H)
    best = dict.fromkeys(label.values(),cap+1)
    # Solve x=Ay for every possible gcd(y,q), including nonunit y.
    for j,ys in local.items():
        for y in ys:
            d = gcd(y,q)
            e = q//d
            inv = pow(y//d,-1,e)
            for i,xs in local.items():
                if i+j>cap:
                    continue
                for x in xs:
                    if x%d:
                        continue
                    for a in range(x//d*inv%e,q,e):
                        if a in label:
                            key = label[a]
                            best[key] = min(best[key],i+j)
    mixed = {a:best[label[a]] for a in units}
    if n<=4:
        # No orbit reduction or cost table: check every unit on physical pairs.
        direct = dict.fromkeys(units,cap+1)
        for s,w in ball(2*n,cap):
            if not (any(w[:n]) and any(w[n:])):
                continue
            x,y = evaluate(w[:n],b,q),evaluate(w[n:],b,q)
            for a in units:
                if (x-a*y)%q==0:
                    direct[a] = min(s,direct[a])
        assert direct==mixed
    hist = Counter(min(cap,e) for e in mixed.values())
    pure_only = sum(e>cap for e in mixed.values())
    return cap,len(shell),dict(sorted(hist.items())),pure_only


def main():
    for n,b,h in [(4,2,1),(4,3,2),(4,3,1),(8,2,1),(8,3,2),(16,2,1)]:
        cap,mult,hist,pure_only = distribution(n,b,h)
        if (n,b,h)==(16,2,1):
            assert hist=={2:32,3:800,4:8576,5:56128} and pure_only==11136
        print(f'n={n}, b={b}, q={(b**n+1)//h}: scalar mu={cap} '
              f'({mult} vectors), graph mu counts={hist}, '
              f'pure-shell multipliers={pure_only}')


if __name__=='__main__':
    main()
