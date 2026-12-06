"""Exact shells for all A in small R/QR; x,y are ordinary Euclidean words."""
from collections import Counter
from itertools import product


def binary_shortest(multiplier):
    """Return an integer shortest pair (x, y) in y = A*x mod 2, constant coefficient first."""
    a = tuple(multiplier)
    n = len(a)
    if n < 2 or n & (n - 1) or any(bit not in (0, 1) for bit in a):
        raise ValueError("expected binary coefficients in a power-of-two degree of at least two")
    zero = (0,) * n
    one = (1,) + zero[1:]
    weight = sum(a)
    if weight <= 1:
        return one, a
    half = n // 2
    if a[:half] == a[half:]:
        half_word = one[:half] + one[:half]
        return half_word, zero
    if weight == 2:
        return one, a
    return (2,) + zero[1:], zero


def summarize(profiles):
    """Count graphs with the coordinate shell and with extra minimizers."""
    minima = Counter()
    standard = mixed = pure = total = 0
    for (mu,extra,mix),copies in profiles.items():
        total += copies
        minima[mu] += copies
        standard += copies*(extra==0 and mix==0)
        pure += copies*(extra>0)
        mixed += copies*(mix>0)
    return total,dict(sorted(minima.items())),standard,pure,mixed


def shell(Q,extra,mix):
    """Pure x extras and mixed words include all their shortest signed lifts."""
    mu = min([Q*Q]+list(extra)+list(mix))
    return mu,extra[mu],mix[mu]


def rotate(a,n):
    return ((a << 1) & ((1 << n)-1)) | (a >> (n-1))


def fold(a,width):
    """Reduction modulo 1+T^width over F2."""
    mask = (1 << width)-1
    out = 0
    while a:
        out ^= a & mask
        a >>= width
    return out


def necklaces(n):
    todo = set(range(1 << n))
    while todo:
        a = next(iter(todo))
        orbit,b = {a},rotate(a,n)
        while b!=a:
            orbit.add(b)
            b = rotate(b,n)
        todo.difference_update(orbit)
        yield a,len(orbit)


def binary(n):
    """Orbit reduction on A and x separately; ordinary modulo-two products."""
    words = list(necklaces(n))
    inputs = [(tuple(i for i in range(n) if x & (1 << i)),size)
              for x,size in words if 0<x.bit_count()<=4]
    profiles,events = Counter(),Counter()
    for A,copies in words:
        rotations = [A]
        for _ in range(n-1):
            rotations.append(rotate(rotations[-1],n))
        extra,mix = Counter(),Counter()
        for support,size in inputs:
            y = 0
            for i in support:
                y ^= rotations[i]
            s = len(support)+y.bit_count()
            if s<=4:
                (mix if y else extra)[s] += size*(1 << s)
        profile = shell(2,extra,mix)
        coefficients = tuple((A >> j) & 1 for j in range(n))
        x, y = binary_shortest(coefficients)
        residue = 0
        for j, digit in enumerate(x):
            if digit % 2:
                residue ^= rotations[j]
        assert y == tuple((residue >> j) & 1 for j in range(n))
        assert profile[0] == sum(digit * digit for digit in x + y)
        profiles[profile] += copies
        if n>=8:
            pure = fold(A,n//4)==0
            opposite = fold(A,n//2).bit_count()==1
            assert pure==bool(extra) and not (pure and opposite)
            if opposite:
                assert mix[4]
            events['pure'] += copies*pure
            events['opposite'] += copies*opposite
            events['other'] += copies*bool(mix and not pure and not opposite)
    if n>=8:
        assert events['pure']==2**(3*n//4)
        assert events['opposite']==(n//2)*2**(n//2)
        print(f'n={n} bad full shells by first obstruction: {dict(events)}')
    return profiles


def general(n,Q):
    """Full finite-ring table, with direct signed negacyclic convolution."""
    residues = list(product(range(Q),repeat=n))
    costs = {x:sum(min(t,Q-t)**2 for t in x) for x in residues}
    lifts = {x:2**sum(2*t==Q for t in x) for x in residues}
    profiles = Counter()
    for A in residues:
        extra,mix = Counter(),Counter()
        for x in residues:
            if not any(x) or costs[x]>Q*Q:
                continue
            y = [0]*n
            for i,ai in enumerate(A):
                for j,xj in enumerate(x):
                    k = i+j
                    y[k%n] += ai*xj if k<n else -ai*xj
            y = tuple(t%Q for t in y)
            s = costs[x]+costs[y]
            if s<=Q*Q:
                (mix if any(y) else extra)[s] += lifts[x]*lifts[y]
        profiles[shell(Q,extra,mix)] += 1
    return profiles


def physical(n,Q):
    """Small independent original-lattice shell, without residue pricing."""
    polys = list(product(range(Q),repeat=n))
    table = {A:({}, {}) for A in polys}
    def visit(w,left):
        if len(w)<2*n:
            for t in range(-Q,Q+1):
                if t*t<=left:
                    visit(w+(t,),left-t*t)
            return
        x,y = w[:n],w[n:]
        if all(t%Q==0 for t in x):
            return
        for A,(extras,mixed) in table.items():
            h = [0]*(2*n-1)
            for i,a in enumerate(A):
                for j,b in enumerate(x):
                    h[i+j] += a*b
            h += [0]
            if all((h[i]-h[n+i]-y[i])%Q==0 for i in range(n)):
                counts = mixed if any(y) else extras
                s = Q*Q-left
                counts[s] = counts.get(s,0)+1
    visit((),Q*Q)
    return Counter(shell(Q,Counter(a),Counter(b)) for a,b in table.values())


def main():
    for n in (2,4,8,16):
        profiles = binary(n)
        out = summarize(profiles)
        assert out[0]==2**n
        if n<=8:
            assert profiles==general(n,2)
        if n<=4:
            assert profiles==physical(n,2)
        if n==16:
            assert out==(65536,{1:1,2:271,3:112,4:65152},57664,4080,4032)
        print(f'n={n}, Q=2: total, mu histogram, only {4*n} coordinate '
              f'minima, extra pure, mixed = {out}')
    for n,Q in ((2,3),(2,4),(4,3),(4,4)):
        profiles = general(n,Q)
        out = summarize(profiles)
        assert out[0]==Q**n
        if n==2:
            assert profiles==physical(n,Q)
        print(f'n={n}, Q={Q}: total, mu histogram, only {4*n} coordinate '
              f'minima, extra pure, mixed = {out}')


if __name__=='__main__':
    main()
