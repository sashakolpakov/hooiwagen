"""Exact stochastic row DP and Gram-certificate replay on a noncyclic module.

Standalone Python 3.9+ standard library. R=Z[X]/(X^4+1), M in R^2 is
v=(1+X)u (mod 65536) and u(1)=0 (mod 2). The additive quotient is
(Z/65536)^4 + Z/2. All stochastic errors and all PSD checks are exact.
"""
import math
import random
from collections import Counter
from fractions import Fraction

N = 4
MOD = 65536
D = 2*N
INDEX = 2*MOD**N
R = 32


def rotate(x):
    return (-x[-1],) + tuple(x[:-1])


def syndrome(word):
    u, v = word[:N], word[N:]
    ju = rotate(u)
    return tuple((b-a-c)%MOD for a,b,c in zip(u,v,ju)) + (sum(u)%2,)


def rotate_syndrome(s):
    return tuple(x%MOD for x in rotate(s[:N])) + (s[-1],)


def unit(j):
    return tuple(int(j==k) for k in range(D))


COLUMNS = [syndrome(unit(j)) for j in range(D)]
ZERO = (0,)*(N+1)


def character_row(q, rng):
    # Sample the four cyclic characters and the independent order-two character.
    coeffs = [rng.randrange(MOD) for _ in range(N)]
    bit = rng.randrange(2)
    row, errors = [], []
    for s in COLUMNS:
        phase = (sum(a*b for a,b in zip(coeffs,s[:N])) + bit*s[-1]*(MOD//2))%MOD
        numerator = q*phase
        base, rem = divmod(numerator,MOD)
        rounded = base + int(rng.randrange(MOD)<rem)
        row.append(rounded%q)
        errors.append(rounded*MOD - numerator)
    return row,errors


def shell(B):
    def fill(word,left):
        if len(word)==D:
            if left==0:
                yield word
            return
        for v in range(-math.isqrt(left),math.isqrt(left)+1):
            yield from fill(word+(v,),left-v*v)
    yield from fill((),B)


def pass_word(word, rows, q, w):
    for row in rows:
        r = sum(x*y for x,y in zip(word,row))%q
        if min(r,q-r)>w:
            return False
    return True


def tree_price(B,rows,q,w):
    # Sparse exact DP; lexical order is fixed for the entire price.
    zero_key = (0,)*len(rows)
    states = {(0,zero_key):()}
    for j in range(D):
        h = tuple(row[j] for row in rows)
        nxt = {}
        for (old,key),word in states.items():
            m = math.isqrt(B-old)
            for v in range(-m,m+1):
                key2 = tuple((a+v*b)%q for a,b in zip(key,h))
                state = (old+v*v,key2)
                candidate = word+(v,)
                if state not in nxt or candidate<nxt[state]:
                    nxt[state] = candidate
        states = nxt
    return min((word for (energy,key),word in states.items() if energy==B
                and all(min(a,q-a)<=w for a in key)),default=None)


def positive_pivots(mat):
    # Sufficient strict PSD certificate; abort on zero or negative pivots.
    m = [list(map(Fraction,row)) for row in mat]
    pivots = []
    for i in range(len(m)):
        pivot = m[i][i]
        if pivot<=0:
            return []
        pivots.append(pivot)
        for j in range(i+1,len(m)):
            scale = m[j][i]/pivot
            for k in range(i+1,len(m)):
                m[j][k] -= scale*m[i][k]
    return pivots


def query(B,rng):
    words = list(shell(B))
    # Reference exhaustive answer is used solely as an independent check.
    native = [x for x in words if syndrome(x)==ZERO]
    earlier = words[:words.index(native[0])] if native else words
    ranks = Counter(syndrome(x) for x in earlier)
    H, F = len(ranks),max(ranks.values(),default=0)
    # The published fixed-modulus schedule, with an actual group much larger
    # than the relevant auxiliary joint table. Width and q do not use H or F.
    hmax = 2*((2*INDEX-1).bit_length())+16
    w = math.isqrt(16*hmax*B-1)+1
    q = 32*(w+B+1)
    stats = []
    for h in range(1,hmax+1):
        if q**h >= INDEX:
            raise AssertionError("fixture reached exact-group fallback")
        empty = foreign = hit = 0
        gram = [[0]*D for _ in range(D)]
        for _ in range(R):
            sampled = [character_row(q,rng) for _ in range(h)]
            rows = [row for row,_ in sampled]
            answer = tree_price(B,rows,q,w)
            assert answer == next((x for x in words if pass_word(x,rows,q,w)),None)
            if answer is not None:
                if syndrome(answer)==ZERO:
                    hit += 1
                    assert answer in native
                    break
                foreign += 1
            else:
                empty += 1
                for _, e in sampled:
                    for i in range(D):
                        for j in range(D):
                            gram[i][j] += e[i]*e[j]
        stats.append((h,empty,foreign,hit))
        if hit:
            print("B",B,"q",q,"w",w,"H,F",H,F,"native",len(native),
                  "answer",answer,"rounds (h,empty,foreign,hit)",stats)
            return True
        if empty >= R//2:
            margin = [[(empty*w*w*MOD**2 if i==j else 0)-B*gram[i][j]
                       for j in range(D)] for i in range(D)]
            if positive_pivots(margin):
                assert not native
                print("B",B,"q",q,"w",w,"H,F",H,F,"native",len(native),
                      "exact PSD pivots",D,"empty tables",empty,
                      "rounds (h,empty,foreign,hit)",stats)
                return False
    raise AssertionError("no certificate")


def main():
    # Algebraic quotient checks. The v columns give all systematic modular
    # coordinates; (1,1+X) gives the independent binary coordinate.
    for j in range(D):
        x = unit(j)
        assert syndrome(rotate(x[:N])+rotate(x[N:])) == rotate_syndrome(syndrome(x))
    order_two = (1,0,0,0, 1,1,0,0)
    assert syndrome(order_two) == (0,0,0,0,1) and sum(x*x for x in order_two)==3
    witness = (1,-1,0,0, 1,0,-1,0)
    assert syndrome(witness)==ZERO and sum(x*x for x in witness)==4
    counts = {B:sum(syndrome(x)==ZERO for x in shell(B)) for B in range(1,5)}
    assert [counts[i] for i in (1,2,3)] == [0,0,0] and counts[4]>0
    rng = random.Random(202612043)
    assert not query(3,rng)
    assert query(4,rng)
    print("full nonzero shells through four",counts,"finite group order",INDEX)


if __name__ == "__main__":
    main()
