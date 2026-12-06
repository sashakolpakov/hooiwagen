"""Portable exact replay of the native CRT source and stochastic feedback.

Python 3.9+ standard library only. The 128-dimensional check builds about 2.7
million packed integers and can use roughly 200 MB of memory. No native word,
shell orbit, fixture file, or result of a lattice reduction is an input.
"""
import argparse
import bisect
import itertools
import math
import operator
import random
from collections import Counter, defaultdict
from fractions import Fraction


def uniform_rounded_row(powers, prime, modulus, rng):
    multiplier = rng.randrange(prime)
    row = []
    for power in powers:
        numerator = (multiplier * power) % prime
        if numerator > prime // 2:
            numerator -= prime
        floor, rem = divmod(modulus * numerator, prime)
        row.append(floor + int(rng.randrange(prime) < rem))
    return row


def residue(row, word, modulus):
    return sum(h * x for h, x in zip(row, word)) % modulus


def distance(r, modulus):
    return min(r, modulus-r)


def signed_rotation_orbit(word):
    word = tuple(word)
    result = set()
    for _ in range(len(word)):
        result.add(word)
        result.add(tuple(-x for x in word))
        word = (-word[-1],) + word[:-1]
    return result


def enumerate_native_through_seven(n, p, root):
    """Anchor a unit at zero, then search at most six further signed sites."""
    assert n == 128 and pow(root, n, p) == p-1
    powers = [pow(root, j, p) for j in range(n)]
    # Low 24 bits store up to three distinct signed nonzero sites, eight bits
    # per token. The high bits are the field residue. This sorts by residue.
    bits = 24
    mask = (1 << bits)-1
    lists = [[0]]
    def decode(token, length):
        values = []
        for _ in range(length):
            entry = token & 255
            site = entry & 127
            values.append((site, -1 if entry & 128 else 1))
            token >>= 8
        return tuple(reversed(values))
    for length in (1, 2, 3):
        records = []
        signs_list = list(itertools.product((0, 1), repeat=length))
        for sites in itertools.combinations(range(1,n), length):
            for negs in signs_list:
                token = 0
                val = 0
                for site, neg in zip(sites, negs):
                    token = (token << 8) | (site+128*neg)
                    val += (-1 if neg else 1)*powers[site]
                records.append(((val % p) << bits) | token)
        records.sort()
        lists.append(records)
    def bucket(records, key):
        left = bisect.bisect_left(records, key << bits)
        right = bisect.bisect_left(records, (key+1) << bits)
        return range(left,right)
    anchored = set()
    def insert(signed):
        indices = [j for j,_ in signed]
        if len(indices) != len(set(indices)):
            return
        word = [0]*n
        word[0] = 1
        for j, digit in signed:
            word[j] = digit
        assert residue(powers,word,p) == 0
        assert sum(x*x for x in word) <= 7
        anchored.add(tuple(word))
    # Pure signed units, counting the anchored unit. Insist that the first
    # list owns the lower sites for uniqueness.
    for remaining in range(7):
        ell = remaining//2
        r = remaining-ell
        left_list, right_list = lists[ell], lists[r]
        for item in left_list:
            key = (-1 - (item >> bits)) % p
            for index in bucket(right_list,key):
                left = decode(item & mask,ell)
                right = decode(right_list[index] & mask,r)
                if not left or not right or left[-1][0] < right[0][0]:
                    insert(left+right)
    # One double site and at most three units, one of them anchored. A lone
    # double cannot vanish, as 2 and every power are nonzero mod p.
    for double_site in range(1,n):
        for digit in (-2,2):
            key = (-1 - digit*powers[double_site]) % p
            for length in (0,1,2):
                records = lists[length]
                for index in bucket(records,key):
                    insert(((double_site,digit),)+decode(records[index] & mask,length))
    # Two double sites already cost eight. Every other nonzero word through
    # seven contains a unit that can be rotated and signed to our anchor.
    native = set()
    for f in anchored:
        if f not in native:
            native.update(signed_rotation_orbit(f))
    counts = Counter(sum(x*x for x in f) for f in native)
    assert counts == {7:2560} and len(anchored) == 70
    print("n128 exhaustive native ball through seven:",dict(counts),
          "anchored words",len(anchored))
    return native


def crt(values, moduli):
    Q = math.prod(moduli)
    return sum(v*(Q//q)*pow(Q//q,-1,q) for v,q in zip(values,moduli)) % Q


def shell_histogram(weights, Q, B):
    hist = [[0]*Q for _ in range(B+1)]
    hist[0][0] = 1
    for weight in weights:
        new = [row[:] for row in hist]
        for digit in range(-math.isqrt(B), math.isqrt(B)+1):
            if not digit:
                continue
            shift = (digit*weight) % Q
            for e in range(digit*digit,B+1):
                row = hist[e-digit*digit]
                moved = row[-shift:]+row[:-shift] if shift else row
                new[e] = list(map(operator.add,new[e],moved))
        hist = new
    return hist[B]


def replay_source():
    n, p, root, B = 128,5233184513,3567123032,7
    # Define all rows and the cutoff solely from written inputs and the seed.
    moduli = (127,131)
    Q = math.prod(moduli)
    bound = B*len(moduli)
    rng = random.Random(20261204)
    powers = [pow(root,j,p) for j in range(n)]
    rows = [uniform_rounded_row(powers,p,q,rng) for q in moduli]
    weights = [crt(column,moduli) for column in zip(*rows)]
    hist = shell_histogram(weights,Q,B)
    N = sum(hist)
    assert N == 2**7*math.comb(n,7)+16*n*math.comb(n-1,3)
    def passes(r):
        return sum(distance(r%q,q)**2 for q in moduli) <= bound
    admitted = sum(v for r,v in enumerate(hist) if passes(r))
    native = enumerate_native_through_seven(n,p,root)
    hits = sum(passes(residue(weights,f,Q)) for f in native)
    assert (N,admitted,hits) == (12099984537600,32728383172,2556)
    gain = Fraction(hits*N,admitted*len(native))
    print("n128 physical shell",str(len(native))+"/"+str(N),
          "CRT admission",str(hits)+"/"+str(admitted),
          "gain",float(gain),"table group size",Q)


def full_slice_words(n,B,score):
    def visit(word,rem):
        if len(word)==n:
            if rem==0 and sum(i*x for i,x in enumerate(word))==score:
                yield tuple(word)
            return
        for x in range(-math.isqrt(rem),math.isqrt(rem)+1):
            word.append(x)
            yield from visit(word,rem-x*x)
            word.pop()
    yield from visit([1],B-1)


def price(row,B,score,modulus,w):
    """Least lex word at energy B, score sum j*x_j, and x_0=1."""
    states = {(1,0,row[0]%modulus):(1,)}
    for j,h in enumerate(row[1:],1):
        successor = {}
        for (energy,old_score,r),word in states.items():
            rem = B-energy
            for x in range(-math.isqrt(rem),math.isqrt(rem)+1):
                state = (energy+x*x,old_score+j*x,(r+h*x)%modulus)
                candidate = word+(x,)
                if state not in successor or candidate<successor[state]:
                    successor[state] = candidate
        states = successor
    return min((word for (energy,s,r),word in states.items()
                if energy==B and s==score and distance(r,modulus)<=w),
               default=None)


def replay_feedback():
    n,p,root,B = 8,337,191,6
    powers = [pow(root,i,p) for i in range(n)]
    w = math.isqrt(4*B-1)+1
    initial = math.isqrt(16*B-1)+1
    rng = random.Random(202612042)
    R = 7
    # Three preset scores; build exhaustive controls independently of the pricer.
    for score in (3,4,17):
        words = sorted(full_slice_words(n,B,score))
        native = [x for x in words if residue(powers,x,p)==0]
        preceding = words[:words.index(native[0])] if native else words
        groups = Counter(residue(powers,x,p) for x in preceding)
        H,F = len(groups), max(groups.values(),default=0)
        q = initial
        attempts = []
        while True:
            empty = wrong = correct = 0
            for _ in range(1 if q==p else R):
                row = powers if q==p else uniform_rounded_row(powers,p,q,rng)
                width = 0 if q==p else w
                answer = price(row,B,score,q,width)
                exhaustive = next((x for x in words
                                   if distance(residue(row,x,q),q)<=width),None)
                assert answer == exhaustive
                if answer is None:
                    empty += 1
                elif residue(powers,answer,p):
                    wrong += 1
                else:
                    correct += 1
                    assert answer in native
                    break
            attempts.append((q,empty,wrong,correct))
            if correct or q==p or 2*empty>R:
                assert bool(correct)==bool(native)
                break
            q = min(p,2*q)
        print("n8 score",score,"N",len(words),"native",len(native),"H",H,"F",F,
              "rounds (modulus,empty,foreign,native)",attempts)
        if score==3:
            assert (len(words),len(native),H,F)==(31,1,17,1)
        if score==17:
            assert (len(words),len(native),H,F)==(12,1,7,1)
        if score==4:
            assert not native and words


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only",choices=("n8","n128"))
    args = parser.parse_args()
    if args.only != "n128":
        replay_feedback()
    if args.only != "n8":
        replay_source()
