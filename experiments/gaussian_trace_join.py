"""Exact energy, native residue and Gaussian trace join for n=8, p=17.

P is the kernel of evaluation at 3 modulo 17. For gamma=3+2i, i=X^4,
the coprime ideals P and gamma R give P/gamma P = R/gamma R by inclusion.
The latter is F_13[X]/(X^4-5). Its roots have order 16 and ord_16(13)=4.
Fix the trace multiplier 1+2X+3X^2+4X^3 before querying any shell.
The replay explicitly prices both the 17 native residues and the 13 trace
values. Stored half-word lists serve to return every physical witness.
"""

from collections import defaultdict
from itertools import product

P, ROOT, Q, I = 17, 3, 13, 5
CAP = 3
MULTIPLIER = (1, 2, 3, 4)


def multiply(a, b):
    result = [0] * 4
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            index = i + j
            result[index % 4] += ai * bj * (I if index >= 4 else 1)
    return tuple(c % Q for c in result)


def field_power(a, exponent):
    result = (1, 0, 0, 0)
    while exponent:
        if exponent & 1:
            result = multiply(result, a)
        a = multiply(a, a)
        exponent >>= 1
    return result


def frobenius_trace(word):
    tag = tuple((a + I * b) % Q for a, b in zip(word[:4], word[4:]))
    term = multiply(MULTIPLIER, tag)
    total = list(term)
    for _ in range(3):
        term = field_power(term, Q)
        total = [(a + b) % Q for a, b in zip(total, term)]
    assert total[1:] == [0, 0, 0]
    return total[0]


def half_buckets(offset):
    # In this power basis the field trace is four times the constant term.
    weights = (4, 4 * I * 4, 4 * I * 3, 4 * I * 2)
    scale = 1 if offset == 0 else I
    buckets = defaultdict(list)
    for word in product((-1, 0, 1), repeat=4):
        energy = sum(a * a for a in word)
        if energy <= CAP:
            residue = sum(a * pow(ROOT, offset + j, P) for j, a in enumerate(word)) % P
            trace = scale * sum(w * a for w, a in zip(weights, word)) % Q
            buckets[energy, residue, trace].append(word)
    return buckets


def join(left, right, energy, trace):
    result = []
    for (e, residue, t), words in left.items():
        suffixes = right.get((energy - e, -residue % P, (trace - t) % Q), ())
        result.extend(a + b for a in words for b in suffixes)
    return result


def direct_shells():
    result = defaultdict(set)
    for word in product((-1, 0, 1), repeat=8):
        energy = sum(a * a for a in word)
        if not 1 <= energy <= CAP:
            continue
        value = 0
        for a in reversed(word):
            value = (ROOT * value + a) % P
        if value == 0:
            result[energy, frobenius_trace(word)].add(word)
    return result


def main():
    assert pow(ROOT, 8, P) == P - 1
    assert (3 + 2 * I) % Q == 0 and I**2 % Q == Q - 1
    assert [pow(Q, d, 16) for d in (1, 2, 4)] == [13, 9, 1]
    left, right = half_buckets(0), half_buckets(4)
    reference = direct_shells()
    for side, table in (("left", left), ("right", right)):
        print(side, "half words", sum(map(len, table.values())), "occupied keys", len(table))
    for e in range(1, CAP + 1):
        counts = []
        for t in range(Q):
            words = join(left, right, e, t)
            assert len(set(words)) == len(words) and set(words) == reference[e, t]
            counts.append(len(words))
        print("energy", e, "native words", sum(counts), "trace counts", counts)
    singleton = join(left, right, CAP, 1)
    assert len(singleton) == 1
    print("trace 1 witness", singleton[0])


if __name__ == "__main__":
    main()
