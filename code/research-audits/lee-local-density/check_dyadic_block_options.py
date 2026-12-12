"""Exact counts of signed one-per-block words in an arbitrary dyadic syndrome."""

from collections import Counter
from itertools import product
from random import Random


def pascal_bit(t, k):
    return int(k & ~t == 0)


def repeated_count(cost, syndrome, order):
    """Number of choices with parity sequence in syndrome + (1+X)^order."""
    price = [pair[::-1] if bit else pair for pair, bit in zip(cost, syndrome)]
    while len(price) > 1:
        half = len(price) // 2
        children = zip(price[:half], price[half:])
        if order <= half:
            price = [(a*c+b*d, a*d+b*c) for (a, b), (c, d) in children]
        else:
            price = [(a*c, b*d) for (a, b), (c, d) in children]
            order -= half
    return sum(price[0]) if order == 0 else price[0][0]


def in_power(coeff, e):
    """Test exact ideal membership without constructing the possibly huge power."""
    vals = [abs(v) for v in coeff if v]
    if not vals:
        return True
    k = min((v & -v).bit_length() - 1 for v in vals)
    odd = [v >> k & 1 for v in coeff]
    remainder = next(i for i in range(len(coeff))
                     if sum(a * pascal_bit(j, i) for j, a in enumerate(odd)) & 1)
    return len(coeff) * k + remainder >= e


def count_options(b, Q, options, e):
    n = len(b)
    width = n // Q
    # An absent block is inactive; an active block with an empty list forbids all words.
    if e <= n:
        h, rem = divmod(e, Q)
        cost, extra = [], []
        for j in range(Q):
            received = [sum((b[j + Q*t] & 1) * pascal_bit(t, k)
                            for t in range(width)) & 1 for k in range(h + bool(rem))]
            extra.append(received[h] if rem else 0)
            counts = [0, 0]
            if j not in options:
                if not any(received[:h]):
                    counts[0] = 1
            else:
                # Read t mod 2^ceil(log2 h) at the power-of-two coefficients.
                bits = (h - 1).bit_length() if h else 0
                residue = sum(received[1 << i] << i for i in range(bits))
                if all(received[k] == pascal_bit(residue, k) for k in range(h)):
                    for pos in options[j]:
                        t = (pos % n) // Q
                        if t % (1 << bits) == residue:
                            counts[pascal_bit(t, h) if rem else 0] += 1
            cost.append(counts)
        return repeated_count(cost, extra, rem)

    support = {i for i, c in enumerate(b) if c & 1}
    if len(support) != len(options) or {i % Q for i in support} != set(options):
        return 0
    if e >= 2*n:
        candidate = [0]*n
        for i in support:
            sign = 1 if b[i] % 4 == 1 else -1
            if i + (n if sign < 0 else 0) not in options[i % Q]:
                return 0
            candidate[i] = sign
        return int(in_power([x-y for x, y in zip(candidate, b)], e))
    cost = [(1, 0)]*n
    for i in support:
        allowed = options[i % Q]
        cost[i] = (int(i in allowed), int(i+n in allowed))
    extra = [((int(i in support)-b[i])//2) & 1 for i in range(n)]
    return repeated_count(cost, extra, e-n)


def pi_digits(coeff, e):
    """Independent test oracle. Divide by 1-X over the integers at each digit."""
    coeff = list(coeff)
    answer = 0
    for j in range(e):
        bit = sum(coeff) & 1
        answer += bit << j
        coeff[0] -= bit
        v = (coeff[0] - sum(coeff[1:])) // 2
        new = [v]
        for c in coeff[1:]:
            v += c
            new.append(v)
        coeff = new
    return answer


def representative(key, e, n):
    out = [0]*n
    for j in reversed(range(e)):
        out = [out[0] + out[-1] + (key >> j & 1)] + [
            c-p for p, c in zip(out, out[1:])]
    return out


def check(n, all_syndromes):
    rng = Random(n)
    checked, nonempty = 0, 0
    for Q in (1 << b for b in range(n.bit_length())):
        full = {j: list(range(j, 2*n, Q)) for j in range(Q)}
        sparse = {j: [p for p in full[j] if (p+3*j) % 5 != 1]
                  for j in range(Q) if j % 3 != 2}
        for options in (full, sparse, {}, {0: []}):
            words = []
            for word in product(*options.values()):
                x = [0]*n
                for pos in word:
                    x[pos % n] += 1 if pos < n else -1
                words.append(x)
            max_e = 2*n+2
            keys = [pi_digits(w, max_e) for w in words]
            for e in range(max_e + 1):
                mask = (1 << e) - 1
                counts = Counter(key & mask for key in keys)
                if all_syndromes:
                    trials = range(1 << e)
                else:
                    trials = set(rng.randrange(1 << e) for _ in range(20))
                    trials.update(rng.sample(sorted(counts), min(len(counts), 12)))
                for key in trials:
                    b = representative(key, e, n)
                    assert pi_digits(b, e) == key
                    got = count_options(b, Q, options, e)
                    assert got == counts[key], (n, Q, options, e, key, got, counts[key])
                    checked += 1
                    nonempty += bool(got)
    print(f"n={n}, e=0..{max_e}: {checked} exact counts, {nonempty} nonempty"
          + (" (all syndromes)" if all_syndromes else " (fixed sample)"))


def scored_fixture(edges):
    s = 4
    loc = [i + (2*s+1)*i*i for i in range(s+1)]
    n = 1 << (2*loc[-1]).bit_length()
    degrees = Counter(j for edge in edges for j in edge)
    lag = {loc[i]: degrees[i]-1 for i in range(1, s+1)}
    lag.update({loc[j]-loc[i]: 1 for i, j in edges})
    op_bound = 2*sum(abs(c) for c in lag.values())
    M = (s+5)*(1+op_bound)
    best, largest_independent = None, 0
    for spins in product((-1, 1), repeat=s+1):
        x = [0]*n
        for site, sign in zip(loc, spins):
            x[site] = sign
        value = M*(s+1)
        for k, c in lag.items():
            value += 2*c*sum(x[i]*x[(i+k) % n]*(1 if i+k < n else -1) for i in loc)
        bits = [(1+spins[0]*spin)//2 for spin in spins]
        conflicts = sum(bits[i]*bits[j] for i, j in edges)
        size = sum(bits[1:])
        integer_score = 2*conflicts - size
        assert value == M*(s+1) + 4*integer_score - 2*len(edges) + 2*s
        assert value > 4*M
        if conflicts == 0:
            largest_independent = max(largest_independent, size)
        best = value if best is None else min(best, value)
    assert best == M*(s+1) - 4*largest_independent - 2*len(edges) + 2*s
    assert (M-op_bound)*(s+5) > (M+op_bound)*(s+1)
    print(f"score n={n}, edges={len(edges)}, independent set={largest_independent}, "
          f"affine minimum={best}, homogeneous competitor={4*M}")


if __name__ == "__main__":
    check(4, True)
    check(8, False)
    assert count_options([1, 0, 0, 0], 1, {0: [0, 4]}, 10**100) == 1
    assert count_options([5, 0, 0, 0], 1, {0: [0, 4]}, 10**100) == 0
    print("Two e=10^100 membership checks passed.")
    scored_fixture([])
    scored_fixture([(1, 2), (2, 3), (3, 4)])
    scored_fixture([(1, 2), (1, 3), (2, 3), (3, 4)])
