"""Implicit orthant cross-key counts using binary matrix products over F_65521."""

from math import isqrt
import numpy as np
from flint import nmod_mat


FIELD = 65521


def factor_rows(mat):
    """Exact rank factorization. Matrix dimensions in these replays fit int64 products."""
    reduced, rank = nmod_mat(mat.shape[0], mat.shape[1], mat.flatten().tolist(), FIELD).rref()
    if not rank:
        return None
    basis = np.asarray(reduced.tolist()[:rank], dtype=np.int64)
    pivots = [np.flatnonzero(row)[0] for row in basis]
    return mat[:, pivots], basis


def product(a, b):
    assert a.shape[1] * (FIELD - 1)**2 < 2**63
    return (a @ b) % FIELD


def left_sweep(cores):
    cores = list(cores)
    for i in range(len(cores) - 1):
        a, b = cores[i]
        factors = factor_rows(np.vstack((a, b)))
        if factors is None:
            return None
        left, right = factors
        cores[i] = left[:len(a)], left[len(a):]
        cores[i+1] = tuple(product(right, m) for m in cores[i+1])
    return cores if any(np.any(m) for m in cores[-1]) else None


def reverse(cores):
    return [tuple(m.T for m in pair) for pair in reversed(cores)]


def minimize(cores):
    if cores is None:
        return None
    reachable = left_sweep(cores)
    if reachable is None:
        return None
    observable = left_sweep(reverse(reachable))
    return None if observable is None else reverse(observable)


def add(cores):
    terms = [v for v in cores if v is not None]
    if not terms:
        return None
    if len(terms) == 1:
        return terms[0]
    result = []
    for j, inputs in enumerate(zip(*terms)):
        mats = []
        for bit in (0, 1):
            pieces = [pair[bit] for pair in inputs]
            if j == 0:
                val = np.hstack(pieces)
            elif j + 1 == len(terms[0]):
                val = np.vstack(pieces)
            else:
                val = np.zeros((sum(x.shape[0] for x in pieces),
                                sum(x.shape[1] for x in pieces)), dtype=np.int64)
                pos = col = 0
                for part in pieces:
                    rows, cols = part.shape
                    val[pos:pos+rows, col:col+cols] = part
                    pos += rows
                    col += cols
            mats.append(val)
        result.append(tuple(mats))
    return result


def compose(cores, initial, final, step):
    """Substitute a deterministic two-state transducer, fixing its two boundaries."""
    if cores is None:
        return None
    result = []
    for j, pair in enumerate(cores):
        starts = [initial] if j == 0 else [0, 1]
        ends = [final] if j+1 == len(cores) else [0, 1]
        rows, cols = pair[0].shape
        mats = []
        for bit in (0, 1):
            val = np.zeros((len(starts)*rows, len(ends)*cols), dtype=np.int64)
            for idx, carry in enumerate(starts):
                out, nxt = step(j, bit, carry)
                if nxt in ends:
                    col = ends.index(nxt) * cols
                    val[idx*rows:(idx+1)*rows, col:col+cols] = pair[out]
            mats.append(val)
        result.append(tuple(mats))
    return result


def integer_read(cores, displacement):
    """At input r return h(r+displacement), with zero outside the unsigned bit range."""
    if cores is None:
        return None
    def step(j, bit, carry):
        u = bit + ((displacement >> j) & 1) + carry
        return u % 2, u // 2
    return compose(cores, 0, int(displacement < 0), step)


def restrict_prime(cores, p):
    def step(j, bit, borrow):
        return bit, int(((p-1) >> j) % 2 < bit + borrow)
    return compose(cores, 0, 0, step)


def shifted(cores, displacement, p):
    if cores is None:
        return None
    d = displacement % p
    if d == 0:
        return cores
    return minimize(restrict_prime(add([integer_read(cores, d),
                                        integer_read(cores, d-p)]), p))


def dot(a, b):
    if a is None or b is None:
        return 0
    env = np.ones((1, 1), dtype=np.int64)
    for p, q in zip(a, b):
        env = sum(product(product(x.T, env), y) for x, y in zip(p, q)) % FIELD
    return int(env[0, 0])


class RankLimit(Exception):
    pass


def compile_inputs(weights, p, half, rank_limit=None):
    bits = p.bit_length()
    one = np.ones((1, 1), dtype=np.int64)
    singleton = [(one, one*0) for _ in range(bits)]
    prefix = [[singleton] + [None] * half]
    max_rank = 1
    counts = [1]+[0]*half
    for w in weights:
        old = prefix[-1]
        layer = []
        for e in range(half+1):
            terms = [shifted(old[e-d*d], -w*d, p) for d in range(isqrt(e)+1)]
            value = minimize(add(terms))
            if value is not None:
                max_rank = max(max_rank, max(pair[0].shape[1] for pair in value))
                if rank_limit is not None and max_rank > rank_limit:
                    raise RankLimit((len(prefix), e, max_rank))
            layer.append(value)
        prefix.append(layer)
        counts = [sum(counts[e-d*d] for d in range(isqrt(e)+1)) for e in range(half+1)]
    return prefix, counts, max_rank


def run(n, p, omega, cap, scale=1, rank_limit=None):
    half = cap // 2
    weights = [scale * pow(omega, j, p) % p for j in range(1, n)]
    prefix, counts, max_rank = compile_inputs(weights, p, half, rank_limit)
    # This small replay uses one field that represents every count exactly.
    assert sum(counts)**2 < FIELD

    def cost(j, e, h, displacement):
        return dot(prefix[j][e], shifted(prefix[j][h], displacement, p))

    def unrank(j, e, h, delta, rank):
        if not j:
            assert e == h == rank == 0 and delta % p == 0
            return (), ()
        w = weights[j-1]
        for x in range(isqrt(e)+1):
            for y in range(isqrt(h)+1):
                residual = (delta+w*(x-y)) % p
                size = cost(j-1, e-x*x, h-y*y, residual)
                if rank < size:
                    xs, ys = unrank(j-1, e-x*x, h-y*y, residual, rank)
                    return xs+(x,), ys+(y,)
                rank -= size
        raise AssertionError("rank outside block")

    outputs = []
    for c in range(-isqrt(cap), isqrt(cap)+1):
        if c == 0:
            continue
        for e in range(half+1):
            for h in range(min(half,cap-c*c-e)+1):
                delta = scale*c % p
                for i in range(cost(n-1, e, h, delta)):
                    x, y = unrank(n-1, e, h, delta, i)
                    f = (c,)+tuple(a-b for a,b in zip(x,y))
                    q = sum(a*a for a in f)
                    assert q <= cap and sum(a*pow(omega,j,p) for j,a in enumerate(f)) % p == 0
                    outputs.append((q, f))
    mu = min(q for q,_ in outputs)
    ground = [f for q,f in outputs if q == mu]
    print(f"n={n} p={p} scale={scale} cap={cap} max_rank={max_rank} "
          f"child_words={sum(counts)} records={len(outputs)} ground={len(ground)} mu={mu}")
    return outputs


if __name__ == "__main__":
    from orthant_neighbor_state import bounded_words
    for n,p,w,cap,scale in [(4,17,2,5,1),(8,337,191,7,1),(8,337,191,7,13),
                             (16,1153,194,5,1),(8,3217,279,11,1)]:
        hits = run(n,p,w,cap,scale)
        # Independent signed shell and physical representation audit, after contraction.
        from collections import Counter
        actual = Counter(f for _,f in hits)
        want = Counter()
        weights = [pow(w,i,p) for i in range(1,n)]
        catalog = list(bounded_words(weights,cap//2,signed=False))
        for x,e,r in catalog:
            for y,h,s in catalog:
                c=(s-r+p//2)%p-p//2
                if c and e+h+c*c<=cap:
                    want[(c,)+tuple(a-b for a,b in zip(x,y))] += 1
        assert actual == want
        physical_mu=min(q for _,q,total in bounded_words([1]+weights,cap,True)
                        if q and total % p == 0)
        assert physical_mu == min(q for q,_ in hits)

    # Select a usable gauge by actual numerical ranks before decoding a root.
    for scale in range(1, 17):
        try:
            hits = run(8, 337, 191, 7, scale, rank_limit=12)
        except RankLimit as overflow:
            print(f"gauge={scale} first overflow (physical prefix, energy, rank)={overflow}")
            continue
        print(f"first accepted gauge at cap 12: {scale}")
        break
    else:
        raise AssertionError("fixture contained no affordable gauge")
