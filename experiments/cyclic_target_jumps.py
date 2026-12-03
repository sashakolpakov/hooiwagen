"""Blind native first-shell search via a cyclic prefix automaton and signed jumps."""
from functools import lru_cache
from itertools import combinations, product
from math import factorial, isqrt
from flint import acb, ctx, nmod_mat, nmod_poly
from sympy.ntheory import discrete_log, nthroot_mod
from gaussian_terminal import gaussian_target, price

@lru_cache(None)
def automaton(patterns, digits):
    """Accept paths avoiding a sign-closed collection of patterns."""
    states = sorted({()} | {p[:j] for p in patterns for j in range(1, len(p))}, key=lambda w: (len(w), w))
    moves = {}
    for i, state in enumerate(states):
        for a in digits:
            word = state + (a,)
            if any((word[-len(p):] == p for p in patterns)):
                continue
            moves[i, a] = max((j for j, w in enumerate(states) if not w or word[-len(w):] == w), key=lambda j: len(states[j]))
    return (moves, [states.index(tuple((-a for a in w))) for w in states])

def transfer(n, e, patterns, domain):
    """Sum paths with the sign-twisted boundary over the chosen coefficient domain."""
    zero, one, mul, weight = domain
    digits = tuple(range(-isqrt(e), isqrt(e) + 1))
    if patterns:
        moves, negative = automaton(patterns, digits)
    else:
        moves, negative = ({(0, a): 0 for a in digits}, [0])
    total = zero
    for start, end in enumerate(negative):
        row = {(start, 0): one}
        for i in range(n):
            new = {}
            for (state, used), v in row.items():
                for a in digits:
                    state1 = moves.get((state, a))
                    if state1 is None or used + a * a > e:
                        continue
                    key = (state1, used + a * a)
                    term = mul(v, weight(i, a)) if a else v
                    new[key] = new.get(key, zero) + term
            row = new
        total = total + row.get((end, e), zero)
    return total

def marked(n, e, prefix, domain):
    total = transfer(n, e, (), domain)
    if not prefix:
        return total
    patterns = frozenset((prefix, tuple(-digit for digit in prefix)))
    return total - transfer(n, e, patterns, domain)

def moments(n, p, omega, g, e, prefix, cap, marker=marked):
    """Compute signed jump moments from the physical digits via a truncated exponential series."""
    h = 2 * n
    degrees = [1 + (h * j - 1) % (p - 1) for j in range(1, 2 * cap + 1)]
    degree = max(degrees)
    fac = [factorial(j) % p for j in range(degree + 1)]
    inv = [pow(a, -1, p) for a in fac]

    @lru_cache(None)
    def weight(i, a):
        z = a * pow(omega, i, p) % p
        return nmod_poly([pow(z, j, p) * v % p for j, v in enumerate(inv)], p)
    domain = (nmod_poly([], p), nmod_poly([1], p), lambda a, b: (a * b).truncate(degree + 1), weight)
    series = marker(n, e, prefix, domain)
    return [(1 - pow(g, -h * j, p)) * fac[k] * int(series[k]) * pow(h, -1, p) % p for j, k in enumerate(degrees, 1)]

def proposals(p, seq, cap):
    """Fit each affordable moment rank and check all available samples."""
    for rank in range(cap + 1):
        if not rank:
            if not any(seq):
                yield {}
            continue
        mat = nmod_mat([[seq[i + j] for j in range(rank)] for i in range(rank)], p)
        if not mat.det():
            continue
        v = mat.solve(nmod_mat([[-seq[rank + i] % p] for i in range(rank)], p))
        poly = nmod_poly([int(v[j, 0]) for j in range(rank)] + [1], p)
        roots = [int(y) for y, m in poly.roots() if m == 1 and y]
        if len(roots) != rank:
            continue
        vand = nmod_mat([[pow(y, j, p) for y in roots] for j in range(1, rank + 1)], p)
        w = vand.solve(nmod_mat([[v] for v in seq[:rank]], p))
        D = {y: (int(w[i, 0]) + p // 2) % p - p // 2 for i, y in enumerate(roots)}
        if not sum(D.values()) and all((sum((a * pow(y, j, p) for y, a in D.items())) % p == q for j, q in enumerate(seq, 1))):
            yield D

def certify(n, p, omega, g, e, prefix, D, total, marker=marked):
    """Use a deterministic field-norm bound for this small prime."""
    points = {}
    for y, v in D.items():
        root = nthroot_mod(y, 2 * n, p)
        if root is None:
            return False
        for j in range(2 * n):
            points[int(root) * pow(omega, j, p) % p] = v
    bound = max(2, 2 * total + sum((abs(v) for v in points.values())))
    ctx.prec = 48 + (p + 1) * bound.bit_length()

    @lru_cache(None)
    def phase(j):
        return (acb(2 * j) / p).exp_pi_i()

    def spectral(k):
        domain = (acb(0), acb(1), lambda a, b: a * b, lambda i, a: phase(k * pow(omega, i, p) * a % p))
        return marker(n, e, prefix, domain)
    residual = spectral(1) - spectral(pow(g, -1, p)) - sum((v * phase(s) for s, v in points.items()), acb(0))
    return bool((abs(residual) * bound ** (p - 2)).upper() < 1)

def capped_count(n, p, omega, g, e, prefix, zero_cap, records, caps, marker=marked):
    """Return a certified count or None when the specified work budget is exhausted."""
    domain = (0, 1, lambda a, b: a * b, lambda i, a: 1)
    total = marker(n, e, prefix, domain)
    if not total:
        return 0
    for cap in caps:
        seq = moments(n, p, omega, g, e, prefix, cap, marker)
        for D in proposals(p, seq, cap):
            if not certify(n, p, omega, g, e, prefix, D, total, marker):
                continue
            W = 1
            for y, v in D.items():
                W = W * pow(y, v, p) % p
            shift = int(discrete_log(p, W, pow(g, 2 * n, p), order=(p - 1) // (2 * n)))
            c = (total - 2 * n * shift) % (p - 1)
            assert c <= zero_cap < p - 1
            records.append((e, prefix, len(D), c))
            return c
    return None


def count(n, p, omega, g, e, prefix, zero_cap, records):
    value = capped_count(n, p, omega, g, e, prefix, zero_cap, records, (1, 2, 4, 8))
    if value is None:
        raise ArithmeticError('no certificate within work cap')
    return value

def run():
    """Run the blind selector before enumerating the reference shell."""
    n, p, g, omega = (16, 257, 3, 136)
    assert pow(g, 128, p) != 1 and pow(omega, 16, p) == p - 1
    records = []
    # Each signed pair has at most one completion to an energy-three zero.
    upper = 2 * n * (2 * n - 2) // 6
    first = next((e for e in range(1, 4) if count(n, p, omega, g, e, (), upper, records)))
    prefix = ()
    while sum((a * a for a in prefix)) < first:
        assert len(prefix) < n
        for a in (1, -1, 0):
            if sum((v * v for v in prefix)) + a * a > first:
                continue
            trial = prefix + (a,)
            if count(n, p, omega, g, first, trial, upper, records):
                prefix = trial
                break
        else:
            raise ArithmeticError('no surviving extension')
    word = prefix + (0,) * (n - len(prefix))
    assert sum((v * pow(omega, i, p) for i, v in enumerate(word))) % p == 0 and sum((v * v for v in word)) == first
    terminal = gaussian_target(p, omega, word)
    gauge, label = terminal
    assert price(n // 2, gauge, label)[0] == first
    # This exhaustive reference is computed only after the word and label were verified.
    shell = []
    occupied = set()
    for ix in combinations(range(n), 3):
        for signs in product((-1, 1), repeat=3):
            residue = sum((v * pow(omega, i, p) for i, v in zip(ix, signs))) % p
            occupied.add(residue)
            if residue:
                continue
            f = [0] * n
            for i, v in zip(ix, signs):
                f[i] = v
            shell.append(tuple(f))
    assert len(occupied) == p
    for e, pattern, size, c in records:
        if e < 3:
            assert c == 0
            continue
        ref = 0
        for f in shell:
            ext = f + tuple((-v for v in f)) + f
            ref += any((ext[i:i + len(pattern)] == pattern for i in range(2 * n)))
        assert ref == c
    print(dict(n=n, p=p, omega=omega, first=first, minima=len(shell), prices=len(records), max_jump_orbits=max((r[2] for r in records)), word=word, terminal=terminal))
    for e, w, j, c in records:
        print(e, w, j, c)
if __name__ == '__main__':
    run()
