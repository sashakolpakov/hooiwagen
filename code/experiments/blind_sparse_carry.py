"""Recover a hidden step and all possible sparse numerator sites from Euler jets.

Polynomial and matrix arithmetic use python-flint. At each evaluation the
algorithm returns candidate supports. The replay certifies the fits and the
complete site lists separately over F_p(X^p); no large residue table is built.
"""

from itertools import combinations
from math import comb

from blind_carry_coordinates import det, digit_jets, explicit_words
from flint import fmpz_mod_poly_ctx


def shifted(F, r, j, a):
    return sum(comb(r, k) * F[k] * (j * a) ** (r - k) for k in range(r + 1))


def blind_steps(p, d, s, samples):
    """Use a polynomial determinant. Return None if all sample determinants vanish."""
    ctx = fmpz_mod_poly_ctx(p)
    A = ctx.gen()
    size = (d + 1) * (s + 1)
    common = ctx(0)
    degrees = []
    for _, F in samples:
        jets = [[shifted(F, t, j, A) for t in range(size + s)] for j in range(d + 1)]
        mat = [
            [jets[j][r + i] for j in range(d + 1) for i in range(s + 1)]
            for r in range(size)
        ]
        obstruction = det(mat, ctx)
        degrees.append(obstruction.degree())
        common = common.gcd(obstruction)
    if not common:
        return None, degrees
    return sorted(int(a) for a, _ in common.roots() if a), degrees


def nullspace(rows, cols, p):
    mat = [v.copy() for v in rows]
    pivots = []
    for j in range(cols):
        i = len(pivots)
        at = next((h for h in range(i, len(mat)) if mat[h][j] % p), None)
        if at is None:
            continue
        mat[i], mat[at] = mat[at], mat[i]
        inv = pow(mat[i][j], -1, p)
        mat[i] = [x * inv % p for x in mat[i]]
        for h, row in enumerate(mat):
            if h != i and row[j]:
                c = row[j]
                mat[h] = [(x - c * y) % p for x, y in zip(row, mat[i])]
        pivots.append(j)
    out = []
    for j in range(cols):
        if j in pivots:
            continue
        v = [0] * cols
        v[j] = 1
        for i, k in enumerate(pivots):
            v[k] = -mat[i][j] % p
        out.append(v)
    return out


def polynomial_pivots(mat):
    """Find independent original rows and pivot columns over F_p(T)."""
    if not mat:
        return [], []
    work = [row.copy() for row in mat]
    order = list(range(len(mat)))
    pivots = []
    for j in range(len(mat[0])):
        k = len(pivots)
        i = next((h for h in range(k, len(mat)) if work[h][j]), None)
        if i is None:
            continue
        work[k], work[i] = work[i], work[k]
        order[k], order[i] = order[i], order[k]
        pivots.append(j)
        for h in range(k + 1, len(mat)):
            a, b = work[h][j], work[k][j]
            if a:
                g = a.gcd(b)
                work[h] = [
                    (b // g) * x - (a // g) * y for x, y in zip(work[h], work[k])
                ]
    return order[: len(pivots)], pivots


def head_pivot(p, x, F, a, d, s):
    size = (d + 1) * (s + 1)
    ctx = fmpz_mod_poly_ctx(p)
    blocks = [
        [pow(x, j * a, p) * shifted(F, t, j, a) % p for t in range(size + s)]
        for j in range(d + 1)
    ]
    W = [
        [blocks[j][r + i] for j in range(d + 1) for i in range(s + 1)]
        for r in range(size)
    ]
    relations = nullspace(W, size, p)
    M = [
        [ctx(row[j * (s + 1) : (j + 1) * (s + 1)]) for j in range(d + 1)]
        for row in relations
    ]
    rows, pivots = polynomial_pivots(M)
    delta = det([[M[i][j] for j in pivots] for i in rows], ctx) if pivots else ctx(1)
    assert delta and delta.degree() <= s * (d + 1)
    return (size - len(relations), len(pivots)), delta


def acquire(p, d, s, jet, points):
    if not (0 <= s < p and 1 <= d < p):
        raise ValueError("require 0<=s<p and 0<d<p")
    samples = [(x, jet(x, (d + 1) * (s + 1) + s - 1)) for x in points]
    steps, degrees = blind_steps(p, d, s, samples)
    if steps is None:
        return None, degrees
    out = {}
    for a in steps:
        pivots = [head_pivot(p, x, F, a, d, s) for x, F in samples]
        # A generic evaluation maximizes first the Wronskian rank and then the
        # relation polynomial-matrix rank. The replays check the resulting
        # supports independently; finite points alone need a sampling bound.
        best = max(ranks for ranks, _ in pivots)
        delta = fmpz_mod_poly_ctx(p)(0)
        for ranks, row in pivots:
            if ranks == best:
                delta = delta.gcd(row)
        heads = {int(r) for r, _ in delta.roots()}
        out[a] = (heads, best)
    return out, degrees


def rank_rows(p, numer, denom, a, d, heads):
    """Exact sparse cross product in the basis X^r over F_p(z), z=X^p.

    Checks kernel existence over F_p(z) and identifies the numerator sites
    that can occur in an exact refit. Exponents have small carries here.
    """
    ctx = fmpz_mod_poly_ctx(p)
    cols = [(j * a, numer) for j in range(d + 1)] + [(v, denom) for v in heads]
    min_carry = min((h + t) // p for h, poly in cols for t in poly)
    read = {}
    for j, (h, poly) in enumerate(cols):
        for t, c in poly.items():
            q, r = divmod(h + t, p)
            row = read.setdefault(r, [ctx(0) for _ in cols])
            row[j] += (c % p) * ctx.gen() ** (q - min_carry)
    mat = list(read.values())
    _, pivot_cols = polynomial_pivots(mat)
    # Adding an individual column to all the others leaves their rank fixed
    # exactly when some coefficient of that column can be nonzero in a relation.
    rank = len(pivot_cols)
    if rank == len(cols):
        return False, set()
    active = set()
    for j, v in enumerate(heads, start=d + 1):
        drop = [r[:j] + r[j + 1 :] for r in mat]
        if len(polynomial_pivots(drop)[1]) == rank:
            active.add(v)
    return True, active


def all_small_heads(p, numer, denom, a, d, s):
    """Independent finite support cover for the two structured global audits.

    Cross multiply D_a*numer = denom*N. For a constant published denominator
    the right heads are among the left positions. For a binomial denominator
    with step t, each component of overlapping head pairs {v,v+t} has at
    most s heads and touches the left support: otherwise its nonzero partial
    numerator times denom would vanish in the field. Thus every unknown head
    is at most s steps from an occupied left position. Check all these small
    subsets using exact polynomial rank, independently of the computed pivot.
    """
    powers = sorted(denom)
    if not powers or powers[0] != 0 or len(powers) > 2:
        raise ValueError(
            "the independent fixture audit expects constant or binomial denominator"
        )
    t = powers[-1]
    possible = sorted(
        {
            (r + j * a + k * t) % p
            for r in numer
            for j in range(d + 1)
            for k in range(-s, s + 1)
        }
    )
    occupied = set()
    for k in range(1, s + 1):
        for heads in combinations(possible, k):
            fits, used = rank_rows(p, numer, denom, a, d, heads)
            if fits:
                occupied.update(used)
    return occupied


def controls():
    # For every gauge and every candidate numerator set of size <=s, compare
    # true global feasibility to the blind output. Larger bounded refits may
    # deliberately survive; they are evaluated, then exact-small-s is checked.
    checks = 0
    for p, weights, s in [(11, (1, 3), 2), (17, (1, 3), 2), (17, (1, 2, 4), 1)]:
        sites = [[(-w, 1), (0, 0), (w, 1)] for w in weights]
        terms = explicit_words(sites, 1)

        def jet(x, r, p=p, sites=sites):
            return digit_jets(p, x, r, sites, 1)

        out, _ = acquire(p, 1, s, jet, list(range(1, p)))
        assert out is not None
        for a in range(1, p):
            captured = out.get(a, (set(), None))[0]
            for count in range(1, s + 1):
                for heads in combinations(range(p), count):
                    fits, used = rank_rows(p, terms, {0: 1}, a, 1, heads)
                    if fits and used:
                        assert a in out and used <= captured
                    checks += 1
    print("small exact global gauge/site checks", checks)


def native():
    n, p, omega = 16, (3**16 + 1) // 2, 3
    d, s = 1, 2
    t = pow(omega, 6, p)
    sites = [[(-w, 1), (0, 0), (w, 1)] for w in (t, 3 * t)]

    def jet(x, r):
        return digit_jets(p, x, r, sites, 1)

    out, degrees = acquire(p, d, s, jet, [2, 5, 7, 11])
    terms = explicit_words(sites, 1)
    found = {}
    for a, (heads, _) in out.items():
        fits, used = rank_rows(p, terms, {0: 1}, a, d, sorted(heads))
        expected = all_small_heads(p, terms, {0: 1}, a, d, s)
        assert expected <= heads
        if fits:
            found[a] = sorted(used)
    assert found == {
        2 * t: sorted([(-3 * t) % p, 5 * t % p]),
        p - 2 * t: sorted([(-5 * t) % p, 3 * t % p]),
    }
    print(
        "native n,p,root",
        n,
        p,
        omega,
        "original sites",
        t,
        3 * t,
        "grade 1",
        "determinant degrees",
        degrees,
        "candidates",
        len(out),
        "refits",
        found,
    )


def compound():
    p, d, s = 2**61 - 1, 1, 2
    a = 2**43 + 987
    u, v = 2**53 + 765, 2**57 + 1241
    # A 61-bit physical register excludes its all-one word, hence its values
    # are 0..p-1. One additional two-choice register adds u or v to the score.
    digits = [[(0, 0), (a * (1 << i), 0)] for i in range(61)]

    def jet(x, r):
        words = digit_jets(p, x, r, [*digits, [(u, 0), (v, 0)]], 0)
        weights = [a * p + u, a * p + v]
        for h in weights:
            start = pow(x, h, p)
            for i in range(r + 1):
                words[i] = (words[i] - start * pow(h, i, p)) % p
        return words

    out, degrees = acquire(p, d, s, jet, [2, 3, 5, 7, 11])
    # On this input F=(1-z^a)(X^u+X^v)/(1-X^a). Remove the nonzero
    # constant-field scalar for independent *global* refitting at every candidate.
    found = {}
    for b, (heads, _) in out.items():
        fits, used = rank_rows(p, {u: 1, v: 1}, {0: 1, a: -1}, b, d, sorted(heads))
        expected = all_small_heads(p, {u: 1, v: 1}, {0: 1, a: -1}, b, d, s)
        assert expected <= heads
        if fits:
            found[b] = sorted(used)
    assert (v - u) % p not in {j * a % p for j in range(-10, 11)}
    assert found == {a: [u, v], p - a: sorted([(u - a) % p, (v - a) % p])}
    print(
        "planted 61-bit transfer, physical words",
        2 * p,
        "determinant degrees",
        degrees,
        "candidate scale count",
        len(out),
        "refitted scales/heads",
        found,
    )


if __name__ == "__main__":
    controls()
    native()
    compound()
