"""Rotate unions of affine physical sections and intersect them over the rationals.

Run with python-flint. The native replay uses all grade and carry arms. The
separate rank-two control exercises extraction of an exceptional field line.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import gcd
from random import Random

from flint import fmpz_mat

from conductor_physical_section import physical_section, priced_words, source_tables
from joint_raw_target import brute_words


@cache
def span(rows):
    if not rows:
        return ()
    reduced, _, rank = fmpz_mat(rows).rref()
    output = []
    for row in reduced.tolist()[:rank]:
        divisor = gcd(*map(int, row))
        if next(v for v in row if v) < 0:
            divisor = -divisor
        output.append(tuple(int(v)//divisor for v in row))
    return tuple(output)


def ambient(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


@cache
def perp(space, n):
    if not space:
        return ambient(n)
    basis, rank = fmpz_mat(space).nullspace()
    return span(tuple(tuple(map(int, row)) for row in basis.transpose().tolist()[:rank]))


@cache
def meet(a, b, n):
    return perp(span(perp(a, n)+perp(b, n)), n)


def rotate_row(row, power):
    for _ in range(power % (2*len(row))):
        row = (-row[-1],) + row[:-1]
    return row


@cache
def rotate(space, power):
    return span(tuple(rotate_row(row, power) for row in space))


@cache
def pull_affine(flat, power):
    return span(tuple((row[0],)+rotate_row(row[1:], -power) for row in flat))


@cache
def directions(flat):
    return span(tuple(row[1:] for row in flat[1:]))


@cache
def lower_energy(flat):
    """Gram determinant formula for squared distance to a rational flat."""
    origin = flat[0]
    basis = list(directions(flat))

    def gram_det(rows):
        if not rows:
            return 1
        a = fmpz_mat(rows)
        return int((a * a.transpose()).det())

    return Fraction(gram_det([origin[1:], *basis]), origin[0]**2 * gram_det(basis))


def fraction_point(flat):
    if len(flat) != 1 or any(x % flat[0][0] for x in flat[0][1:]):
        return None
    return tuple(x//flat[0][0] for x in flat[0][1:])


def sources(n, p, omega, cap, periods):
    h, f, left, right = source_tables(n, p, omega, cap, periods)
    arms = defaultdict(set)
    direct = set()
    for (e, a), lc in left.items():
        for (b, c), rc in right.items():
            if not 1 <= e+b <= cap:
                continue
            lo, hi = lc.low+rc.low, lc.high+rc.high
            for t in range(lo + (-lo) % p, hi+1, p):
                if (a+c-t) % 2:
                    continue
                rows = physical_section(lc, rc, t, f)
                if rows and rows[0][0] == 1:
                    arms[e,b].add(span(rows))
                    for x in priced_words(rows, e+b, 0) or ():
                        if (sum(v*v for v in x[::2]), sum(v*v for v in x[1::2])) == (e,b):
                            direct.add(x)
    return arms, h, direct


def rotated_search(arms, h, modulus, e, b, node_cap):
    n = len(h)
    if not arms.get((e,b)):
        return set(), Counter()
    menus = [{pull_affine(a, j) for a in arms.get((b,e) if j % 2 else (e,b), ())}
             for j in range(n)]
    normal = span((h,))
    raw_line = perp(span(tuple(row for j in range(0,n,2) for row in rotate(normal,j))),n)
    assert len(raw_line) == n//2
    visited, hits, stats = set(), set(), Counter()

    def visit(a):
        if a in visited:
            return
        if len(visited) >= node_cap:
            raise RuntimeError("rotation search exceeded its declared node cap")
        visited.add(a)
        rank = len(a)-1
        stats["nodes"] += 1
        if not rank:
            x = fraction_point(a)
            if x and sum(v*v for v in x[::2]) == e and sum(v*v for v in x[1::2]) == b:
                if not sum(v*k for v,k in zip(x,h)) % modulus:
                    hits.add(x)
            return
        on_line = len(meet(raw_line, directions(a), n)) == rank
        stats["line_nodes"] += int(on_line)
        best_score, best = None, None
        for j in range(int(on_line), n, 2):
            children = set()
            for chart in menus[j]:
                x = meet(a, chart, n+1)
                if x and x[0][0] and lower_energy(x) <= e+b:
                    children.add(x)
            score = (max((len(x)-1 for x in children), default=-1),
                     len(children), sum(len(x) for x in children))
            if best_score is None or score < best_score:
                best_score, best = score, children
            if not children:
                break
        assert best_score[0] < rank
        for child in best:
            visit(child)

    visit(ambient(n+1))
    return hits, stats


def native_replay():
    n,p,omega,cap = 8,113,35,5
    arms,h,direct = sources(n,p,omega,cap,(5,7))
    found = {}
    for energy in range(1,cap+1):
        hits,work = set(),Counter()
        for e in range(energy+1):
            words, stats = rotated_search(arms,h,p,e,energy-e,4000)
            hits.update(words)
            work.update(stats)
        found[energy] = hits
        print("energy", energy, "words", len(hits), "nodes", work["nodes"],
              "nonpoint raw-line flats", work["line_nodes"])
    exact = defaultdict(set)
    for x in brute_words(n,cap):
        if any(x) and not sum(v*k for v,k in zip(x,h)) % p:
            exact[sum(v*v for v in x)].add(x)
    assert all(found[e] == exact[e] for e in found)
    assert [len(found[e]) for e in found] == [0,0,0,0,32] and not direct
    print("direct singleton hits", len(direct), "rotated witness", min(found[cap]))


def saturated_kernel(rows, n):
    if not rows:
        return ambient(n)
    h, t = fmpz_mat(rows).transpose().hnf(transform=True)
    return tuple(tuple(map(int,row)) for row,r in zip(t.tolist(),h.tolist()) if not any(r))


def log_height_bound(space, n):
    """Bit length of the squared covolume of the saturated row lattice."""
    if not space:
        return 1
    integer_basis = saturated_kernel(saturated_kernel(space,n),n)
    b = fmpz_mat(integer_basis)
    return int((b*b.transpose()).det()).bit_length()


def line_walk(seed, types, n, alpha, rng, attempts):
    m = n//2
    rotated = [rotate(u,2*j) for u in types for j in range(m)]

    def potential(s):
        return (alpha.denominator*sum(len(meet(s,v,n)) for v in rotated)
                - alpha.numerator*m*len(s))

    assert sum(len(u) for u in types) < 2*alpha*m
    initial = potential(seed)
    assert initial > 0
    ceiling = alpha.denominator*m*sum(len(u) for u in types)
    # Conservative ceilings based on the martingale and height estimates.
    step_cap = 4*n*n*ceiling//initial + 1
    bit_cap = 4*log_height_bound(seed,n)*ceiling//initial + 2
    for trial in range(1, attempts+1):
        s = seed
        for step in range(step_cap+1):
            if log_height_bound(s,n) > bit_cap:
                break
            moved = rotate(s,2)
            if moved == s:
                if potential(s)>0:
                    assert len(s)==m
                    return s, (trial,step)
                break
            if step == step_cap:
                break
            s = meet(s,moved,n) if rng.randrange(2) else span(s+moved)
    return None, None


def line_control():
    n = 16
    row = (1,2,0,1) + (0,)*(n-4)
    field_line = span(tuple(rotate_row(row,2*j) for j in range(n//2)))
    # Seven independent line directions and one outside. This seed is neither
    # contained in the requested line nor invariant under the even rotation.
    source = span(tuple(rotate_row(row,2*j) for j in range(7))+(ambient(n)[1],))
    line, work = line_walk(source, (source,), n, Fraction(11,16), Random(20261204), 100)
    assert len(source)==8 and len(meet(source,field_line,n))==7 and line==field_line
    print("rank-two walk: source dimension", len(source), "recovered line dimension",
          len(line), "attempt and steps", work)


if __name__ == "__main__":
    native_replay()
    line_control()
