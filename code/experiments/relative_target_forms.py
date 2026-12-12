"""Target-conditioned binary forms over the actual half field of a native input."""

from ast import literal_eval
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt
from re import sub
from subprocess import run

from flint import fmpz_mat


def multiply(a, b):
    m = len(a)
    z = [0] * m
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            t = i + j
            z[t % m] += (1 if t < m else -1) * v * w
    return tuple(z)


@cache
def powers(a, d):
    values = [(1,) + (0,) * (len(a) - 1)]
    for _ in range(d):
        values.append(multiply(values[-1], a))
    return tuple(values)


def pivot_indices(rows):
    if not rows:
        return ()
    reduced, _, rank = fmpz_mat(rows).transpose().rref()
    indices = []
    j = 0
    for i in range(rank):
        while reduced[i, j] == 0:
            j += 1
        indices.append(j)
        j += 1
    return tuple(indices)


def representatives(options, d):
    options = sorted(set(options))
    rows = []
    for s, a in options:
        vals = [v for group in powers(a, d) for v in group]
        rows.append(vals + [s * v for v in vals])
    return [options[i] for i in pivot_indices(rows)]


@dataclass
class Cell:
    records: list
    low: int
    high: int


def build(weights, cap, modulus, degree):
    m = len(weights)
    states = {(0, 0): Cell([(0, (0,)*m)], 0, 0)}
    for i, h in enumerate(weights):
        acc = {}
        for (energy, residue), cell in states.items():
            lim = isqrt(cap - energy)
            for v in range(-lim, lim + 1):
                key = (energy + v*v, (residue + v*h) % modulus)
                offset = v*h
                lo, hi = cell.low + offset, cell.high + offset
                if key not in acc:
                    acc[key] = Cell([], lo, hi)
                out = acc[key]
                out.low = min(out.low, lo)
                out.high = max(out.high, hi)
                out.records.extend((s + offset, a[:i] + (a[i] + v,) + a[i+1:])
                                   for s, a in cell.records)
        states = {key: Cell(representatives(c.records, degree), c.low, c.high)
                  for key, c in acc.items()}
    return states


def form_at(left, right, target, degree):
    """Return one nonzero homogeneous F-form, or None if the span is full."""
    residual, payload = [], []
    m = len(left.records[0][1])
    for (y, a), (z, b) in product(left.records, right.records):
        ap, bp = powers(a, degree), powers(b, degree)
        terms = [multiply(ap[j], bp[h-j]) for h in range(degree + 1) for j in range(h+1)]
        residual.append([(y+z-target)*v for term in terms for v in term])
        payload.append([v for term in terms[-degree-1:] for v in term])
    kernel, k = fmpz_mat(residual).transpose().nullspace()
    field_eq = []
    if k:
        combo = kernel.transpose().tolist()[:k]
        out = (fmpz_mat(combo) * fmpz_mat(payload)).tolist()
        # Expand sum c_j p_j=0 into m rational equations in the unknown
        # field coefficients c_j. Negacyclic wrap contributes the sign.
        for row in out:
            equation = [[] for _ in range(m)]
            for j in range(degree+1):
                field_value = row[m*j:m*(j+1)]
                for shift in range(m):
                    for i in range(m):
                        sign = 1 if i >= shift else -1
                        equation[i].append(sign*field_value[(i-shift) % m])
            field_eq.extend(equation)
    width = m*(degree+1)
    if not field_eq:
        v = [1] + [0]*(width-1)
    else:
        null, size = fmpz_mat(field_eq).nullspace()
        if not size:
            return None
        v = [int(null[i, 0]) for i in range(width)]
        factor = gcd(*v)
        v = [z // factor for z in v]
    return tuple(tuple(v[m*j:m*(j+1)]) for j in range(degree+1))


@cache
def rooted_directions(coefficients):
    """Recover all slopes a/b in F; None denotes the projective point b=0."""
    m = len(coefficients[0])
    if not any(any(c) for c in coefficients[1:]):
        assert any(coefficients[0])
        return (None,)
    polys = ",".join("Mod(Polrev(" + str(list(c)) + ",y),y^" + str(m) + "+1)"
                     for c in coefficients)
    script = (f"nf=nfinit(y^{m}+1); coeff=[{polys}];"
              "roots=nfroots(nf,Polrev(coeff,x));"
              f"print(vector(#roots,j,vector({m},i,polcoef(lift(roots[j]),i-1))));quit\n")
    result = run(["gp", "-q"], input=script, text=True, capture_output=True, check=True)
    literal = sub(r'(-?\d+/\d+)', r'"\1"', result.stdout.strip())
    if not literal:
        raise RuntimeError(result.stderr)
    finite = [tuple(Fraction(v) for v in row) for row in literal_eval(literal)]
    return tuple(finite + ([None] if not any(coefficients[-1]) else []))


def evaluate_form(coefficients, a, b):
    d, m = len(coefficients) - 1, len(a)
    terms = [multiply(c, multiply(powers(a, d)[j], powers(b, d)[d-j]))
             for j, c in enumerate(coefficients)]
    return tuple(sum(term[i] for term in terms) for i in range(m))


def matching_line(a, b, roots):
    return any((not any(b) if root is None else multiply(root, b) == a) for root in roots)


@cache
def half_shell(dimension, grade):
    """Only the four-dimensional line solver in the finite replay uses this."""
    from joint_raw_target import brute_words
    return tuple(x for x in brute_words(dimension, grade) if sum(v*v for v in x) == grade)


def line_words(roots, grades, target, weights, period, residue):
    m = len(weights) // 2
    e, f = grades
    answer = set()
    for slope in roots:
        if slope is None:
            if f:
                continue
            pairs = ((a, (0,)*m) for a in half_shell(m, e))
        else:
            pairs = ((multiply(slope, b), b) for b in half_shell(m, f))
        for a, b in pairs:
            if any(v.denominator != 1 for v in a) or sum(v*v for v in a) != e:
                continue
            a = tuple(map(int, a))
            y = sum(i*j for i, j in zip(a, weights[::2]))
            z = sum(i*j for i, j in zip(b, weights[1::2]))
            if y % period == residue and y + z == target:
                answer.add(tuple(v for pair in zip(a, b) for v in pair))
    return answer


def replay():
    from joint_raw_target import brute_words

    n, p, omega, period, cap = 8, 17, 3, 3, 3
    weights = [(pow(omega, i, p) + p//2) % p - p//2 for i in range(n)]
    left, right = (build(weights[i::2], cap, period, 2) for i in (0, 1))
    found, unresolved = set(), Counter()
    nonlinear = None
    for grade in range(1, cap + 1):
        for e in range(grade + 1):
            f = grade - e
            for residue in range(period):
                lcell = left.get((e, residue))
                if lcell is None:
                    continue
                for right_residue in range(period):
                    rcell = right.get((f, right_residue))
                    if rcell is None:
                        continue
                    low, high = lcell.low + rcell.low, lcell.high + rcell.high
                    for carry in range(-((-low)//p), high//p + 1):
                        target = carry*p
                        if (target - residue) % period != right_residue:
                            continue
                        linear = form_at(lcell, rcell, target, 1)
                        eq = linear if linear is not None else form_at(lcell, rcell, target, 2)
                        if eq is None:
                            unresolved[grade] += 1
                            continue
                        roots = rooted_directions(eq)
                        accepted = line_words(roots, (e, f), target, weights, period, residue)
                        assert all(not any(evaluate_form(eq, x[::2], x[1::2])) for x in accepted)
                        found.update(accepted)
                        if (e, f, residue, target) == (2, 1, 1, 0):
                            assert linear is None and len(roots) == 2
                            assert len(accepted) == 2 and all(
                                any(matching_line(x[::2], x[1::2], (slope,)) for x in accepted)
                                for slope in roots)
                            nonlinear = eq, roots, accepted

    full = {x for x in brute_words(n, cap) if any(x)
            and sum(v*h for v, h in zip(x, weights)) % p == 0}
    assert nonlinear is not None and found <= full
    assert not any(unresolved[g] for g in range(1, cap))
    for g in range(1, cap+1):
        if not unresolved[g]:
            assert {x for x in found if sum(v*v for v in x) == g} == {
                x for x in full if sum(v*v for v in x) == g}
    counts = Counter(sum(v*v for v in x) for x in found)
    assert min(counts) == min(sum(v*v for v in x) for x in full) == 3
    rotated = set()
    for word in nonlinear[2]:
        for _ in range(2*n):
            rotated.add(word)
            word = (-word[-1],) + word[:-1]
    assert rotated == full
    print("Recovered words per grade", dict(sorted(counts.items())))
    print("Unresolved branches per grade", dict(sorted(unresolved.items())))
    print("Independent full shell size", len(full))
    print("Two-line branch, coefficients in ascending order", nonlinear[0])
    print("Verified distinct rotations from the two-line branch", len(rotated))


if __name__ == "__main__":
    replay()
