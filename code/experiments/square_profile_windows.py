"""Exact two-pin embedding and bounded square-profile decoding.

The SAT fixture is acquired only from its clauses.  The small low-cap
fixture deliberately supplies a sign-window offset from a known native
word: it tests readout, not discovery of a winning window.

Run with Python 3 and PARI/GP's ``gp`` on PATH. Python uses only its
standard library; GP performs exact quadratic factoring over Q(zeta).
Exhaustive comparisons validate the decoder and supply no decoder inputs.
"""

import ast
import json
import shutil
import subprocess
import time
from fractions import Fraction
from itertools import product
from math import isqrt


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def split_data(n):
    p = 2 * n + 1
    while not prime(p):
        p += 2 * n
    omega = next(a for a in range(2, p) if pow(a, n, p) == p - 1)
    return p, omega, [pow(omega, 2 * j + 1, p) for j in range(n)]


def center(a, p):
    a %= p
    return a if a <= p // 2 else a - p


def inverse(values, roots, p):
    n = len(roots)
    inv_n = pow(n, -1, p)
    return [
        sum(v * pow(r, -i, p) for v, r in zip(values, roots)) * inv_n % p
        for i in range(n)
    ]


def evaluate(word, r, p):
    return sum(c * pow(r, i, p) for i, c in enumerate(word)) % p


def clause_polynomial(clauses):
    # s_i=+1 means Boolean true; each clause is a tuple (variable, literal sign).
    out = {}
    for clause in clauses:
        terms = {0: Fraction(1)}
        for var, literal_sign in clause:
            nxt = {}
            for mask, value in terms.items():
                nxt[mask] = nxt.get(mask, 0) + value / 2
                m = mask ^ (1 << var)
                nxt[m] = nxt.get(m, 0) - literal_sign * value / 2
            terms = nxt
        for mask, value in terms.items():
            out[mask] = out.get(mask, 0) + value
    return {m: c for m, c in out.items() if c}


def build_window(coefficients, minimum_degree=8):
    # Two sites per nonconstant monomial; every unused site carries the
    # constant feature.  Three free constant sites suffice to avoid zeros.
    n = 8
    nonconstant = sum(bool(mask) for mask in coefficients)
    while n < max(2 * nonconstant + 4, minimum_degree):
        n *= 2
    p, omega, roots = split_data(n)
    available = list(range(1, n))  # site 0 is the actual native zero.
    offsets = [0] * n
    features = [0] * n
    for mask, coefficient in sorted(coefficients.items()):
        if not mask:
            continue
        b = coefficient.numerator * pow(coefficient.denominator, -1, p) % p
        if not b:
            continue
        i, j = available[:2]
        del available[:2]
        u = n * b * pow((pow(roots[i], -1, p) - pow(roots[j], -1, p)) % p, -1, p) % p
        offsets[i], offsets[j] = u, -u % p
        features[i] = features[j] = mask
    assert len(available) >= 3
    c = coefficients.get(0, Fraction(0))
    b = c.numerator * pow(c.denominator, -1, p) % p
    i, j, third = available[:3]
    for t in (1, 2, 3, 4):
        for index in available[2:]:
            offsets[index] = 1
        offsets[third] = t
        a0 = (n - sum(offsets[z] for z in available[2:])) % p
        a1 = (n * b - sum(offsets[z] * pow(roots[z], -1, p) for z in available[2:])) % p
        den = (pow(roots[i], -1, p) - pow(roots[j], -1, p)) % p
        u = (a1 - a0 * pow(roots[j], -1, p)) * pow(den, -1, p) % p
        v = (a0 - u) % p
        if u and v:
            offsets[i], offsets[j] = u, v
            break
    else:
        raise AssertionError("four trial constants must suffice")
    assert all(offsets[1:])
    return n, p, omega, roots, offsets, features


def sat_audit():
    clauses = [
        ((0, 1), (1, 1), (2, 1)),
        ((0, -1), (1, 1), (2, -1)),
        ((0, 1), (1, -1), (2, -1)),
    ]
    coeffs = clause_polynomial(clauses)
    n, p, omega, roots, offsets, features = build_window(coeffs, len(clauses))
    satisfying = accepted = 0
    energies = []
    for signs in product((-1, 1), repeat=3):
        values = [a * product_sign(signs, m) % p for a, m in zip(offsets, features)]
        word = [center(x, p) for x in inverse(values, roots, p)]
        violations = sum(
            not any(signs[v] == sign for v, sign in clause) for clause in clauses
        )
        assert word[0] == 1 and word[1] % p == violations
        assert evaluate(word, omega, p) == 0
        energy = sum(c * c for c in word)
        assert energy <= n * ((p - 1) // 2) ** 2
        satisfying += violations == 0
        accepted += word[0] == 1 and word[1] == 0
        energies.append(energy)
    assert accepted == satisfying
    return {
        "n": n,
        "p": p,
        "monomials": len(coeffs),
        "assignments": 8,
        "satisfying": satisfying,
        "pin_accepted": accepted,
        "all_non_native_sites_active": True,
        "energy_range": [min(energies), max(energies)],
        "loose_cap": n * ((p - 1) // 2) ** 2,
    }


def cyclic_audit():
    coeffs = {0: Fraction(6), 1: Fraction(-5), 2: Fraction(1)}
    n, p, omega, roots, offsets, features = build_window(coeffs)
    accepted = []
    for t in range(1, p):
        vals = [a * pow(t, exponent, p) % p for a, exponent in zip(offsets, features)]
        word = [center(x, p) for x in inverse(vals, roots, p)]
        assert word[0] == 1
        assert word[1] % p == (t - 2) * (t - 3) % p
        assert evaluate(word, omega, p) == 0
        if word[1] == 0:
            accepted.append(t)
    assert accepted == [2, 3]
    return {
        "n": n,
        "p": p,
        "parameters_checked": p - 1,
        "pinned_parameters": accepted,
        "all_non_native_sites_active": True,
    }


def product_sign(signs, mask):
    result = 1
    for i, sign in enumerate(signs):
        if mask >> i & 1:
            result *= sign
    return result


def square_roots_batch(polynomials, n):
    # Exact quadratic factorization over Q[zeta], not numeric roots.
    if not polynomials:
        return []
    gp_path = shutil.which("gp")
    if gp_path is None:
        raise RuntimeError("PARI/GP's gp executable must be on PATH")
    literals = str(polynomials)
    gp = f"nf=nfinit(y^{n}+1);hs={literals};for(j=1,#hs,r=nfroots(nf,x^2-Mod(Polrev(hs[j],y),y^{n}+1));print(vector(#r,k,vector({n},i,polcoef(lift(r[k]),i-1)))));quit\n"
    result = subprocess.run(
        [gp_path, "-q", "-f"],
        input=gp,
        text=True,
        capture_output=True,
        check=True,
    )
    assert not result.stderr.strip(), result.stderr
    rows = [
        ast.literal_eval(line) for line in result.stdout.splitlines() if line.strip()
    ]
    assert len(rows) == len(polynomials)
    return rows


def square(word):
    n = len(word)
    out = [0] * n
    for i, a in enumerate(word):
        for j, b in enumerate(word):
            out[(i + j) % n] += a * b * (1 if i + j < n else -1)
    return out


def independent_rows(columns, p):
    """Choose original coordinate rows giving an invertible square minor."""
    reduced, indices = {}, []
    for j in range(len(columns[0])):
        row = [column[j] % p for column in columns]
        for pivot, old in sorted(reduced.items()):
            factor = row[pivot]
            row = [(a - factor * b) % p for a, b in zip(row, old)]
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is not None:
            inv = pow(row[pivot], -1, p)
            reduced[pivot] = [x * inv % p for x in row]
            indices.append(j)
    assert len(indices) == len(columns), "supply independent columns"
    return indices


def inverse_matrix(matrix, p):
    d = len(matrix)
    rows = [
        [x % p for x in row] + [int(i == j) for j in range(d)]
        for i, row in enumerate(matrix)
    ]
    for j in range(d):
        pivot = next(i for i in range(j, d) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        inv = pow(rows[j][j], -1, p)
        rows[j] = [x * inv % p for x in rows[j]]
        for i in range(d):
            if i != j:
                factor = rows[i][j]
                rows[i] = [(a - factor * b) % p for a, b in zip(rows[i], rows[j])]
    return [row[d:] for row in rows]


def decode_profiles(profiles, n, bound, accept):
    found = set()
    for h, roots_in_field in zip(profiles, square_roots_batch(profiles, n)):
        for word in roots_in_field:
            assert all(isinstance(c, int) for c in word)
            assert square(word) == h
            if 0 < sum(c * c for c in word) <= bound and accept(word):
                found.add(tuple(word))
    return found


def decode_square_space(columns, p, bound, accept):
    """List accepted B-short words whose squares reduce into this space.

    Columns are coefficient vectors, after inverse DFT. No source word
    or enumeration of the multiplicative parameters enters this decoder.
    """
    assert p > 2 * bound and columns
    n, rank = len(columns[0]), len(columns)
    pivots = independent_rows(columns, p)
    inv = inverse_matrix([[column[j] for column in columns] for j in pivots], p)
    profiles = []
    for values in product(range(-bound, bound + 1), repeat=rank):
        if not any(values):
            continue
        weights = [sum(a * b for a, b in zip(row, values)) % p for row in inv]
        profiles.append(
            [
                center(sum(c[j] * a for c, a in zip(columns, weights)), p)
                for j in range(n)
            ]
        )
    return decode_profiles(profiles, n, bound, accept), len(profiles)


def sign_member(word, offsets, features, roots, p, projective):
    """Exact F2 membership, including an optional unknown common scale."""
    active = [j for j, a in enumerate(offsets) if a]
    values = [evaluate(word, r, p) for r in roots]
    if any(values[j] for j, a in enumerate(offsets) if not a):
        return False
    if any(not values[j] for j in active):
        return False
    if not active:
        return not any(values)
    anchor = active[0]
    scale = values[anchor] * pow(offsets[anchor], -1, p) % p if projective else 1
    reduced = {}
    for j in active:
        ratio = values[j] * pow(offsets[j] * scale % p, -1, p) % p
        if ratio not in (1, p - 1):
            return False
        mask = features[j] ^ (features[anchor] if projective else 0)
        rhs = int(ratio != 1)
        while mask:
            pivot = mask.bit_length() - 1
            if pivot not in reduced:
                reduced[pivot] = mask, rhs
                break
            old, value = reduced[pivot]
            mask ^= old
            rhs ^= value
        if not mask and rhs:
            return False
    return True


def low_cap_audit(projective):
    n, p, omega, roots = (8, 17, 3, [pow(3, 2 * j + 1, 17) for j in range(8)])
    bound = 3
    source = [1, 0, 0, 0, 0, 1, 0, 1]
    offsets = [evaluate(source, r, p) for r in roots]
    active = [j for j, a in enumerate(offsets) if a]
    assert offsets[0] == 0
    square_profile = inverse([a * a % p for a in offsets], roots, p)
    features = [1 << j for j in range(n)]

    def accept(word):
        return (
            word[:2] == [1, 0]
            and evaluate(word, omega, p) == 0
            and sign_member(word, offsets, features, roots, p, projective)
        )

    if projective:
        decoded, factorizations = decode_square_space(
            [square_profile], p, bound, accept
        )
    else:
        h = [center(c, p) for c in square_profile]
        decoded = decode_profiles([h], n, bound, accept)
        factorizations = 1
    brute = set()
    parameters = 0
    for signs in product((-1, 1), repeat=len(active)):
        for scale in range(1, p) if projective else (1,):
            parameters += 1
            vals = [0] * n
            for j, sign in zip(active, signs):
                vals[j] = scale * sign * offsets[j] % p
            word = tuple(center(x, p) for x in inverse(vals, roots, p))
            if 0 < sum(c * c for c in word) <= bound and word[:2] == (1, 0):
                brute.add(word)
    assert decoded == brute and tuple(source) in decoded
    return {
        "projective": projective,
        "n": n,
        "p": p,
        "bound": bound,
        "sign_rank": len(active),
        "exhaustive_parameters": parameters,
        "quadratic_field_factorizations": factorizations,
        "accepted_words": sorted(decoded),
        "source_scope": "seeded window offset, not window acquisition",
    }


def rank_two_audit():
    """Check the actual rank-two decoder against an independent tiny ball."""
    n, p, omega, bound = 8, 17, 3, 3
    source = [1, 0, 0, 0, 0, 1, 0, 1]
    other = [1, 1, 0, 0, 0, 0, 0, 0]
    columns = [[x % p for x in square(word)] for word in (source, other)]

    def accept(word):
        return word[:2] == [1, 0] and evaluate(word, omega, p) == 0

    decoded, count = decode_square_space(columns, p, bound, accept)
    # The p^2 set and ambient ternary loop are independent validation only.
    residues = {
        tuple((a * x + b * y) % p for x, y in zip(*columns))
        for a, b in product(range(p), repeat=2)
    }
    brute = set()
    for word in product((-1, 0, 1), repeat=n):
        if (
            0 < sum(x * x for x in word) <= bound
            and accept(list(word))
            and tuple(x % p for x in square(word)) in residues
        ):
            brute.add(word)
    assert decoded == brute and tuple(source) in decoded
    return {
        "square_profile_rank": 2,
        "quadratic_field_factorizations": count,
        "validation_ambient_words": 3**n,
        "accepted_words": sorted(decoded),
        "source_scope": "supplied square space, not its acquisition",
    }


if __name__ == "__main__":
    start = time.perf_counter()
    report = {
        "two_pin_sat": sat_audit(),
        "cyclic_sparse_polynomial": cyclic_audit(),
        "fixed_scale_low_cap": low_cap_audit(False),
        "projective_low_cap": low_cap_audit(True),
        "rank_two_low_cap": rank_two_audit(),
    }
    report["seconds"] = time.perf_counter() - start
    print(json.dumps(report, indent=2))
