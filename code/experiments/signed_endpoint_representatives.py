"""Two-layer monomial representatives for signed foreign endpoint queries.

Run: python3 experiments/signed_endpoint_representatives.py
Standard library only. States are (integer energy, integer score), never a
syndrome. Original prefix monomial vectors, not reduced vectors, are retained.
The independent reference enumerates only the tiny physical balls below.
This implements endpoint queries, not the endpoint-exchange or SVP theorem.
"""

from collections import Counter
from itertools import combinations_with_replacement
import json
from math import comb, gcd, isqrt, prod
from time import perf_counter


def clean(poly, p):
    combined = Counter()
    for monomial, coefficient in poly.items():
        combined[tuple(sorted(monomial))] += coefficient
    return {m: c % p for m, c in combined.items() if c % p}


def evaluate(poly, word, p):
    return sum(c*prod(word[i] for i in monomial)
               for monomial, c in poly.items()) % p


def multiply(a, b, p):
    out = Counter()
    for ma, ca in a.items():
        for mb, cb in b.items():
            out[tuple(sorted(ma+mb))] += ca*cb
    return clean(out, p)


def monomials(variables, degree):
    return tuple(m for d in range(degree+1)
                 for m in combinations_with_replacement(range(variables), d))


def insert(basis, original, p, work):
    row = list(original)
    while any(row):
        pivot = next(i for i, value in enumerate(row) if value)
        if pivot not in basis:
            inverse = pow(row[pivot], -1, p)
            basis[pivot] = tuple(value*inverse % p for value in row)
            return True
        coefficient = row[pivot]
        row = [(x-coefficient*y) % p for x, y in zip(row, basis[pivot])]
        work["field_row_reductions"] += 1
    return False


def representatives(candidates, p, layers, work):
    """Priority is descending signed key, then ascending lexicographic word."""
    remaining = sorted(candidates, key=lambda record: (-record[0], record[1]))
    assert len({word for _, word, _ in remaining}) == len(remaining)
    retained = []
    for _ in range(layers):
        basis, rejected = {}, []
        for record in remaining:
            if insert(basis, record[2], p, work):
                retained.append(record)  # Keep the ORIGINAL evaluation vector.
            else:
                rejected.append(record)
        remaining = rejected
    return retained


def endpoints(p, evaluation_row, objective_row, bound, score_row, target_score,
              mark, sign=1, center=0, exact_energy=False, layers=2):
    """Return the first two distinct words with M(x)e(x) != 0 over Fp.

    The input p is prime. No primality search is part of this transfer.
    For a fixed suffix, eligibility is a polynomial of prefix degree <=k+1.
    A discarded prefix is spanned by earlier prefixes in each of two disjoint
    bases. If its functional is nonzero, two distinct earlier records survive.
    Appending that suffix preserves signed-key order and lexicographic ties.
    Thus neither of the top two eligible complete words can be lost.
    """
    n = len(evaluation_row)
    if (p < 2 or bound < 0 or sign not in (-1, 1) or layers not in (1, 2)
            or len(objective_row) != n or len(score_row) != n):
        raise ValueError("invalid endpoint parameters")
    mark = clean(mark, p)
    if any(i < 0 or i >= n for m in mark for i in m):
        raise ValueError("invalid mark variable")
    degree = max(map(len, mark), default=0)
    embedding_degree = degree+1
    eligible_poly = multiply(mark, {(i,): a % p for i, a in enumerate(evaluation_row)}, p)
    work = Counter()
    table = {(0, 0): [(0, (), (1,))]}
    for i in range(n):
        after = {}
        mons = monomials(i+1, embedding_degree)
        assert len(mons) == comb(i+1+embedding_degree, embedding_degree)
        for (spent, score), records in table.items():
            for digit in range(-isqrt(bound-spent), isqrt(bound-spent)+1):
                state = spent+digit*digit, score+score_row[i]*digit
                target = after.setdefault(state, [])
                for key, prefix, _ in records:
                    word = prefix+(digit,)
                    vector = tuple(prod(word[j] for j in m) % p for m in mons)
                    target.append((key+sign*objective_row[i]*digit, word, vector))
                    work["extended_records"] += 1
        table = {state: representatives(records, p, layers, work)
                 for state, records in after.items()}
        assert all(len(records) <= layers*len(mons) for records in table.values())
        work["peak_states"] = max(work["peak_states"], len(table))
        work["peak_representatives"] = max(
            work["peak_representatives"], sum(map(len, table.values())))
        work["largest_vector"] = max(work["largest_vector"], len(mons))
    candidates = []
    full_monomials = monomials(n, embedding_degree)
    linear_functional = tuple(eligible_poly.get(m, 0) for m in full_monomials)
    for (energy, score), records in table.items():
        if score != target_score or (exact_energy and energy != bound):
            continue
        for key, word, vector in records:
            value = sum(a*b for a, b in zip(vector, linear_functional)) % p
            assert value == evaluate(mark, word, p)*sum(
                a*x for a, x in zip(evaluation_row, word)) % p
            if value:
                candidates.append((key-sign*center, word))
    result = sorted(candidates, key=lambda record: (-record[0], record[1]))[:2]
    assert len({word for _, word in result}) == len(result)
    work["syndrome_states"] = 0
    return result, dict(work)


def ball_words(n, remaining, exact=False):
    if not n:
        if not exact or remaining == 0:
            yield ()
        return
    for digit in range(-isqrt(remaining), isqrt(remaining)+1):
        for tail in ball_words(n-1, remaining-digit*digit, exact):
            yield (digit,)+tail


def reference(p, evaluation_row, objective_row, bound, score_row, target_score,
              mark, sign=1, center=0, exact_energy=False):
    """Independent physical-ball enumeration; no representative construction."""
    words = []
    for word in ball_words(len(evaluation_row), bound, exact_energy):
        if (sum(a*x for a, x in zip(score_row, word)) == target_score
                and evaluate(mark, word, p)
                and sum(a*x for a, x in zip(evaluation_row, word)) % p):
            key = sign*(sum(a*x for a, x in zip(objective_row, word))-center)
            words.append((key, word))
    return sorted(words, key=lambda record: (-record[0], record[1]))[:2]


def check(name, p, evaluation_row, objective_row, bound, score_row, score, mark,
          sign=1, center=0, exact_energy=False):
    args = (p, evaluation_row, objective_row, bound, score_row, score, mark,
            sign, center, exact_energy)
    result, work = endpoints(*args)
    expected = reference(*args)
    assert result == expected, (name, result, expected)
    assert work["syndrome_states"] == 0
    return {"case": name, "prime_bits": p.bit_length(),
            "mark_degree": max(map(len, clean(mark, p)), default=0),
            "top_two": [{"key": key, "word": word} for key, word in result],
            "tied_endpoint": len(result) == 2 and result[0][0] == result[1][0],
            "objective_bits": max((abs(x).bit_length() for x in objective_row), default=0),
            "returned_key_bits": max((abs(key).bit_length() for key, _ in result), default=0),
            "work": work}


def goldilocks_certificate():
    """Full factor/order certificate; no primality search or residue scan."""
    p = 2**64-2**32+1
    factors = ((2, 32), (3, 1), (5, 1), (17, 1), (257, 1), (65537, 1))
    assert prod(q**a for q, a in factors) == p-1
    assert all(all(q % d for d in range(2, isqrt(q)+1)) for q, _ in factors)
    assert pow(7, p-1, p) == 1
    assert all(gcd(pow(7, (p-1)//q, p)-1, p) == 1 for q, _ in factors)
    return p  # Lucas's full-factor primality criterion.


def main():
    start, reports = perf_counter(), []
    marks = (("constant", {(): 1}), ("linear", {(0,): 1, (1,): 2}),
             ("quadratic", {(): 1, (0, 1): 1, (2, 2): -1}))
    row = (1, 2, 4, 8)
    for label, mark in marks:
        for sign in (1, -1):
            reports.append(check(f"native17_{label}_{sign}", 17, row, row, 5,
                                 (1, 2, 1, 5), -3, mark, sign))
    reports.append(check("all_keys_tied", 17, row, row, 5, row, 1, {(): 1}))
    reports.append(check("zero_mark", 17, row, row, 5, row, 1, {}))
    reports.append(check("reordered_terms_cancel", 17, row, row, 5, row, 1,
                         {(0, 1): 1, (1, 0): -1}))
    reports.append(check("empty_score", 17, row, row, 5, row, 100, {(): 1}))
    # Distinct integer words coincide at every monomial over F2. One basis
    # loses the second witness; two disjoint bases retain it.
    collapse = (2, (1, 1, 1), (1, 2, 4), 5, (1, 0, 0), 1, {(): 1}, 1, 0, True)
    reports.append(check("two_layers_required", *collapse))
    one_layer, _ = endpoints(*collapse, layers=1)
    assert len(one_layer) == 1 and len(reference(*collapse)) == 2
    reports.append(check("nonzero_polynomial_zero_function", 2, (1, 1, 1),
                         (1, 2, 4), 5, (1, 0, 0), 1, {(0, 0): 1, (0,): -1}))

    # The signed integer keys can be hundreds of bits while the state space
    # and row-space dimensions are unchanged. The rows still reduce to e.
    for n, p, omega, bound, weights, score in (
            (4, 73, 10, 9, (1, 2, 3, 4), -3),
            (4, goldilocks_certificate(), None, 5, (1, -2, 1, 0), 1)):
        omega = pow(7, (p-1)//(2*n), p) if omega is None else omega
        assert pow(omega, n, p) == p-1
        evaluation = tuple(pow(omega, i, p) for i in range(n))
        objective = tuple(a+p*((-1)**i)*2**(200+i) for i, a in enumerate(evaluation))
        center = p*2**270
        assert all((a-b) % p == 0 for a, b in zip(objective, evaluation))
        for label, mark in marks:
            for sign in (1, -1):
                reports.append(check(f"large_key_p{p}_{label}_{sign}", p, evaluation,
                                     objective, bound, weights, score, mark, sign, center))
    assert any(row["tied_endpoint"] for row in reports)
    assert {row["mark_degree"] for row in reports} == {0, 1, 2}
    assert any(row["prime_bits"] == 64 and row["top_two"] for row in reports)
    print(json.dumps({"status": "PASS", "queries": len(reports),
                      "seconds": round(perf_counter()-start, 3),
                      "two_layers_required_verified": True,
                      "no_syndrome_table": True, "results": reports}, indent=2))


if __name__ == "__main__":
    main()
