"""Check the full collection of conjugate ideals and the transported original words."""

import json
from pathlib import Path


def multiply(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return [x % p for x in out]


def remainder(poly, monic, p):
    out = list(poly)
    degree = len(monic) - 1
    low_terms = [(i, x) for i, x in enumerate(monic[:-1]) if x]
    for j in range(len(out) - 1, degree - 1, -1):
        if out[j]:
            for i, x in low_terms:
                at = j - degree + i
                out[at] = (out[at] - out[j] * x) % p
    return (out + [0] * degree)[:degree]


def power_of_y(exp, f, p):
    value = [1]
    base = [0, 1]
    while exp:
        if exp & 1:
            value = remainder(multiply(value, base, p), f, p)
        base = remainder(multiply(base, base, p), f, p)
        exp //= 2
    return value


def conjugate_factor(e, f, p):
    root = power_of_y(e, f, p)
    if len(f) == 2:
        return ((-root[0]) % p, 1)
    frobenius = power_of_y(e * p, f, p)
    norm = remainder(multiply(root, frobenius, p), f, p)
    assert norm[1] == 0 and (root[1] + frobenius[1]) % p == 0
    return (norm[0], -(root[0] + frobenius[0]) % p, 1)


def verify_record(record, n):
    p, d = record["p"], record["reduced_rank"]
    stride = n // d
    assert record["status"] == "certified"
    factors = set()
    product = [1]
    for e in range(1, 2 * d, 2):
        factor = conjugate_factor(e, record["reduced_factor"], p)
        if factor in factors:
            continue
        factors.add(factor)
        product = multiply(product, factor, p)
        degree = stride * (len(factor) - 1)
        # All roots of X^n+1 have exact order 2n, and Frobenius has this order.
        assert pow(p, degree, 2*n) == 1
        assert degree == 1 or pow(p, degree // 2, 2*n) != 1
        original_factor = [0] * (degree + 1)
        original_factor[::stride] = factor
        exponent = pow(e, -1, 2*n)
        word = [0] * n
        for j, coefficient in record["original_word"]:
            i = (exponent * j) % (2*n)
            word[i % n] += coefficient if i < n else -coefficient
        assert sum(x*x for x in word) == record["squared_minimum"] > 0
        assert not any(remainder(word, original_factor, p))
    assert product == [1] + [0]*(d-1) + [1]
    assert len(factors) == record["prime_ideals"]
    return len(factors)


if __name__ == "__main__":
    census = json.loads(Path(__file__).with_name("prime-census.json").read_text())
    n = census["rank"]
    primes = [p for p in range(1024, 2049) if all(p % i for i in range(2, p))]
    assert [r["p"] for r in census["records"]] == primes
    total = sum(verify_record(record, n) for record in census["records"])
    print(f"{len(primes)} rational primes, {total} original ideal factors and words verified")
