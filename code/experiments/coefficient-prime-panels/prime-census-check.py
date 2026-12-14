"""Independent replay of the rank-1024 census, using FLINT and PARI/GP."""
import argparse
import hashlib
import json
import math
import subprocess
from pathlib import Path
from time import perf_counter

from flint import nmod_poly


def transform(terms, power, dimension, p):
    coefficients = [0]*dimension
    for i, value in terms:
        j = i*power % (2*dimension)
        coefficients[j % dimension] += value if j < dimension else -value
    return nmod_poly(coefficients, p)


def lee_words(d, radius):
    """Every integer address with l1 <= radius once, independently of rotations."""
    def generate(remaining, start):
        yield ()
        for magnitude in range(1, remaining+1):
            for i in range(start, d):
                for tail in generate(remaining-magnitude, i+1):
                    yield ((i, magnitude),) + tail
                    yield ((i, -magnitude),) + tail
    return generate(radius, 0)


def check_short_differences(row, factor):
    p, d, grade = row["p"], row["reduced_rank"], row["squared_minimum"]
    x = nmod_poly([0, 1], p)
    powers = [x.pow_mod(i, factor) for i in range(d)]
    residues = [(int(v[0]), int(v[1])) for v in powers]

    def syndrome(address):
        return (sum(c*residues[i][0] for i, c in address) % p,
                sum(c*residues[i][1] for i, c in address) % p)

    short, long = (grade-1)//2, grade//2
    table = {}
    for address in lee_words(d, short):
        table.setdefault(syndrome(address), []).append(address)
    count = 0
    for address in lee_words(d, long):
        for other in table.get(syndrome(address), ()):
            if address != other:
                diff = dict(address)
                for i, c in other:
                    diff[i] = diff.get(i, 0)-c
                assert sum(v*v for v in diff.values()) >= grade, (p, address, other)
                count += 1
    return count


def gp_smaller_check(rows):
    """Independent polynomial-multiple basis, without the producer's basis or LLL."""
    commands = []
    for row in rows:
        p, d, g = row["p"], row["reduced_rank"], row["squared_minimum"]
        factor = row["reduced_factor"]
        f = len(factor)-1
        a = [[0]*d for _ in range(d)]
        for j in range(f):
            a[j][j] = p
        for j in range(d-f):
            for k, c in enumerate(factor):
                a[j+k][j+f] = c
        matrix = "["+";".join(",".join(map(str, rs)) for rs in a)+"]"
        commands.append(f"A={matrix}; print([{p},qfminim(A~*A,{g-1},0,2)[1]])")
    result = subprocess.run(["gp", "-q", "-f"], input="\n".join(commands)+"\n",
                            text=True, capture_output=True, check=True)
    # GP can continue after errors. Require one exact answer for each requested prime.
    output = [json.loads(line) for line in result.stdout.splitlines()]
    assert output == [[r["p"], 0] for r in rows], (result.stderr, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    raw = args.census.read_bytes()
    census = json.loads(raw)
    n = census["rank"]
    assert n == 1024
    lo, hi = census["rational_prime_interval"]
    primes = [p for p in range(lo, hi+1) if p > 1 and all(p % i for i in range(2, math.isqrt(p)+1))]
    rows = census["records"]
    assert primes == [r["p"] for r in rows]
    dense = []
    conjugates = 0
    collisions = 0
    for row in rows:
        assert row["status"] == "certified"
        p, d, stride, g = row["p"], row["reduced_rank"], row["lane_stride"], row["squared_minimum"]
        assert n == d*stride
        factor = nmod_poly(row["reduced_factor"], p)
        x = nmod_poly([0, 1], p)
        actual = factor(x**stride)
        assert (x**n+1) % actual == 0 and actual.factor()[1] == [(actual, 1)]
        assert actual.degree() == row["residue_degree"]
        word = row["original_word"]
        assert len({i for i, _ in word}) == len(word) and all(0 <= i < n and i % stride == 0 and c for i, c in word)
        assert sum(c*c for i, c in word) == g > 0 and transform(word, 1, n, p) % actual == 0
        small_word = [(i//stride, c) for i, c in word]
        places = set()
        for j in range(1, 2*d, 2):
            f_j = transform(enumerate(row["reduced_factor"]), j, d, p).gcd(x**d+1)
            assert f_j.degree() == factor.degree() and transform(small_word, j, d, p) % f_j == 0
            places.add(tuple(int(f_j[i]) for i in range(f_j.degree()+1)))
        assert len(places) == n//actual.degree() == row["prime_ideals"]
        conjugates += len(places)
        if d <= 16:
            dense.append(row)
        else:
            collisions += check_short_differences(row, factor)
    gp_smaller_check(dense)
    assert len(primes) == census["rational_primes"] == census["certified_rational_primes"]
    assert conjugates == census["prime_ideals"] == census["certified_prime_ideals"]
    print(json.dumps({"census_sha256": hashlib.sha256(raw).hexdigest(),
                      "rational_primes": len(primes), "distinct_primes_above": conjugates,
                      "pari_numerical_cross_checks": len(dense), "independent_lee_lower_bounds": len(rows)-len(dense),
                      "distinct_address_collisions_repriced": collisions,
                      "elapsed_seconds": round(perf_counter()-start, 6)}, indent=2))


if __name__ == "__main__":
    main()
