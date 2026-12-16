"""Replay the exact saturated sections on the two official rank-512 inputs."""
import argparse
import gzip
import hashlib
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx, fmpz_poly, nmod_mat

HERE = Path(__file__).resolve().parent
OFFICIAL = (
    "3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf",
    "19d52d8f7dfd33519108f26020af59fdb73d4430901798b3f018216c4881ff6d",
)
N = 512
SCALE = 1 << 30
THETA = 1024


def organizer(case):
    seed = case["seed"]
    modulus, root = int(case["P"], 16), int(case["root"], 16)
    assert modulus > 1 and modulus % 2 and pow(root, N, modulus) == modulus - 1
    checks = [pow(root, j, modulus) for j in range(N)]
    digest = hashlib.sha256()
    for j in range(N):
        row = [0] * N
        row[0] = modulus if j == 0 else -checks[j] % modulus
        if j:
            row[j] = 1
        digest.update((("[" if j == 0 else "") + "[" + " ".join(map(str, row)) + "]\n").encode())
    polynomial = [1] + [0] * (N - 1) + [1]
    digest.update((f"]\n{N} {2*N} {seed}\n[" + " ".join(map(str, polynomial)) + "]\n").encode())
    assert digest.hexdigest() == case["hnf_sha256"] == OFFICIAL[seed]
    return modulus, checks


def rotation_bank(word):
    assert len(word) == N and all(type(x) is int for x in word)
    rows = [word]
    for _ in range(1, N):
        prior = rows[-1]
        rows.append([-prior[-1]] + prior[:-1])
    return np.asarray(rows, dtype=np.int64)


def sparse_prices(banks, cap):
    signed = np.vstack(banks)
    half = len(signed)
    signed = np.vstack([signed, -signed])
    norms = np.sum(signed * signed, axis=1)
    transposed = np.ascontiguousarray(signed.T, dtype=float)
    # Absolute partial sums are bounded by Cauchy-Schwarz. These dot products
    # therefore compute exact integers even when a BLAS library reorders sums.
    assert 9 * int(norms.max()) < 2**51
    totals = [0, 0]
    minima = [9 * int(norms.max()) + 1] * 2
    for first in range(0, half, N):
        pairs = signed + signed[first]
        pair_norms = np.sum(pairs * pairs, axis=1)
        allowed = np.arange(2 * half) != first + half
        selected = pair_norms[allowed]
        totals[0] += len(selected)
        minima[0] = min(minima[0], int(selected.min()))
        for lo in range(0, len(signed), 64):
            idx = np.arange(lo, lo + 64)
            dots = (pairs[idx].astype(float) @ transposed).astype(np.int64)
            grades = pair_norms[idx, None] + norms[None, :] + 2 * dots
            valid = np.broadcast_to(allowed, grades.shape).copy()
            valid[~allowed[idx]] = False
            valid[np.arange(len(idx)), (idx + half) % len(signed)] = False
            selected = grades[valid]
            totals[1] += len(selected)
            minima[1] = min(minima[1], int(selected.min()))
    assert totals == [9213, 28283913] and min(minima) > cap
    return dict(ordered=totals, minimum=minima)


def modulus_squared(z):
    return z.real**2 + z.imag**2


def positive(diagonal, upper):
    a, b = diagonal[:2]
    u = upper[0]
    assert a > 0 and a * b > modulus_squared(u)
    if len(diagonal) == 3:
        c = diagonal[2]
        v, w = upper[1:]
        assert a*b*c + 2*(u*w*v.conjugate()).real > a*modulus_squared(w) + b*modulus_squared(v) + c*modulus_squared(u)


def place_powers(d):
    places = []
    for j in range(d // 2):
        row = []
        for k in range(d):
            sn, cs = (arb(((2*j + 1)*k) % (2*d)) / d).sin_cos_pi()
            row.append(acb(cs, sn))
        places.append(row)
    return places


def gram_blocks(gram, count, d, cap, powers):
    slots = [(j, j) for j in range(count)] + list(itertools.combinations(range(count), 2))
    rows = [gram[d*i, d*j:d*(j+1)].tolist() for i, j in slots]
    for place in powers:
        values = [sum((point*z for point, z in zip(place, row)), acb(0))/cap for row in rows]
        assert all(0 in z.imag for z in values[:count])
        yield [z.real for z in values[:count]], values[count:]


def compare_form(case, gram, cap, powers):
    d = case["degree"]
    count = len(case["phase"])
    limit = case["coefficient_limit"]
    blocks = list(gram_blocks(gram, count, d, cap, powers))
    for diagonal, upper in blocks:
        positive([limit*z - 1 for z in diagonal], [limit*z for z in upper])
    maximum_diagonal = {}
    for label, table in case["corrections"].items():
        theta = int(label) * (SCALE // THETA)
        assert len(table) == len(blocks) and 0 < theta <= SCALE
        for (diagonal, upper), row in zip(blocks, table):
            assert len(row) == count**2
            dd = row[:count]
            off = [acb(*row[i:i+2]) for i in range(count, len(row), 2)]
            positive(dd, off)
            positive([SCALE*x - theta + y for x, y in zip(diagonal, dd)],
                     [SCALE*x + y for x, y in zip(upper, off)])
        maximum_diagonal[label] = max(sum(row[i] for row in table) for i in range(count))
    off = np.abs(gram)
    np.fill_diagonal(off, 0)
    largest = np.cumsum(-np.sort(-off, axis=1), axis=1)
    assert set(map(int, case["rules"])) == set(range(4, limit))
    for size, rule in case["rules"].items():
        m = int(size)
        if rule == "row":
            assert m <= count*d and int(min(gram.diagonal() - largest[:, m-2]))*m > cap
        else:
            trace = maximum_diagonal[str(rule)]
            assert m*(rule*(SCALE//THETA)*len(blocks) - min(m, count*d)*trace) > SCALE*len(blocks)


def saturation(rows, d, count, limit, modulus, checks):
    """Whole packet minors bound the index. Resolve each surviving half class."""
    stride = N // d
    mod = fmpz_poly([1] + [0]*(d-1) + [1])
    packets = [[fmpz_poly(rows[a*d, j::stride].tolist()) for j in range(stride)] for a in range(count)]
    g = 0
    for columns in itertools.combinations(range(stride), count):
        determinant = fmpz_poly([])
        for perm in itertools.permutations(range(count)):
            sign = (-1)**sum(perm[i] > perm[j] for i, j in itertools.combinations(range(count), 2))
            term = fmpz_poly([sign])
            for i, j in enumerate(perm):
                term *= packets[i][columns[j]]
            determinant += term
        minor = abs(int(mod.resultant(determinant)))
        g = math.gcd(g, minor)
        if g == 1:
            return 1
    assert g == 2 and nmod_mat(rows.tolist(), 2).rank() == count*d - 1
    classes = []
    for bits in itertools.product(range(2), repeat=count):
        if not any(bits):
            continue
        doubled = sum(bit*rows[i*d:(i+1)*d].sum(axis=0) for i, bit in enumerate(bits))
        if not np.any(doubled % 2):
            assert sum(a*b for a, b in zip((doubled//2).tolist(), checks)) % modulus == 0
            classes.append(d*sum(bits))
    assert len(classes) == 1 and classes[0] >= 4*limit
    return 2


def verify(case):
    start = time.process_time()
    modulus, checks = organizer(case)
    words = case["donors"]
    assert len(words) == 3
    for w in words:
        assert sum(a*b for a, b in zip(w, checks)) % modulus == 0
        assert 0 < 9*sum(a*a for a in w) < 2**51
    grades = [sum(a*a for a in w) for w in words]
    cap = min(grades)
    assert grades.count(cap) == 1 and grades.index(cap) < 2
    banks = [rotation_bank(w) for w in words]
    sparse = sparse_prices(banks, cap)
    sparse_cpu = time.process_time() - start
    powers = {d: place_powers(d) for d in (64, 128)}
    needed = {(128, (0,j)) for j in range(4)} | {(64,(0,j,k)) for j,k in itertools.product(range(8), repeat=2)}
    totals = {192: [0,0], 256: [0,0]}
    for section in case["sections"]:
        d = section["degree"]
        phase = tuple(section["phase"])
        needed.remove((d, phase))
        stride = N // d
        blocks = [banks[i][j::stride] for i, j in enumerate(phase)]
        rows = np.vstack(blocks)
        rank = len(rows)
        gram = rows @ rows.T
        compare_form(section, gram, cap, powers[d])
        ix = saturation(rows, d, len(phase), section["coefficient_limit"], modulus, checks)
        shell = sorted([w.tolist() for w in blocks[grades.index(cap)]] + [(-w).tolist() for w in blocks[grades.index(cap)]])
        assert len({tuple(w) for w in shell}) == 2*d
        assert all(sum(a*a for a in w) == cap and sum(a*b for a,b in zip(w, checks)) % modulus == 0 for w in shell)
        sha = hashlib.sha256(json.dumps(shell, separators=(",",":")).encode()).hexdigest()
        assert sha == section["shell_sha256"]
        totals[rank][0] += 1
        totals[rank][1] += ix == 2
    assert not needed
    return dict(seed=case["seed"], squared_minimum=cap, numbers=[dict(rank=k,sections=v[0],index_two=v[1],signed_per_section=2*(128 if k==256 else 64)) for k,v in totals.items()],
                sparse=sparse, sparse_cpu=sparse_cpu, cpu=time.process_time()-start)


def main():
    if not __debug__:
        raise RuntimeError("Run this certificate checker with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=(0,1))
    args = parser.parse_args()
    cases = json.loads(gzip.decompress((HERE/"certificates.json.gz").read_bytes()))
    assert [case["seed"] for case in cases] == [0,1]
    ctx.prec = 150
    for case in cases:
        if args.seed is None or args.seed == case["seed"]:
            print(json.dumps(verify(case)), flush=True)


if __name__ == "__main__":
    main()
