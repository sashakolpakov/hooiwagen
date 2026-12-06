"""Input-only P^2 LLL square-line menu; no minimum enters acquisition.

Run: python3 experiments/square_ideal_profile_scan.py [--json output.json]
Requires python-flint and PARI/GP's ``gp`` on PATH; no local imports.

Fixed menu: first twelve split primes in each degree 8 and 16, smallest
primitive root, .99 LLL at reorderings 1,3. Every pair +/- from the pooled
P^2 rows, plus rows, is tested projectively. Exact norm-square filtering
precedes GP roots of h, 2h, zeta*h, 2*zeta*h. Integer coefficient content
reduces all rational square scales to these cases. Every output line is
priced in the original native ideal. The control is plain .99 P-LLL;
no independent assertion of global optimality is made by this scan.
"""

import argparse
import ast
import json
import shutil
import subprocess
import time
from collections import Counter
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

from flint import fmpz_mat, fmpz_poly


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def inputs(n, count=12):
    p = 2 * n + 1
    while count:
        if prime(p):
            w = next(a for a in range(2, p) if pow(a, n, p) == p - 1)
            yield n, p, w
            count -= 1
        p += 2 * n


def energy(f):
    return sum(a * a for a in f)


def ev(f, w, m):
    v = 0
    for a in reversed(f):
        v = (v * w + a) % m
    return v


def basis(n, m, w):
    inv = pow(pow(w, n - 1, m), -1, m)
    return [
        [int(i == j) for j in range(n - 1)] + [-pow(w, i, m) * inv % m]
        for i in range(n - 1)
    ] + [[0] * (n - 1) + [m]]


def lll(rows):
    b = fmpz_mat(rows)
    r, u = b.lll(delta=0.99, eta=0.51, gram="exact", transform=True)
    assert abs(u.det()) == 1 and u * b == r
    return [[int(x) for x in row] for row in r.tolist()]


def pull(f, e):
    n = len(f)
    out = [0] * n
    for j, a in enumerate(f):
        k, t = divmod(e * j, n)
        out[t] = (-1 if k % 2 else 1) * a
    return out


def rotate(f):
    return [-f[-1]] + f[:-1]


def canon(f):
    d = 0
    for a in f:
        d = gcd(d, a)
    if not d:
        return None
    out = [a // d for a in f]
    if next(a for a in out if a) < 0:
        out = [-a for a in out]
    return tuple(out)


def mul(f, g):
    n = len(f)
    h = [0] * n
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            h[(i + j) % n] += a * b * (1 if i + j < n else -1)
    return h


def root_batch(hs, n):
    if not hs:
        return []
    gp_path = shutil.which("gp")
    if gp_path is None:
        raise RuntimeError("PARI/GP's gp executable must be on PATH")
    gp = f"nf=nfinit(y^{n}+1);hs={hs};for(j=1,#hs,r=nfroots(nf,x^2-Mod(Polrev(hs[j],y),y^{n}+1));print(vector(#r,k,vector({n},i,polcoef(lift(r[k]),i-1)))));quit\n"
    r = subprocess.run(
        [gp_path, "-q", "-f"],
        input=gp,
        text=True,
        capture_output=True,
        check=True,
    )
    assert not r.stderr.strip(), r.stderr
    ans = [ast.literal_eval(line) for line in r.stdout.splitlines() if line.strip()]
    assert len(ans) == len(hs)
    for h, roots in zip(hs, ans):
        for f in roots:
            assert mul(f, f) == h
    return ans


def norm(h):
    n = len(h)
    return abs(int(fmpz_poly(list(h)).resultant(fmpz_poly([1] + [0] * (n - 1) + [1]))))


def one(n, p, w):
    start = time.perf_counter()
    counts = Counter()
    plain = lll(basis(n, p, w))
    baseline = min(map(energy, plain))
    w2 = (
        w + p * ((-(pow(w, n, p * p) + 1) // p) * pow(n * pow(w, n - 1, p), -1, p) % p)
    ) % (p * p)
    assert w2 % p == w and pow(w2, n, p * p) == p * p - 1
    pool = []
    origins = []
    for e in (1, 3):
        rows = lll(basis(n, p * p, pow(w2, e, p * p)))
        assert abs(fmpz_mat(rows).det()) == p * p
        for j, row in enumerate(rows):
            f = pull(row, e)
            assert ev(f, w2, p * p) == 0
            pool.append(f)
            origins.append([e, j])
    menu = {}
    for j, h in enumerate(pool):
        counts["raw_rows"] += 1
        menu.setdefault(canon(h), ["row", origins[j]])
    for i, j in combinations(range(len(pool)), 2):
        for sign in (-1, 1):
            h = [a + sign * b for a, b in zip(pool[i], pool[j])]
            counts["raw_pairs"] += 1
            key = canon(h)
            if key:
                menu.setdefault(key, ["pair", origins[i], origins[j], sign])
    requests = {}
    for h in pool:
        nh = norm(h)
        counts["row_resultants"] += 1
        if isqrt(nh) ** 2 == nh:
            counts["unscaled_square_norm_rows"] += 1
            requests.setdefault(tuple(h), []).append(["unscaled"])
    for h, origin in menu.items():
        nh = norm(h)
        counts["projective_resultants"] += 1
        if isqrt(nh) ** 2 != nh:
            continue
        counts["square_norm_lines"] += 1
        for parity in (0, 1):
            r = list(h) if not parity else rotate(list(h))
            for delta in (1, 2):
                hh = tuple(delta * a for a in r)
                requests.setdefault(hh, []).append(["line", origin, parity, delta])
    hs = [list(h) for h in requests]
    roots = root_batch(hs, n)
    best = baseline
    unscaled = None
    linebest = None
    witness = None
    hits = set()
    for h, rs in zip(requests, roots):
        if not rs:
            continue
        counts["square_root_requests"] += 1
        for f in rs:
            if any(t[0] == "unscaled" for t in requests[h]):
                assert ev(f, w, p) == 0
                unscaled = energy(f) if unscaled is None else min(unscaled, energy(f))
            for tag in requests[h]:
                if tag[0] != "line":
                    continue
                g = list(canon(f))
                if ev(g, w, p):
                    g = [p * a for a in g]
                assert ev(g, w, p) == 0
                q = energy(g)
                hits.add(canon(g))
                if linebest is None or q < linebest:
                    linebest = q
                if q < best:
                    best = q
                    witness = {
                        "energy": q,
                        "word": [[i, a] for i, a in enumerate(g) if a],
                        "source": tag,
                    }
    return {
        "n": n,
        "p": p,
        "omega": w,
        "plain_lll": baseline,
        "p2_min_row_energy": min(map(energy, pool)),
        "raw_menu": dict(counts),
        "distinct_projective_lines": len(menu),
        "quadratic_requests": len(requests),
        "distinct_root_lines": len(hits),
        "best_unscaled_root": unscaled,
        "best_projective_root": linebest,
        "best": best,
        "strict_improvement": best < baseline,
        "witness": witness,
        "seconds": time.perf_counter() - start,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json", type=Path, help="optionally write full exact scan records"
    )
    args = parser.parse_args()
    start = time.perf_counter()
    data = []
    for n in (8, 16):
        for inp in inputs(n):
            row = one(*inp)
            data.append(row)
            print(
                f"n={n:2} p={row['p']:4} plain={row['plain_lll']} "
                f"unscaled={row['best_unscaled_root']} "
                f"projective={row['best_projective_root']}",
                flush=True,
            )
    out = {
        "fixed_input_menu": "first12 split primes in each degree8,16; smallest root; reorderings1,3; all pooled pairs +/-",
        "inputs": data,
        "strict_improvements": sum(r["strict_improvement"] for r in data),
        "raw_rows": sum(r["raw_menu"]["raw_rows"] for r in data),
        "raw_pairs": sum(r["raw_menu"]["raw_pairs"] for r in data),
        "projective_resultants": sum(
            r["raw_menu"]["projective_resultants"] for r in data
        ),
        "total_resultants": sum(
            r["raw_menu"]["row_resultants"] + r["raw_menu"]["projective_resultants"]
            for r in data
        ),
        "quadratic_requests": sum(r["quadratic_requests"] for r in data),
        "seconds": time.perf_counter() - start,
    }
    assert len(data) == 24
    if args.json:
        args.json.write_text(json.dumps(out, indent=2) + "\n")
    print("PASS", json.dumps({k: v for k, v in out.items() if k != "inputs"}))


if __name__ == "__main__":
    main()
