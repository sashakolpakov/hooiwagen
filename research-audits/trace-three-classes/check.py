"""Independent profile and Galois-obstruction checks. Run from any directory."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
from math import isqrt

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PANEL = ROOT / "research-audits/original-target-2026-12-05/hermitian-projection/inputs.json"
TRUTH = ROOT / "experiments/ramified_pullback_truth.json"


def profile(word, gram, action):
    x = fmpz_mat([[a] for a in word])
    functional = x.transpose() * gram
    out = []
    for _ in range(gram.nrows()):
        out.append(int((functional*x)[0, 0]))
        x = action*x
    return tuple(out)


def ternary(square_dimension, pos, signs):
    h = [0]*square_dimension
    for i, s in zip(pos, signs):
        for j, t in zip(pos, signs):
            h[(i-j) % square_dimension] += s*t*(1 if i >= j else -1)
    return tuple(h)


def small():
    c = next(t for t in json.loads(PANEL.read_text()) if t["id"] == "order17-base")
    r = next(t for t in json.loads(TRUTH.read_text())["cases"] if t["id"] == c["id"])
    G, J = fmpz_mat(c["G"]), fmpz_mat(c["J"])
    n = G.nrows()
    H = Counter(profile(w, G, J) for w in r["minima"])
    assert r["minimum"] == 3 and all(h[0] == 3 for h in H)
    T = {ternary(n, (0, i, j), (1, a, b))
         for i, j in combinations(range(1, n), 2)
         for a, b in product((-1, 1), repeat=2)}
    phi = fmpz_poly([1]+[0]*(n-1)+[1])
    rows = []
    for h, count in sorted(H.items()):
        N = int(phi.resultant(fmpz_poly(list(h))))
        root = isqrt(N)
        assert root*root == N
        rows.append({"coefficients": h, "words": count, "ternary_norm": h in T,
                     "cassels_height_of_profile": sum(a*a for a in h),
                     "absolute_real_norm": root,
                     "factorization": [[int(p), int(e)] for p, e in fmpz(root).factor()]})
    (HERE / "profiles.json").write_text(json.dumps(rows, indent=2)+"\n")
    print("shell", sum(H.values()), "actual profiles", len(H),
          "integral catalog", len(T), "shared", len(T.intersection(H)),
          "shared words", sum(H[h] for h in H if h in T))
    print("profile Cassels heights:", dict(sorted(Counter(sum(a*a for a in h) for h in H).items())))
    print("profile norm rational primes:", sorted({p for r in rows for p,e in r["factorization"]}))


def large():
    n = 1 << 24
    p = 167772161
    assert fmpz(p).is_prime()
    i = pow(2, n//4, p)
    root = (1+i) % p
    assert p == 10*n+1 and pow(2, n//2, p) == p-1
    assert pow(root, n, p) == p-1 and pow(root, n//2, p) == i
    assert (1-root+i) % p == 0
    ctx.prec = 96
    gap = arb(n)*arb(2).log()/(4*arb(p).log())
    weight = arb(n)*(arb(123)/100).log()/(2*arb(p).log())
    assert gap > 3 and weight > 91696 and weight < 91697
    print("large degree", n, "prime", p, "root", root,
          "nonintegral q lower bound", gap, "integer operator weight at least", 91697)


if __name__ == "__main__":
    small()
    large()
