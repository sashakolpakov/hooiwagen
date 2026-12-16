"""Replay the compact four-factor certificate and optionally traverse its physical triangle."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time
from flint import acb, arb, ctx, fmpz_mat, fmpz_poly, nmod_mat

HERE = Path(__file__).resolve().parent
OFFICIAL = "3eb868c277a23481ab377022b66f3773ac9e61b143230db5eabeabc5e25e62ff"


def rotate(v):
    return [-v[-1], *v[:-1]]


def orbit(v):
    words = set()
    for _ in v:
        words.add(tuple(v))
        words.add(tuple(-a for a in v))
        v = rotate(v)
    return words


def hnf_digest(n, modulus, root):
    sha = hashlib.sha256()
    for i in range(n):
        row = [0] * n
        row[0] = modulus if i == 0 else -pow(root, i, modulus) % modulus
        if i:
            row[i] = 1
        sha.update((("[" if i == 0 else "") + "[" + " ".join(map(str, row)) + "]\n").encode())
    sha.update((f"]\n{n} {2*n} 0\n[" + " ".join(map(str, [1] + [0] * (n-1) + [1])) + "]\n").encode())
    return sha.hexdigest()


def cost(z, triangle, weights):
    values = (fmpz_mat([z]) * triangle.transpose()).entries()
    return sum(int(a)**2 * w for a, w in zip(values, weights))


def verify(j):
    n, cap, scale = j["n"], j["Q"], j["S"]
    assert n == 128 and cap == 8757825
    modulus, root = int(j["P"], 16), int(j["root"], 16)
    ell, residual_root = j["residual"], j["remaining_root"]
    assert hnf_digest(n, modulus, root) == j["original"] == OFFICIAL
    assert math.gcd(modulus, ell) == 1
    B = fmpz_mat(j["basis"])
    assert B.nrows() == B.ncols() == n
    determinant = abs(int(B.det()))
    assert determinant == modulus * ell
    for m, r in [(modulus, root), (ell, residual_root)]:
        assert pow(r, n, m) == m-1
        evaluation = fmpz_mat(n, 1, [pow(r, i, m) for i in range(n)])
        assert all(int(v) % m == 0 for v in (B*evaluation).entries())
    inverse = B.inv()
    coords, den = (fmpz_mat([rotate(v) for v in j["basis"]])*inverse).numer_denom()
    assert den == 1 and abs(coords.det()) == 1
    anchor = j["word"]
    firsts = orbit(anchor)
    assert sum(a*a for a in anchor) == cap and len(firsts) == 2*n
    rotations = []
    v = anchor
    for _ in range(n):
        rotations.append(v)
        v = rotate(v)
    coords, den = (fmpz_mat(rotations)*inverse).numer_denom()
    assert den == 1
    index = abs(int(coords.det()))
    assert index == 257**2 * 149249 * 8784641
    shell_digest = hashlib.sha256(json.dumps(sorted(firsts),separators=(",",":")).encode()).hexdigest()
    assert shell_digest == "456e418b03f548dc2fca1b32120be0bceecd0e5c8d8fd1c8bfd27d50f355c50f"
    sites = (37,54)
    for prime in (257,149249,8784641):
        assert all(prime % k for k in range(2,math.isqrt(prime)+1))
    def eval257(row,r):
        return sum(int(c)*pow(r,i,257) for i,c in enumerate(row)) % 257
    assert all(pow(r,n,257)==256 and eval257(anchor,r)==0 for r in sites)
    assert nmod_mat([[eval257(row,r) for r in sites] for row in j["basis"]],257).rank()==2
    G, T = B*B.transpose(), fmpz_mat(j["T"])
    w, angular = j["w"], j["angular"]
    assert len(w) == len(angular) == len(j["bounds"]) == n
    assert min(w) > 0 and min(angular) >= 0
    assert all(T[i,i] == scale and all(T[i,k] == 0 for k in range(i)) for i in range(n))
    WT = fmpz_mat([[wi*a for a in row] for wi, row in zip(w,j["T"])])
    assert all(v > 0 for v in (T.transpose()*WT - scale**2*G).charpoly())
    Gi = G.inv()
    assert all(math.isqrt(int((Gi[i,i]*cap).floor())) <= j["bounds"][i] for i in range(n))

    V, den = (inverse*T.transpose()).numer_denom()
    c = [0]*n
    for wi, col in zip(angular, zip(*V.tolist())):
        if wi == 0:
            continue
        a = list(col)
        p = fmpz_poly(a)*fmpz_poly([a[0], *(-x for x in a[:0:-1])])
        for i in range(n):
            c[i] += wi*(p[i]-p[i+n])
    R = n*scale**2*int(den)**2
    ctx.prec = 192
    lam = arb(j["lam"][0])/j["lam"][1]
    product = arb(1)
    for k in range(n):
        sn, cs = (arb(2*k+1)/n).sin_cos_pi()
        z = acb(cs, sn)
        p = acb(0)
        for a in reversed(c):
            p = p*z+int(a)
        e = p/R
        assert 0 in e.imag and lam-e.real > 0
        product *= lam-e.real
    A = lam*cap-arb(determinant).root(n//2)*product.root(n)
    angular_budget = int((A*scale**2).ceil().unique_fmpz())
    assert cap*scale**2 > 0 and 0 < angular_budget < 2**62
    planted = []
    for v in coords.tolist():
        a = list(map(int,v))
        if next(value for value in reversed(a) if value) < 0:
            a = [-value for value in a]
        if cost(a, T, angular) <= angular_budget:
            assert cost(a,T,w) <= cap*scale**2
            planted.append(a)
    assert planted
    seed = max(planted, key=lambda a: tuple(abs(x) for x in reversed(a)))
    return B, firsts, seed, dict(official=OFFICIAL, dimension=n, squared_cap=cap,
        relative_index=index, angular_cap=str(A), angular_integer_budget=angular_budget,
        ordinary_integer_budget=cap*scale**2, true_frequency_count=n,
        norm_cofactor=1, passing_anchor_orientations=len(planted), signed_anchor_size=len(firsts), signed_anchor_sha256=shell_digest,
        additive_intermediates_including_endpoints=1040, ring_intermediates_including_endpoints=16)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["verify","full","stripe","planted"], nargs="?", default="verify")
    parser.add_argument("--free", type=int, default=100,
                        help="number of unrestricted low coordinates in either partial test")
    parser.add_argument("--node-limit", type=int, default=0, help="zero selects unlimited enumeration")
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without Python -O to enable certificate checks")
    wall, cpu = time.monotonic(), time.process_time()
    j = json.loads(gzip.decompress((HERE/"fixture.json.gz").read_bytes()))
    B, firsts, anchor_coords, report = verify(j)
    report["setup_cpu"] = time.process_time()-cpu
    report["setup_wall"] = time.monotonic()-wall
    if args.mode != "verify":
        assert 0 <= args.free <= 128 and args.node_limit >= 0
        free = 128 if args.mode == "full" else args.free
        suffix = anchor_coords[:] if args.mode == "planted" else [0]*128
        if args.mode == "planted":
            assert any(suffix[free:]), "increase the number of fixed high coordinates"
        header = [j["S"], report["ordinary_integer_budget"], report["angular_integer_budget"],free,args.node_limit]
        with subprocess.Popen([str(HERE/"tree")],stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as proc:
            proc.stdin.write("\n".join(" ".join(map(str, row)) for row in
                (header, suffix, j["w"], j["angular"],j["bounds"],*j["T"]))+"\n")
            proc.stdin.close()
            words, count, plant_hit, ended = set(),0, False,False
            for line in proc.stdout:
                fields = line.split()
                if fields[0] == "END":
                    code,nodes,leaves,search_cpu = fields[1:]
                    assert int(leaves)==count
                    ended = True
                    break
                assert fields[0] == "Z" and len(fields) == 129
                count += 1
                z = list(map(int,fields[1:]))
                word=list(map(int,(fmpz_mat([z])*B).entries()))
                q=sum(a*a for a in word)
                if not 0 < q <= j["Q"]:
                    continue
                for m,r in [(int(j["P"],16),int(j["root"],16)),(j["residual"],j["remaining_root"])]:
                    assert sum(a*pow(r,i,m) for i,a in enumerate(word)) % m == 0
                words.update(orbit(word))
                plant_hit |= z == anchor_coords
            rc = proc.wait()
        assert ended and int(code)==rc and rc in (0,2)
        if args.mode=="full" and rc==0:
            assert words == firsts
        if args.mode=="planted" and rc==0:
            assert plant_hit
        report.update(mode=args.mode,free=free,nodes=int(nodes), leaves=count, kernel_cpu=float(search_cpu),
            complete_in_requested_partition=rc==0, complete_full_ball=args.mode=="full" and rc==0,
            signed_original_words_after_rotations=len(words), anchor_coordinates_found=plant_hit,
            node_limit=args.node_limit, original_words_outside_anchor_orbit=len(words-firsts),
            nonzero_fixed_suffix=any(suffix[free:]))
    report["total_wall"]=time.monotonic()-wall
    out = json.dumps(report, indent=2)+"\n"
    if args.receipt:
        args.receipt.write_text(out)
    print(out,end="")
    if args.mode != "verify" and rc:
        sys.exit(rc)

if __name__ == "__main__":
    main()
