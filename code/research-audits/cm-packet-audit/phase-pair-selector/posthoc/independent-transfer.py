"""Rebuild the three public graphs and rerun their normalized-slope parity checks.

Run with python-flint and a C++20 compiler. The JSON ledger goes to stdout.
The signed cheap-block enumeration is shared with the original parity replay.
"""

import gzip
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

import flint
from flint import fmpz_mat, nmod_poly


HERE = Path(__file__).resolve().parent
PANEL = HERE.parent
ORIGINAL = HERE.parents[3] / "experiments/fresh_odd_graph_parity.cpp"
N = 32
SEEDS = (202612063201, 202612063202, 202612063203)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def poly(coeffs):
    return nmod_poly(coeffs, 3)


def normalized_slope(u):
    ring = poly([1] + [0] * 31 + [1])
    conjugate = poly([u[0]] + [-v for v in u[:0:-1]])
    unit, inverse, _ = conjugate.xgcd(ring)
    assert unit == 1 and conjugate * inverse % ring == 1
    slope = poly([1] + [0] * 15 + [1]) * poly(u) * inverse % ring
    return [int(slope[i]) for i in range(N)]


def odd_to_even(f):
    ring = poly([1] + [0] * 15 + [1])
    f0, f1 = poly(f[::2]), poly(f[1::2])
    gcd, inverse, _ = f1.xgcd(ring)
    if gcd.degree() > 0:
        return 32 - gcd.degree(), []
    assert f1 * inverse % ring == 1
    z = poly([0, 1])
    rows = [[] for _ in range(N)]
    for col in range(N):
        digit = z ** (col % 16)
        x1, y1 = (digit, poly([])) if col < 16 else (poly([]), digit)
        x0 = inverse * (y1 - f0 * x1) % ring
        y0 = (f0 * x0 + z * f1 * x1) % ring
        for i in range(16):
            rows[i].append(int(x0[i]))
            rows[i + 16].append(int(y0[i]))
    return N, rows


def verify_public_graph(f, public):
    d = 2 * N
    binary = {0, 2, 4, 6, 8, 12, 18}
    crt = [v if v % 2 == int(i in binary) else v + 3 for i, v in enumerate(f)]
    basis, rotation = fmpz_mat(d, d), fmpz_mat(d, d)
    for i in range(N):
        basis[i, i], basis[N + i, N + i] = 1, 6
        for j in range(N):
            basis[N + i, j] = crt[(i - j) % N] * (1 if i >= j else -1)
        for offset in (0, N):
            rotation[offset + (i + 1) % N, offset + i] = 1 if i + 1 < N else -1
    for step in range(1, 4):
        for i in range(1, d + 1):
            k = 1 + (7 * i + 11 * step) % d
            if k != i:
                sign = (-1) ** (i + step)
                for j in range(d):
                    basis[j, i - 1] += sign * basis[j, k - 1]
    assert basis.transpose() * basis == 6 * fmpz_mat(public["G"])
    assert rotation * basis == basis * fmpz_mat(public["J"])


def normalized_replay_source():
    src = ORIGINAL.read_text()
    start = src.index("Block denominator() {")
    stop = src.index("Block binary_slope()")
    src = (src[:start] + "Block slope{};\nBlock denominator(){return Block{1};}\n"
           + "Block numerator(){return slope;}\n" + src[stop:])
    start = src.index("    for(int i=0;i<16;++i) {", src.index("void verify_graph_and_upper_bounds()"))
    stop = src.index("\n}\n\nstruct Search", start)
    src = src[:start] + src[stop:]  # retain only the universal 6e_i upper witness
    needle = "    auto T=transfer();auto code=binary_code();"
    assert src.count(needle) == 1
    return src.replace(needle, """    for(int& a:slope) require(bool(std::cin>>a),"slope input");
    auto T=transfer();auto code=binary_code();
    for(const auto& row:T) for(int a:row) {
        int e;require(bool(std::cin>>e) && a==e,"independent transfer mismatch");
    }""")


def main():
    cpp = normalized_replay_source()
    record = {"purpose": "post hoc, outside frozen selection", "python_flint": flint.__version__,
              "source_sha256": {p.name: digest(p.read_bytes()) for p in
                                (Path(__file__), ORIGINAL, PANEL / "fixture.gp", PANEL / "results.json")},
              "normalized_cpp_sha256": digest(cpp.encode()), "cases": []}
    panel = {c["id"]: c for c in json.loads((PANEL / "results.json").read_text())}
    with tempfile.TemporaryDirectory(prefix="odd-graph-bind-") as tmp:
        source, exe = Path(tmp) / "normalized.cpp", Path(tmp) / "parity"
        source.write_text(cpp)
        subprocess.run(["c++", "-O3", "-std=c++20", str(source), "-o", str(exe)],
                       check=True, timeout=60)
        for seed in SEEDS:
            name = f"fresh-32-{seed}"
            archive = (PANEL / "data" / f"{name}.public.json.gz").read_bytes()
            u = panel[name]["sampler"]["accepted"]
            f = normalized_slope(u)
            verify_public_graph(f, json.loads(gzip.decompress(archive)))
            rank, transfer = odd_to_even(f)
            row = {"id": name, "public_sha256": digest(archive), "u": u, "normalized_slope_mod_3": f,
                   "public_gram_and_marking_verified": True, "even_matrix_rank": rank}
            record["cases"].append(row)
            if rank != N:
                row["status"] = "uncertified: singular even transfer"
                continue
            stream = bytes(x for line in transfer for x in line)
            stdin = " ".join(map(str, f + list(stream)))
            result = subprocess.run([str(exe)], input=stdin, capture_output=True, text=True,
                                    check=True, timeout=60)
            match = re.search(r"^certified_minimum=(\d+)$", result.stdout, re.MULTILINE)
            assert match
            row.update(transfer_sha256=digest(stream), elimination_agrees=True,
                       certified_minimum=int(match[1]), replay_stdout=result.stdout.splitlines())
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
