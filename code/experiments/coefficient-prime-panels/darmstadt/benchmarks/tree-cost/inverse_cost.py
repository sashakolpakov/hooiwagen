"""Price reverse divisions after the two local-minimum traversals."""
import gzip
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def load_pinned(path, digest, compressed=False):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Digest mismatch for {path}")
    return json.loads(gzip.decompress(data) if compressed else data)

def main():
    prices = load_pinned(ROOT / "first-only.json.gz",
        "d20735064d06635dec7d99ffec353cf006d25c022c0ce8c45e97be97c7bb6206", True)
    intervals = load_pinned(ROOT.parent / "whole-four" / "checked.json",
        "ef4c643d0d5c67a4ad0a0717afdfb84385889085f3958c8fbd3a70395b55b55b")
    n = 1024
    scale = 1 << 32
    original = next(row for row in intervals if row["rank"] == n)
    for row in prices["fixtures"]:
        seed = row["seed"]
        form = row["forms"]["saved_fitted"]
        terms = form["terms"]
        assert row["rank"] == n and len({(t["k"], t["sign"]) for t in terms}) == len(terms)
        assert all(t["numerator"] > 0 and t["sign"] in (-1,1) and 0 < t["k"] < n for t in terms)
        u = row["squared_cap"]
        floor = original[f"seed{seed}"][0]
        # 1 + t/scale exceeds 1 + 2 sqrt(u/floor).
        t = 1 + math.isqrt((4*u*scale**2)//floor)
        assert t*t*floor > 4*u*scale**2
        trials = len(terms)*(scale+t)**n
        bits = trials.bit_length() - 32*n
        assert trials < (1 << bits)*scale**n
        print(f"Seed {seed}, cap {u}, floor {floor}, {len(terms)} multipliers, inverse trials < 2^{bits}")

if __name__ == "__main__":
    main()
