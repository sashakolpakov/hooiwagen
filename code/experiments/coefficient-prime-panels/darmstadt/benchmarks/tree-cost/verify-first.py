"""Replay first-preserving rank-1024 prices on pinned published geometry.

Only Python and python-flint are required. No optimizer or physical search runs.
Use assertions normally; this program deliberately rejects python -O.
"""
import argparse
import gzip
import hashlib
import json
import math
import time
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

DIRECTORY = Path(__file__).resolve().parent
CERTIFICATE_SHA256 = "d20735064d06635dec7d99ffec353cf006d25c022c0ce8c45e97be97c7bb6206"
ctx.prec = 224


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_pinned(path, expected):
    data = path.read_bytes()
    if digest(data) != expected:
        raise ValueError(f"SHA-256 mismatch: {path}")
    return json.loads(gzip.decompress(data))


def theta_log_upper(x):
    """log(sum_{k in Z} exp(-x k^2)); eight terms plus geometric tail.

    After k=9, successive squared exponents differ by at least 19.
    Poisson summation first increases x when x < pi.
    """
    assert x > 0
    factor = arb(1)
    if x < arb.pi():
        factor = (arb.pi() / x).sqrt()
        x = arb.pi() ** 2 / x
    value = 1 + 2 * sum(((-x * k * k).exp() for k in range(1, 9)), arb(0))
    value += 2 * (-81 * x).exp() / (1 - (-19 * x).exp())
    return (factor * value).log().upper()


def temperatures(runs, n):
    grid = sorted({1, n // 128, n // 64, *(k * n // 32 for k in range(1, 33))})
    result = []
    for end, a, c in runs:
        assert len(result) < end <= n and a in grid and c in grid and 0 < a <= c
        result.extend([(a, c)] * (end - len(result)))
    assert len(result) == n
    return result, grid


def upper_tree_bits(total, expected):
    # This checks the asserted strict bound; no rounded floating comparison is used.
    assert total < arb(2) ** expected
    return {
        "strict_power_two": expected,
        "log2_upper_display": math.nextafter(float(total.log_base(2).upper()), math.inf),
    }


def verify(record, geometry_dir, hnf):
    started, cpu_started = time.perf_counter(), time.process_time()
    seed, n = record["seed"], record["rank"]
    f = read_pinned(geometry_dir / f"geometry-{seed}.json.gz", record["geometry_sha256"])
    assert n == f["rank"] == 1024 and seed == f["seed"]
    assert record["squared_cap"] == f["cap"]
    for name, certificate_name in (("input", "input_sha256"), ("basis", "basis_sha256"),
                                   ("geometry", "source_geometry_sha256"),
                                   ("upstream_cost", "source_price_sha256")):
        assert f["sha256"][name] == record[certificate_name]
    if hnf and digest(hnf.read_bytes()) != record["input_sha256"]:
        raise ValueError("HNF does not match the pinned original input")

    raw = [Fraction(m) * Fraction(2) ** e for m, e in f["pivots"]]
    assert len(raw) == n and min(raw) > 0 and f["block"] == 64
    index = int(f["determinant_hex"], 16)
    inflation = Fraction(index ** 2, math.prod(raw))
    assert 1 <= inflation < 1 + Fraction(1, 2 ** 32)
    # The product check is not a reconstruction of the physical Gram matrix.
    pivots = [arb(v.numerator) / (v.denominator * f["cap"]) for v in raw]
    masses = f["fourier_uppers"]
    assert len(masses) == 16 and all(len(row) == n // 2 and min(row) >= 0 for row in masses)
    outputs = []

    for name, r in record["forms"].items():
        if name == "half_projector":
            b = [min(1 << 35, sum(row[j] for row in masses[8:])) for j in range(n // 2)]
            exponent = 35
        else:
            assert name == "saved_fitted" and r["geometry_weight_name"] == "all"
            weights = f["weights"]["all"]
            assert len(weights) == 16 and min(weights) > 0
            floor = min(weights)
            b = [floor * 2 ** 35 + sum((w - floor) * row[j] for w, row in zip(weights, masses))
                 for j in range(n // 2)]
            exponent = 47
        old_cap = max(b) << (60 - exponent)
        assert old_cap == r["old_cap_over_2pow60"]
        terms = r["terms"]
        assert r["lambda_denominator_exponent"] == 40
        assert all(1 <= t["k"] <= n // 2 and t["sign"] in (-1, 1)
                   and isinstance(t["numerator"], int) and t["numerator"] > 0 for t in terms)
        assert len({(t["k"], t["sign"]) for t in terms}) == len(terms)
        maximum = None
        for j, numerator in enumerate(b):
            value = arb(numerator) / 2 ** exponent
            for t in terms:
                angle = arb(t["k"] * (2 * j + 1)) / (2 * n)
                trig = angle.cos_pi() if t["sign"] == 1 else angle.sin_pi()
                value += (arb(t["numerator"]) / 2 ** 40) * (4 * trig ** 2 - 1)
            upper = value.upper()
            maximum = upper if maximum is None else maximum.max(upper)
        assert maximum <= arb(r["raw_certified_cap_over_2pow60"]) / 2 ** 60
        selected = min(old_cap, r["raw_certified_cap_over_2pow60"])
        assert selected == r["selected_cap_over_2pow60"]

        trees = {}
        for tag, numerator in (("old", old_cap), ("first_only", selected)):
            cap = arb(numerator) / 2 ** 60
            total = arb(1)
            if name == "saved_fitted":
                suffix = arb(0)
                for i in reversed(range(n)):
                    suffix += theta_log_upper(arb(weights[i // 64]) * pivots[i] / 4096)
                    total += (cap + suffix).exp()
            else:
                pairs, grid = temperatures(r["temperature_runs"][tag], n)
                cache = {}
                for temperature in grid:
                    head, tail = [arb(0)] * n, [arb(0)] * n
                    head_sum = tail_sum = arb(0)
                    for i in reversed(range(n // 2, n)):
                        tail_sum += theta_log_upper(temperature * pivots[i])
                        tail[i] = tail_sum
                    tail[:n // 2] = [tail_sum] * (n // 2)
                    for i in reversed(range(n // 2)):
                        head_sum += theta_log_upper(temperature * pivots[i])
                        head[i] = head_sum
                    cache[temperature] = head, tail
                for i, (a, c) in enumerate(pairs):
                    total += (a + (c - a) * cap + cache[a][0][i] + cache[c][1][i]).exp()
            trees[tag] = upper_tree_bits(total, r["expected_tree_bits"][tag])
        outputs.append({"form": name, "nonzero_multipliers": len(terms),
                        "old_cap_over_2pow60": old_cap, "first_cap_over_2pow60": selected,
                        "tree": trees})
    return {
        "status": "PASS", "rank": n, "seed": seed, "squared_cap": f["cap"],
        "original_input_sha256": record["input_sha256"],
        "geometry_sha256": record["geometry_sha256"], "hnf_hash_checked": hnf is not None,
        "arb_precision": ctx.prec, "forms": outputs,
        "cpu_seconds_after_imports": time.process_time() - cpu_started,
        "wall_seconds_after_imports": time.perf_counter() - started,
        "scope": "Numerical multiplier and suffix-cost replay only; imported physical geometry and packing cap; no optimizer, reduction, or high-dimensional tree.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry-dir", type=Path, default=DIRECTORY)
    parser.add_argument("--seed", type=int, choices=(0, 1))
    parser.add_argument("--hnf", type=Path, help="optional input SHA check; requires --seed")
    parser.add_argument("--output", type=Path, help="optional JSON receipt path")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions enabled")
    if args.hnf and args.seed is None:
        parser.error("--hnf requires --seed")
    certificate = read_pinned(DIRECTORY / "first-only.json.gz", CERTIFICATE_SHA256)
    assert certificate["schema"] == "first-only-cost-v1"
    assert [r["seed"] for r in certificate["fixtures"]] == [0, 1]
    results = [verify(r, args.geometry_dir, args.hnf) for r in certificate["fixtures"]
               if args.seed is None or args.seed == r["seed"]]
    receipt = {"certificate_sha256": CERTIFICATE_SHA256,
               "verifier_sha256": digest(Path(__file__).read_bytes()), "results": results}
    encoded = json.dumps(receipt, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(encoded)
    print(encoded, end="")
