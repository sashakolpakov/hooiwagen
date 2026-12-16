"""Verify radial-power packing ceilings using the adjacent cumulative-packing certificate."""
import argparse
import importlib.util
import math
from pathlib import Path
import time

from flint import fmpq as Q, fmpq_poly as Poly

# Each angle is a rational endpoint from the radial-power search. Only these
# proposed rational values and the expected integer outputs are taken on trust as inputs.
CASES = {
    256: ("1260172626651/3276800000000", {0: 31224415}),
    512: ("6748903063369/16384000000000", {0: 59563979, 1: 59522967}),
    1024: ("7029036084333/16384000000000", {0: 115503388, 1: 115494543}),
}


def check(n, base, methods):
    start = time.process_time()
    doc = methods.read(base / f"certificate-{n}.json")
    g, other, f = methods.polynomial(n, doc, list(map(Q, doc["weights"])))
    old_H = Q(doc["H"])
    methods.signs(n, g, other, f, old_H, doc)
    Hstring, expected = CASES[n]
    H = Q(Hstring)
    assert old_H < H < Q(1, 2)
    assert all(a >= 0 for a in f(Poly([old_H, 1])).coeffs()) and f(old_H) > 0
    j = 3*n//16
    assert 0 < j < n//2
    weighted = f * Poly([1, -1])**j
    coefficients = weighted(Poly([1, -2])).coeffs()
    for precision in (256, 512, 1024, 2048, 4096, 8192):
        enclosure = methods.normint(n, coefficients, H, precision)
        if enclosure < 0:
            break
    else:
        raise ArithmeticError("could not certify the weighted cumulative integral")
    penalty = Q((n-j)**2, n*(n-2*j))
    assert penalty == Q(169, 160)
    observed = {}
    for case in doc["cases"]:
        seed = case["seed"]
        assert seed in expected and seed not in observed
        P = methods.official_digest(n, seed, case)
        old = methods.bound(n, P, old_H, Q(doc["harmonic_ratio"]))
        new = methods.bound(n, P, H, penalty*Q(doc["harmonic_ratio"]))
        assert old == case["squared_ceiling"] and new == expected[seed] and new < old
        observed[seed] = new
        print(f"{n} seed {seed}: old orbit-count radius {old}, radial existence ceiling {new}",flush=True)
    assert observed == expected
    print(f"power {j}; integral certified at {precision} bits; CPU {time.process_time()-start:.3f} s",flush=True)


def main():
    if not __debug__:
        raise RuntimeError("run without -O to enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("ranks", nargs="*", type=int)
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location("packing_predecessor", args.base / "verify.py")
    methods = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(methods)
    for n in args.ranks or list(CASES):
        check(n, args.base, methods)


if __name__ == "__main__":
    main()
