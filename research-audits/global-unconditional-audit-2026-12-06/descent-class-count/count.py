"""Exact finite bound for a specified relative-denominator descent method."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
import time

import flint
from flint import fmpz_poly

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TOP_DEGREES = (4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096)
BASE_DEGREES = (1, 2, 4, 8, 16)
KNOWN = {4: 1, 8: 1, 16: 1, 32: 17, 64: 359057,
         128: 10449592865393414737}


def cyclic_resultant(coefficients: list[int]) -> int:
    """Res(X^d-1,g), d a power of two, by paired-root norm recursion."""
    degree = len(coefficients)
    assert degree >= 1 and degree & (degree - 1) == 0
    polynomial = fmpz_poly(coefficients)
    while degree > 1:
        half = degree // 2
        even = fmpz_poly([polynomial[2*i] for i in range(half)])
        odd = fmpz_poly([polynomial[2*i+1] for i in range(half)])
        norm = even * even - (odd * odd).left_shift(1)
        polynomial = norm.truncate(half) + norm.right_shift(half)
        degree = half
    return int(polynomial[0])


def relative_class_number(n: int) -> dict:
    started = time.monotonic()
    conductor, degree = 2*n, n//2
    coefficients = [conductor - 2*pow(5, j, conductor) for j in range(degree)]
    resultant = cyclic_resultant(coefficients)
    direct_checked = n <= 128
    if direct_checked:
        defining = fmpz_poly([-1] + [0]*(degree-1) + [1])
        assert resultant == int(defining.resultant(fmpz_poly(coefficients)))
    numerator, denominator = conductor*abs(resultant), (2*conductor)**degree
    class_number, remainder = divmod(numerator, denominator)
    assert remainder == 0 and class_number > 0
    if n in KNOWN:
        assert class_number == KNOWN[n]
    return {"n": n, "h_minus": class_number,
            "h_minus_bits": class_number.bit_length(),
            "intermediate_resultant_bits": abs(resultant).bit_length(),
            "direct_resultant_checked": direct_checked,
            "known_value_checked": n in KNOWN,
            "seconds": time.monotonic()-started}


def certified_base_class_number(n: int) -> dict:
    if n == 1:
        return {"n": 1, "class_number": 1, "certificate": "rational field"}
    started = time.monotonic()
    script = f"b=bnfinit(x^{n}+1,1);print([b.no,bnfcertify(b)]);\n"
    run = subprocess.run([shutil.which("gp"), "-q", "-f", "-s", "512000000"],
                         input=script, text=True, capture_output=True,
                         timeout=30, check=True)
    match = re.fullmatch(r"\s*\[(\d+),\s*1\]\s*", run.stdout)
    if match is None:
        raise RuntimeError(f"Uncertified base degree {n}: {run.stdout!r} {run.stderr!r}")
    return {"n": n, "class_number": int(match.group(1)),
            "bnfcertify": 1, "seconds": time.monotonic()-started}


def main() -> None:
    started = time.monotonic()
    bases = [certified_base_class_number(n) for n in BASE_DEGREES]
    records = [relative_class_number(n) for n in TOP_DEGREES]
    for record in records:
        n = record["n"]
        if n <= max(BASE_DEGREES):
            continue
        covered = 4*sum(b["class_number"]*(1 << (n//b["n"])) for b in bases)
        ratio_numerator = covered*(1 << (n//2+1))
        denominator = record["h_minus"]
        k = max(0, denominator.bit_length()-ratio_numerator.bit_length())
        if ratio_numerator*(1 << k) > denominator:
            k -= 1
        record.update({"covered_class_upper_bound": covered,
                       "fraction_numerator": ratio_numerator,
                       "fraction_denominator": denominator,
                       "fraction_bound": f"at most 2^(-{k})" if k > 0 else "trivial",
                       "power_of_two_saving": max(0, k)})
        if k > 0:
            assert ratio_numerator*(1 << k) <= denominator
            assert ratio_numerator*(1 << (k+1)) > denominator
    sources = [HERE/"PROTOCOL.md", HERE/"count.py", ROOT/"IDEAL_CLASS_MINIMUM.md",
               HERE.parent/"RELATIVE_DESCENT_CHAIN_COVERAGE.md"]
    report = {"scope": "Specified rank-one descent chains, terminal degrees <=16",
              "python": platform.python_version(), "python_flint": flint.__version__,
              "base_class_numbers": bases, "relative_class_numbers": records,
              "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in sources},
              "seconds": time.monotonic()-started,
              "all_checks_passed": True}
    output = HERE/"results.json"
    with output.open("x") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
    print(json.dumps({"all_checks_passed": True, "seconds": report["seconds"],
                      "bounds": [{key: r.get(key) for key in
                                  ("n", "h_minus_bits", "fraction_bound")}
                                 for r in records]}, indent=2))


if __name__ == "__main__":
    main()
