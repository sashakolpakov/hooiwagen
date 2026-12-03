"""Read a native mixed word from a nonminimum source in a deformed lower-degree lattice.

Requires python-flint and the fplll executable. The two scales, shuffle seed and
block size were selected while testing the degree-128 fixture. Discovery uses
only its degree, prime, root and the written search limits. The reduction has
one integer coordinate for the odd component. Thus the tested source chart
specializes to this support pattern. No upper-degree LLL basis is used.
"""
import argparse
import json
from math import gcd
from random import Random
import subprocess

from flint import fmpz, fmpz_mat, fmpz_poly

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from relative_norm_digits import affine_words, parities, relative_norm, sign_lift


def absolute_norm(word):
    modulus = fmpz_poly([1] + [0] * (len(word) - 1) + [1])
    return abs(int(fmpz_poly(list(word)).resultant(modulus)))


def sparse(word):
    return [(i, int(x)) for i, x in enumerate(word) if x]


def bkz_rows(rows, executable, timeout):
    body = "[" + "\n".join("[" + " ".join(map(str, row)) + "]" for row in rows) + "]\n"
    probe = subprocess.run(
        [executable, "-a", "bkz", "-b", str(min(12, len(rows))), "-bkzmaxloops", "3"],
        input=body, text=True, capture_output=True, timeout=timeout,
    )
    # fplll may return its final basis on reaching the requested loop limit.
    if probe.returncode not in (0, 8):
        raise RuntimeError(f"fplll exited with code {probe.returncode}: {probe.stderr.strip()}")
    output = [list(map(int, line.strip("[] ").split())) for line in probe.stdout.strip().splitlines()]
    output = [row for row in output if row]
    if len(output) != len(rows) or any(len(row) != len(rows[0]) for row in output):
        raise RuntimeError("fplll returned an incomplete basis")
    return output


def ternary_readout(reading, p, omega, weight_cap, nullity_cap):
    """Search precisely odd, positive Hamming weights through the cap and signed unit digits."""
    for parity in parities(reading):
        weight = sum(parity)
        if weight % 2 == 0 or weight > weight_cap:
            continue
        solved = sign_lift(list(parity), reading, {})
        if solved is None:
            continue
        slots, offset, kernel = solved
        if len(kernel) > nullity_cap:
            continue
        for mask in affine_words(offset, kernel):
            word = list(parity)
            for i, slot in enumerate(slots):
                if mask >> i & 1:
                    word[slot] = -word[slot]
            if evaluate(word, omega, p) == 0:
                yield tuple(word), len(kernel)


def audit_source(source, label, hit, multiplier, c, theta, omega, p):
    """Check exact source, true output and the explicit deformation preimage after decoding."""
    hit_label = relative_norm(hit)
    assert tuple(x % 8 for x in label) == tuple(x % 8 for x in hit_label)
    assert evaluate(source, omega, p) == evaluate(hit, omega, p) == 0
    assert evaluate(label, theta, p) == 0 and relative_norm(source) == label
    assert source[1] and source[1] % c == 0 and energy(source) >= c*c
    preimage_even = (fmpz_mat([source[::2]]) * multiplier.inv()).tolist()[0]
    assert all(x.denominator == 1 for x in preimage_even)
    preimage = [0] * len(source)
    preimage[::2] = list(map(int, preimage_even))
    preimage[1] = source[1] // c
    assert evaluate(preimage, omega, p) == 0
    ng, nf = absolute_norm(source), absolute_norm(hit)
    assert absolute_norm(label) == ng and absolute_norm(hit_label) == nf
    return {
        "source_energy": energy(source), "source_support": sparse(source),
        "source_relative_norm_support": sparse(label), "source_absolute_norm": ng,
        "winner_energy": energy(hit), "winner_support": sparse(hit), "winner_absolute_norm": nf,
        "absolute_norm_gcd": gcd(ng, nf), "winner_norm_divides_source_norm": ng % nf == 0,
        "exact_relative_norms_equal": label == hit_label, "relative_norms_agree_mod_eight": True,
        "deformation_preimage_energy": energy(preimage),
        "deformation_preimage_is_signed_winner": tuple(preimage) in (hit, tuple(-x for x in hit)),
    }


def run(n, p, omega, executable="fplll", timeout=12):
    if n < 16 or n & (n - 1) or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("require a dyadic degree >= 16 and a prime with a primitive 2n-th root")
    m = n // 2
    theta = omega * omega % p
    rng = Random(1933)
    lower = reduce_rows(native_basis(m, p, theta), .99)
    h = lower[0]
    assert evaluate(h, theta, p) == 0
    initial = [[*row, 0] for row in lower]
    explicit_lift = [(-omega) % p] + [0] * (m-1) + [1]
    reduced = reduce_rows([*initial, explicit_lift], .99)
    anchor = reduced[-1] if abs(reduced[-1][-1]) == 1 else explicit_lift
    assert evaluate(anchor[:-1], theta, p) == -omega * anchor[-1] % p
    # The unit last coordinate makes this a basis of the entire affine-chart lattice.
    chart = [*initial, anchor]
    even_rows = fmpz_mat([r[:-1] for r in chart])
    report = {
        "n": n, "p": p, "omega": omega, "lower_degree": m, "lower_seed_energy": energy(h),
        "lower_seed_support": sparse(h), "source_dimension": m+1, "scales": [9, 17],
        "shuffle_seed": 1933, "maximum_reductions_per_scale": 12, "bkz_block_size": min(12, m+1),
        "bkz_loop_limit": 3, "seconds_limit_per_reduction": timeout,
        "ternary_weight_cap": n//16, "sign_nullity_cap": 10, "scale_trials": [],
    }
    for c in report["scales"]:
        u = [4*x for x in h]
        u[0] += c
        multiplier = fmpz_mat([list(rotate(u, j)) for j in range(m)])
        deformed = (even_rows * multiplier).tolist()
        full = [list(map(int, r)) + [c*s[-1]] for r, s in zip(deformed, chart, strict=True)]
        stats = {"scale": c, "reductions": 0, "mixed_rows": 0, "unit_readings": 0}
        report["scale_trials"].append(stats)
        for _ in range(report["maximum_reductions_per_scale"]):
            rows = full[:]
            rng.shuffle(rows)
            reduced_rows = bkz_rows(rows, executable, timeout)
            stats["reductions"] += 1
            for row in reduced_rows:
                if not row[-1]:
                    continue
                stats["mixed_rows"] += 1
                assert row[-1] % c == 0
                source = [0] * n
                source[::2], source[1] = row[:-1], row[-1]
                assert evaluate(source, omega, p) == 0
                label = relative_norm(source)
                assert evaluate(label, theta, p) == 0
                if sum(label) % 2 == 0:
                    continue
                stats["unit_readings"] += 1
                reading = tuple(x % 8 for x in label)
                hit = next(ternary_readout(reading, p, omega, n//16, 10), None)
                if hit is not None:
                    winner, nullity = hit
                    report.update(audit_source(source, label, winner, multiplier, c, theta, omega, p))
                    report.update({"status": "verified native word", "winning_scale": c,
                                   "winning_sign_nullity": nullity})
                    return report
    return {**report, "status": "no verified word within the trial limits"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=128)
    parser.add_argument("--p", type=int, default=6394600193)
    parser.add_argument("--omega", type=int, default=2277866849)
    parser.add_argument("--fplll", default="fplll")
    parser.add_argument("--timeout", type=float, default=12)
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.fplll, args.timeout), indent=2))
