"""Replay the two fixed-radius tree comparisons from certified geometry."""
import argparse
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx


DIRECTORY = Path(__file__).resolve().parent
GEOMETRY = [
    "19af1d3af3d6d397012a57eeac34c1393bd3640faaf84fbdfc2a0ca545ab5f08",
    "b0671d7714683dc05fb0d57519e36f5113b061c0c8488e92fdb8066bc16e6c6f",
]
ctx.prec = 192


def real(value):
    return arb(value.numerator) / value.denominator


def theta_upper(x):
    """Zero-shift theta with a geometric upper bound after the fifth term."""
    prefactor = arb(1)
    if x < 3:
        prefactor = (arb.pi() / x).sqrt()
        x = arb.pi() ** 2 / x
    terms = sum((-x * k * k).exp() for k in range(1, 6))
    tail = (-36 * x).exp() / (1 - (-13 * x).exp())
    return (prefactor * (1 + 2 * (terms + tail))).upper()


def theta_lower(x):
    """The minimum over shifts occurs at the half-integer."""
    if x < 1:
        y = arb.pi() ** 2 / x
        series = 1 + 2 * sum((-1) ** k * (-y * k * k).exp() for k in range(1, 6))
        return ((arb.pi() / x).sqrt() * series).lower()
    return (2 * sum((-x * (2 * k + 1) ** 2 / 4).exp() for k in range(18))).lower()


def upper_bits(fixture, pivots, weights):
    minimum = min(weights)
    block = fixture["block"]
    masses = fixture["fourier_uppers"]
    assert minimum > 0 and len(weights) == len(masses) == len(pivots) // block
    assert all(len(row) == len(pivots) // 2 and min(row) >= 0 for row in masses)
    peak = max(sum((w - minimum) * m for w, m in zip(weights, mode)) for mode in zip(*masses))
    charge = arb((minimum << 35) + peak) / 2**47
    prefactor = charge.exp()
    suffix = arb(1)
    nodes = arb(1)
    for i in reversed(range(len(pivots))):
        x = pivots[i] * weights[i // block] / (4096 * fixture["cap"])
        suffix *= theta_upper(x)
        nodes += suffix * prefactor
    result = int(nodes.log_base(2).upper().ceil().unique_fmpz())
    assert nodes < arb(2) ** result
    return result


def ordinary_lower_bits(fixture, pivots, inflation):
    rule = fixture["ordinary_annulus"]
    t, a, ell, b = [arb(v) / rule["parameter_scale"] for v in rule["taus"]]
    assert t > 0 and 0 < a < 1 and 0 < ell < 1 and b > 1
    assert 1 <= rule["depth"] <= len(pivots)
    middle, above, below = arb(1), arb(1), arb(1)
    for g in pivots[-rule["depth"]:]:
        x = t * g / fixture["cap"]
        middle *= theta_lower(x * inflation)
        above *= theta_upper(a * x)
        below *= theta_upper(b * x)
    remaining = middle - above * (-(1 - a) * t).exp() - below * ((b - 1) * t * ell).exp()
    assert remaining > 0
    nodes = remaining * (t * ell).exp()
    result = int(nodes.log_base(2).lower().floor().unique_fmpz())
    assert nodes >= arb(2) ** result
    return result


def verify(seed, hnf):
    data = (DIRECTORY / f"geometry-{seed}.json.gz").read_bytes()
    if hashlib.sha256(data).hexdigest() != GEOMETRY[seed]:
        raise ValueError("Geometry file does not match its pinned digest")
    f = json.loads(gzip.decompress(data))
    if hnf and hashlib.sha256(hnf.read_bytes()).hexdigest() != f["sha256"]["input"]:
        raise ValueError("Input does not match the pinned HNF")
    raw = [Fraction(m) * Fraction(2) ** e for m, e in f["pivots"]]
    assert f["rank"] == len(raw) == 1024 and f["seed"] == seed and min(raw) > 0
    determinant = int(f["determinant_hex"], 16)
    inflation = Fraction(determinant**2, math.prod(raw))
    assert 1 <= inflation < 1 + Fraction(1, 2**32)
    pivots = [real(v) for v in raw]
    ceilings = {name: upper_bits(f, pivots, w) for name, w in f["weights"].items()}
    floor = ordinary_lower_bits(f, pivots, real(inflation))
    return dict(seed=seed, squared_cap=f["cap"], ordinary_depth=f["ordinary_annulus"]["depth"],
                ordinary_lower_bits=floor, full_upper_bits=ceilings,
                ratio_lower_bits=floor - ceilings["all"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=[0, 1])
    parser.add_argument("--hnf", type=Path, help="also check the SHA-256 of this seed's input")
    args = parser.parse_args()
    if args.hnf and args.seed is None:
        parser.error("--hnf requires --seed")
    if not __debug__:
        parser.error("run with assertions enabled")
    seeds = (0, 1) if args.seed is None else (args.seed,)
    for seed in seeds:
        print(json.dumps(verify(seed, args.hnf), sort_keys=True))
