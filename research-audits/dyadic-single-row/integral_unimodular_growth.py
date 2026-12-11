"""Certify the constants in INTEGRAL_UNIMODULAR_GROWTH.md, using python-flint.

The final subprocess runs the independent latitude certificate on the
remaining two-dimensional rectangle. All numerical inequalities use Arb.
"""

from pathlib import Path
import subprocess
import sys

from flint import arb, ctx


ctx.prec = 120


def ratio(a, b):
    return arb(a) / b


def xlogx(x):
    return x * x.log()


def entropy(x):
    return xlogx(1 + x) - xlogx(x)


def range_checks():
    pi = arb.pi()
    critical = 1 / (4 * pi)
    small, middle, cap = ratio(6, 100), ratio(75, 1000), ratio(79578, 10**6)
    ub = ratio(115, 100)
    assert cap > critical
    assert (1 + 1 / (2 * critical)).log() > pi / 2
    assert pi > (1 + 1 / (2 * critical - small)).log()
    assert arb(5).log() > ratio(8, 5)
    assert (1 + pi).log() > (1 + ratio(8, 100) / ratio(1, 4)) / ratio(5, 4)
    assert 1 / (2 * cap) > (1 + 1 / (1 / pi - cap)).log()
    values = {
        "small minimum": pi * small + entropy(2 * critical - small) - ratio(1, 4),
        "middle near endpoint": entropy(middle),
        "middle far endpoint": entropy(1 / pi - middle) + (2 * pi * middle).log() / 2,
        "central exterior near endpoint": entropy(cap * (2 * ub - 1)) - ub.log() / 2,
        "central exterior far endpoint": entropy(1 / pi - cap) + (2 * pi * cap).log() / 2,
        "all large radii in the middle": (
            (1 + (2 * pi * cap).log()) / 2 + entropy(2 * critical - small) - ratio(1, 4)
        ),
        "large minimum": pi / 12,
    }
    for name, val in values.items():
        assert val < ratio(39514, 100000) * arb(2).log()
        print(f"{name}: {float(val):.10f} nats/dimension")


def cube_check():
    a = ratio(3433137, 10**8)
    c = 2 * a
    log2 = arb(2).log()
    pi = arb.pi()
    sign_entropy = -(xlogx(a) + xlogx(1 - a)) / log2 + a
    assert sign_entropy > ratio(1, 4)
    theta = 1 + 2 * (-pi).exp() / (1 - (-3 * pi).exp())
    exponents = (
        entropy(c),
        entropy(1 / pi - c) + (2 * pi * c).log() / 2,
        (1 + (2 * pi * c).log()) / 2 + theta.log(),
    )
    for exponent in exponents:
        assert exponent < ratio(367721, 10**6) * log2
    print(f"cube syndrome entropy: {sign_entropy}; growth bound: {max(exponents) / log2} bits")


def svp_costs(b, time_limit, space_limit):
    log2 = arb(2).log()
    assert ratio(1, 2) * ratio(4, 3).log() / log2 < b < ratio(1, 2)
    w = ((2 * b - 2) * log2).exp()
    time = -(1 - w).log() / (2 * log2)
    space = (1 + w).log() / (2 * log2)
    assert time < time_limit and space < space_limit
    print(f"HHKL b={float(b):.6f}, time {time}, space {space}")


if __name__ == "__main__":
    range_checks()
    cube_check()
    svp_costs(ratio(39514, 10**5), ratio(408467, 10**6), ratio(259194, 10**6))
    svp_costs(ratio(367721, 10**6), ratio(388261, 10**6), ratio(251027, 10**6))
    sys.stdout.flush()
    root = Path(__file__).resolve().parents[2]
    subprocess.run([sys.executable, str(root / "experiments/unimodular_growth_latitudes.py")],
                   check=True)
