"""Check fixed-boundary two-stream pricing against complete physical balls."""

from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path


def load_scalar():
    path = Path(__file__).resolve().parents[3] / "manuscript/power-gadget/decode.py"
    spec = spec_from_file_location("scalar_gadget_decode", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module._price_slice


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def check(t, a, b, xx, yy, targets, denominator):
    n = len(xx)
    g = [t**i for i in range(n)]
    norm = dot(g, g)
    mass = a*a + b*b
    weights = [a*i for i in g] + [b*i for i in g]
    c = dot(weights, xx + yy)
    alpha = [Fraction(dot(g, targets[i:i+n]), denominator) for i in (0, n)]
    correction = (c - a*alpha[0] - b*alpha[1]) / mass
    center = [alpha[0] + a*correction, alpha[1] + b*correction]
    # The chosen coefficients have b positive. Pick a solution by inversion.
    v0 = 0 if b == 1 else c * pow(a, -1, b) % b
    p = (v0, (c - a*v0)//b)
    kstar = ((center[0]-p[0])*b - (center[1]-p[1])*a)/mass
    r2 = Fraction(1, 4) + Fraction(norm*(n-1)*(t+1)**2, 2*mass)
    span = isqrt(r2.numerator // r2.denominator) + 2
    nearest = round(kstar)
    scalar = load_scalar()
    best = None
    ties = layers = 0
    for k in range(nearest-span, nearest+span+1):
        if (k-kstar)**2 > r2:
            continue
        layers += 1
        cost, count = 0, 1
        for i, v in enumerate((p[0]+k*b, p[1]-k*a)):
            nums = targets[n*i:n*i+n]
            if n == 1:
                score, mult = (denominator*v-nums[0])**2, 1
            else:
                _, score, mult, _ = scalar(t, v, g, norm, nums, denominator, dot(g, nums))
            cost += score
            count *= mult
        if best is None or cost < best:
            best, ties = cost, 0
        if cost == best:
            ties += count

    # Exhaust the sphere supplied by a known feasible witness. This reference
    # uses only the physical digit equation and never queries an equality layer.
    cap = sum((denominator*u-v)**2 for u, v in zip(xx+yy, targets))
    ref = {}
    def visit(i, rhs, left):
        if i == len(weights):
            if rhs == 0:
                ref[cap-left] = ref.get(cap-left, 0) + 1
            return
        rad = isqrt(left)
        lo = -((rad-targets[i])//denominator)
        hi = (rad+targets[i])//denominator
        for v in range(lo, hi+1):
            visit(i+1, rhs-weights[i]*v, left-(denominator*v-targets[i])**2)
    visit(0, c, cap)
    assert (best, ties) == (min(ref), ref[min(ref)])
    print(f"L={n} t={t} row=({a},{b}) c={c} cost={Fraction(best, denominator**2)} "
          f"ties={ties} candidate_totals={layers}")


if __name__ == "__main__":
    check(3, 1, 1, [0], [1], [1, 1], 2)
    check(2, -3, 2, [0, 1], [1, 0], [1, 1, 1, 1], 2)
    check(3, 4, 7, [1, -1], [1, 1], [2, -1, 1, 1], 3)
    check(2, 17, 16, [1, 0, 0, 0], [0, 0, 1, 0], [1]*8, 2)
    check(3, -83, 81, [1, -1, 1, 0], [1, 0, -1, 1], [1, -3, 2, 0, 3, 1, -3, 2], 3)
    check(31, 1, 31**4 + 2, [0, 0, -1, 1], [-1, 0, 0, 0], [0, 1, -2, 1, -2, 0, 1, 0], 2)
