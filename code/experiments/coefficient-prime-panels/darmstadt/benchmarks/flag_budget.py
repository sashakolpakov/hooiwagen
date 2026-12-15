"""Count projected states passing two squared-grade tests; exact arithmetic only."""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = [(128, 8757825), (256, 31360003), (512, 59693656), (512, 274772303847),
         (1024, 115629375), (1024, 1098602858018)]


def strict_exponent(integer_bound):
    return (integer_bound - 1).bit_length() - 1 if integer_bound > 1 else None


def count(n, d, cap, index=1, det_squared=None):
    """index is [Z/P:eval(H)]. An optional exact det(pi I)^2 improves the volume bound."""
    if not 1 <= d <= n or d % 2 or cap < 1 or index < 1:
        raise ValueError("require 1 <= even d <= n, positive cap and image index")
    volume_squared = Fraction(index * index) if det_squared is None else Fraction(det_squared)
    if volume_squared <= 0:
        raise ValueError("projection determinant squared must be positive")
    record = dict(rank=n, suffix_rank=d, squared_cap=cap, image_index=index,
                  projection_covolume_squared_upper=str(volume_squared))
    if index == 1:
        bound = 3 * cap // (2 * (n + d))
        k = (math.isqrt(1 + 4 * bound) - 1) // 2
        assert 2*k*(k+1)*(n+d) <= 3*cap < 2*(k+1)*(k+2)*(n+d)
        survivors = ((2*k+1)**d + 3) // 4
        record.update(cube_radius=k, cube_signed_classes_gt_power_of_two=strict_exponent(survivors))

    # Machin's identity. Four terms of arctan(1/5) end in a negative term;
    # one term of arctan(1/239) is an upper bound. Thus pi_lower < pi.
    pi_lower = 16 * sum(Fraction((-1)**i, (2*i+1)*5**(2*i+1)) for i in range(4)) - Fraction(4, 239)
    max_product, s = max((Fraction(n, s)**s, s) for s in range(1, d+1))
    # This also dominates the empty product when all weights are <= 1.
    assert max_product >= 1
    squared_lower = (pi_lower * cap / 4)**d / (math.factorial(d//2)**2 * max_product * volume_squared)
    floor_lower = math.isqrt(squared_lower.numerator // squared_lower.denominator)
    assert floor_lower**2 <= squared_lower < (floor_lower + 1)**2
    # The actual volume ratio is strictly greater than this rational-pi bound.
    record.update(product_maximizing_s=s,
                  volume_signed_classes_gt_power_of_two=strict_exponent(floor_lower + 1))
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=3, type=int, metavar=("RANK", "SUFFIX_RANK", "CAP"))
    parser.add_argument("--image-index", type=int, default=1)
    parser.add_argument("--det-squared", type=Fraction, help="a separately certified projection covolume squared")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    if args.case:
        print(json.dumps(count(*args.case, args.image_index, args.det_squared), indent=2))
    else:
        if args.image_index != 1 or args.det_squared is not None:
            parser.error("Use --case with nondefault lattice parameters")
        cases = [count(n, n//2, cap) for n, cap in CASES]
        assert cases == json.loads((HERE/'block-sections.json').read_text())['projected_state_budgets']
        print(json.dumps(cases, indent=2))


if __name__ == "__main__":
    main()
