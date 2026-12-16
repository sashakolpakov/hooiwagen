"""Verify the split-prime kernel and unit-stride density on the two rank-512 inputs."""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from time import perf_counter, process_time

from flint import fmpq_poly, fmpz_poly
from inputs import load_inputs, require


N = 512
HALF_WIDTH = 1 << 1069
PROTH_WITNESSES = ((40631, 537, 3), (55525, 428, 3))
RADIAL_SHA = "ab57f0935e6762b47a310284fc1350367e69bf849960b2cbde29e1f304c5dafd"


def split_prime(seed):
    odd, exponent, witness = PROTH_WITNESSES[seed]
    power = 1 << exponent
    prime = odd * power + 1
    require(0 < odd < power and odd % 2 == 1, "invalid Proth parameters")
    require(pow(witness, (prime - 1) // 2, prime) == prime - 1,
            "primality witness failed")
    root = pow(witness, (prime - 1) // (2 * N), prime)
    require(pow(root, N, prime) == prime - 1, "split root differs")
    return prime, root


def totient_ratio_upper(modulus):
    primes = []
    primorial = 1
    ratio = Fraction(1)
    candidate = 2
    while True:
        if all(candidate % p for p in primes if p * p <= candidate):
            if primorial * candidate > modulus:
                return len(primes), ratio
            primorial *= candidate
            ratio *= Fraction(candidate, candidate - 1)
            primes.append(candidate)
        candidate += 1


def ceil_sqrt(value):
    return 1 + math.isqrt(value - 1)


def certify(case, upper):
    seed, index, board = case["seed"], case["P"], case["board"]
    x, y = (fmpz_poly(case[name]) for name in ("x", "y"))
    modulus_poly = fmpz_poly([1] + [0] * (N - 1) + [1])
    x_norm = abs(int(modulus_poly.resultant(x)))
    period, remainder = divmod(x_norm, index)
    require(not remainder and period > 1, "base principal index differs")

    rational_modulus = fmpq_poly(modulus_poly)
    gcd_poly, x_inverse, _ = fmpq_poly(x).xgcd(rational_modulus)
    ratio = fmpq_poly(y) * x_inverse % rational_modulus
    require(gcd_poly == 1 and ratio.denom() == period, "partner order differs")
    require(x * ratio.numer() % modulus_poly == period * y, "partner lift differs")

    prime, root = split_prime(seed)
    require(math.gcd(x_norm, prime) == 1 and int(x(root)) % prime != 0,
            "period evaluation is not a unit")
    require(int(y(root)) % prime != 0, "partner fails the split-prime test")
    require(prime * x_norm > (4 * board) ** (N // 2), "kernel norm bound failed")
    modulus = period * prime

    diameter = 2 * ceil_sqrt(4 * board) + ceil_sqrt(N * upper)
    half_n = N // 2
    population = (22 * diameter**2) ** half_n // (28**half_n * math.factorial(half_n) * index)
    factor_count, totient_ratio = totient_ratio_upper(modulus)
    failure = Fraction(population * 2 * HALF_WIDTH, modulus) * totient_ratio
    require(2 * HALF_WIDTH < modulus and failure < Fraction(1, 1 << 128),
            "whole-window stride-density bound failed")
    require(population.bit_length() == 3919 and modulus.bit_length() == 5121,
            "published population or quotient size differs")
    require(factor_count == 506 and totient_ratio < Fraction(14625, 1000),
            "totient bound differs")
    return dict(seed=seed, board=board, radial_upper=upper, prime_bits=prime.bit_length(),
                base_index_bits=period.bit_length(), quotient_bits=modulus.bit_length(),
                population_bits=population.bit_length(), maximum_prime_factors=factor_count,
                halfwidth_power=1069,
                failure_in_units_of_2_to_minus_128_upper_thousandths=math.ceil(failure * (1 << 128) * 1000))


def main():
    cpu, wall = process_time(), perf_counter()
    benchmarks = Path(__file__).resolve().parent.parent
    raw = (benchmarks / "cumulative-packing" / "volume_radial.json").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == RADIAL_SHA, "radial receipt checksum differs")
    upper = json.loads(raw)["512"]["ceilings"]
    for case in load_inputs(benchmarks):
        print(json.dumps(certify(case, upper[case["seed"]]), sort_keys=True))
    print(f"Verification including shared inputs: {process_time()-cpu:.3f} CPU s, "
          f"{perf_counter()-wall:.3f} wall s")


if __name__ == "__main__":
    main()
