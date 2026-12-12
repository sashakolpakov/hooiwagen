"""Select a Gaussian terminal label attained by a shortest native word.

The inputs are a dyadic degree n >= 4, a split prime p, and a root omega
of order 2n modulo p. The orbit join returns a word as well as its label.
The table method keeps one label per residue and exact energy.
"""

import argparse
import json
import sys
from dataclasses import asdict, dataclass
from math import isqrt
from operator import index

if __package__:
    from .extension_fiber_pricing import prime64
    from .gaussian_terminal import gaussian_target
else:
    from extension_fiber_pricing import prime64
    from gaussian_terminal import gaussian_target


@dataclass(frozen=True)
class SelectionResult:
    optimum: int
    target: tuple[int, int]
    k: int
    witness: tuple[int, ...] | None
    build_count: int
    query_count: int
    match_count: int


def _parameters(n, p, omega):
    n, p, omega = index(n), index(p), index(omega)
    if n < 4 or n & (n - 1):
        raise ValueError("the degree must be a power of two >= 4")
    if p <= 2 or (p - 1) % (2 * n):
        raise ValueError("expected a split prime congruent to 1 modulo 2n")
    # Above the deterministic 64-bit test's range, primality is an input promise.
    if p < 1 << 64 and not prime64(p):
        raise ValueError("the modulus must be prime")
    omega %= p
    if pow(omega, n, p) != p - 1:
        raise ValueError("the root must have order exactly 2n modulo p")
    return n, p, omega


def _anchored_words(weights, p, cap):
    """Stream each sparse word of energy <= cap with positive coefficient at 0."""
    def extensions(residue, word, remaining):
        for pos in range(word[-1][0] + 1, len(weights)):
            for magnitude in range(1, isqrt(remaining) + 1):
                for digit in (-magnitude, magnitude):
                    next_residue = (residue + digit * weights[pos]) % p
                    yield next_residue, word + ((pos, digit),), remaining - digit * digit

    for first in range(1, isqrt(cap) + 1):
        root = (first % p, ((0, first),), cap - first * first)
        stack = [iter((root,))]
        while stack:
            node = next(stack[-1], None)
            if node is None:
                stack.pop()
                continue
            residue, word, remaining = node
            yield residue, word
            if remaining and word[-1][0] + 1 < len(weights):
                stack.append(extensions(residue, word, remaining))


def _rotated_difference(n, first, second, shift):
    """Return the sparse coefficients of first - X^shift second modulo X^n+1."""
    values = dict(first)
    for pos, coefficient in second:
        turns, output = divmod(pos + shift, n)
        signed = -coefficient if turns % 2 else coefficient
        values[output] = values.get(output, 0) - signed
    return values


def select_orbit(n, p, omega):
    """Return an exact optimum via signed rotations, testing successive energy caps.

    Counts include every cap. Build and query count the anchored words visited
    on their respective sides. Match counts every checked representation,
    including cancellations and direct tests of a query with zero residue.
    """
    n, p, omega = _parameters(n, p, omega)
    weights = tuple(pow(omega, j, p) for j in range(n))
    root_logs = {pow(omega, j, p): j for j in range(2 * n)}
    builds = queries = matches = 0
    cap = 1
    while True:
        buckets = {}
        for residue, word in _anchored_words(weights, p, cap // 2):
            builds += 1
            if residue:
                key = pow(residue, 2 * n, p)
                buckets.setdefault(key, []).append((pow(residue, -1, p), word))

        for residue, word in _anchored_words(weights, p, (cap + 1) // 2):
            queries += 1
            if residue:
                # Equal powers mean that the ratio is one of the 2n roots.
                candidates = buckets.get(pow(residue, 2 * n, p), ())
            else:
                # This word already satisfies the congruence on its own.
                candidates = ((0, ()),)
            for inverse, other in candidates:
                matches += 1
                shift = root_logs[residue * inverse % p] if residue else 0
                values = _rotated_difference(n, word, other, shift)
                energy = sum(value * value for value in values.values())
                if 0 < energy <= cap:
                    witness = tuple(values.get(j, 0) for j in range(n))
                    if energy != cap or sum(a * b for a, b in zip(witness, weights)) % p:
                        raise ArithmeticError("orbit join produced an inconsistent witness")
                    k, target = gaussian_target(p, omega, witness)
                    return SelectionResult(energy, target, k, witness, builds, queries, matches)
        cap += 1


def select_table(n, p, omega):
    """Return an exact optimum via additive residue tables, using doubled caps.

    Build counts signed residue transitions actually attempted. Query counts
    shell-zero lookups. Match counts attempted transitions to existing entries.
    All three counts include rebuilt tables from earlier caps.
    """
    n, p, omega = _parameters(n, p, omega)
    columns = []
    for j in range(n):
        unit = [0] * n
        unit[j] = 1
        k, target = gaussian_target(p, omega, unit)
        columns.append((pow(omega, j, p), target))

    builds = queries = matches = 0
    cap = 1
    while True:
        layers = [{0: (0, 0)}] + [{} for _ in range(cap)]
        for weight, (real, imag) in columns:
            # Descending energies ensure all sources precede this coordinate.
            for energy in range(cap, 0, -1):
                destination = layers[energy]
                if len(destination) == p:
                    continue
                for magnitude in range(1, isqrt(energy) + 1):
                    source = layers[energy - magnitude * magnitude]
                    for digit in (-magnitude, magnitude):
                        offset = digit * weight
                        builds += len(source)
                        previous_size = len(destination)
                        for residue, (a, b) in source.items():
                            next_residue = (residue + offset) % p
                            if next_residue not in destination:
                                destination[next_residue] = (a + digit * real, b + digit * imag)
                        matches += len(source) - (len(destination) - previous_size)
        for energy in range(1, cap + 1):
            queries += 1
            if 0 in layers[energy]:
                target = layers[energy][0]
                if (target[0] + pow(omega, n // 2, p) * target[1]) % p:
                    raise ArithmeticError("table target failed the terminal residue check")
                return SelectionResult(energy, target, k, None, builds, queries, matches)
        cap *= 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("p", type=int)
    parser.add_argument("omega", type=int)
    parser.add_argument("--method", choices=("orbit", "table"), default="orbit")
    args = parser.parse_args()
    select = select_orbit if args.method == "orbit" else select_table
    try:
        result = select(args.n, args.p, args.omega)
    except ValueError as error:
        parser.error(str(error))
    # Terminal labels may exceed the interpreter's default decimal output limit.
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    print(json.dumps(asdict(result)))


if __name__ == "__main__":
    main()
