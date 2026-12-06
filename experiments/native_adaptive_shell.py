"""Adaptive, zero-error pricing of a split-prime native Euclidean shell.

Run with python-flint and the sibling native_orbit_price.py and
native_moment_cuts.py. Supply a random generator to reproduce a trajectory.
"""
from collections import Counter
from dataclasses import dataclass
from math import isqrt
from random import Random, SystemRandom

from flint import fmpz_poly

from native_moment_cuts import Negacyclic
from native_orbit_price import centered, dot, first_in_band, physical_words


@dataclass
class Price:
    modulus: int
    multiplier: int
    row: tuple
    word: tuple | None
    residue: int | None
    outcome: str


@dataclass
class ShellDecision:
    status: str
    witness: tuple | None
    history: list[Price]
    work: Counter
    # For an orbit certificate this is the first column of
    # n*p^2*(k*w^2 I - B*sum_i A_i); otherwise it is absent.
    certificate_column: tuple | None = None


def adaptive_shell(n, prime, omega, energy, rng=None):
    """Decide whether a nonzero native coefficient word has squared norm exactly energy.

    The input degree is a power of two, prime is an odd prime, and omega has
    order 2*n modulo prime. The modular DP is pseudopolynomial in its modulus.
    """
    if n < 1 or n & (n - 1) or prime < 3 or prime % 2 == 0:
        raise ValueError("Expected power-of-two degree and odd prime modulus")
    if pow(omega, n, prime) != prime - 1:
        raise ValueError("The given element must have order twice the degree")
    if energy < 1:
        raise ValueError("Nonzero shell energy must be a positive integer")
    rng = SystemRandom() if rng is None else rng
    powers = tuple(pow(omega, j, prime) for j in range(n))
    width = isqrt(4 * energy - 1) + 1
    modulus = min(prime, 16 * (width + energy + 1))
    limit = 16 * (2 * n - 1).bit_length()
    failed = set()
    history = []
    work = Counter()
    ring = Negacyclic(n)
    weight = fmpz_poly([1])
    gram_sum = fmpz_poly([])
    denominator = 32 * n**2 * prime**2
    denominator_power = denominator**n
    while modulus < prime:
        while True:
            kappa = rng.randrange(1, prime)
            work["multiplier draws"] += 1
            if all(modulus * abs(centered(kappa * z, prime)) > prime * (width + energy)
                   for z in failed):
                break
            work["excluded multiplier draws"] += 1

        unrounded = tuple(modulus * centered(kappa * v, prime) for v in powers)
        bounds = tuple(divmod(a, prime) for a in unrounded)
        while True:
            # Conditional on the fixed accepted multiplier, each coordinate gets
            # fresh independent unbiased stochastic rounding, including on retries.
            row = tuple(lower + int(rng.randrange(prime) < remainder)
                        for lower, remainder in bounds)
            err = fmpz_poly([prime * y - a for y, a in zip(row, unrounded)])
            gram = ring.product(err, ring.adjoint(err))
            moment = ring.power(fmpz_poly([denominator]) + gram, n)
            next_trace = ring.trace_over_n(weight, moment)
            work["rounding gates"] += 1
            if 32 * next_trace <= 33 * weight[0] * denominator_power:
                break
            work["rejected roundings"] += 1

        word = first_in_band(row, energy, modulus, width, work)
        if word is not None:
            if dot(word, word) != energy or not any(word):
                raise ArithmeticError("Invalid physical word from the band pricer")
            residue = dot(word, powers) % prime
            if residue == 0:
                history.append(Price(modulus, kappa, row, word, residue, "verified YES"))
                return ShellDecision("YES", word, history, work)
            if residue in failed:
                raise ArithmeticError("A deterministically excluded residue reappeared")
            history.append(Price(modulus, kappa, row, word, residue, "foreign"))
            failed.add(residue)
            work["foreign replies"] += 1
            modulus = min(prime, 2 * modulus)
            continue

        weight = ring.product(weight, moment)
        assert weight[0] == next_trace
        content = int(weight.content())
        if content > 1:
            weight = fmpz_poly([v // content for v in weight.coeffs()])
        work["peak retained weight bits"] = max(
            work["peak retained weight bits"], max(int(v).bit_length() for v in weight.coeffs()))
        gram_sum += gram
        work["empty cuts"] += 1
        count = work["empty cuts"]
        difference = fmpz_poly([count * width**2 * n * prime**2]) - energy * gram_sum
        proved, method = ring.psd(difference)
        work["PSD checks"] += 1
        history.append(Price(modulus, kappa, row, None, None,
                             f"certified NO ({method})" if proved else "empty cut"))
        if proved:
            column = tuple(int(difference[j]) for j in range(n))
            return ShellDecision("NO", None, history, work, column)
        if count >= limit:
            raise ArithmeticError("The proved cutoff was reached without its PSD certificate")
        # The same modulus is reused after each empty price.

    work["exact modulus prices"] += 1
    word = first_in_band(powers, energy, prime, 0, work)
    if word is None:
        history.append(Price(prime, 1, powers, None, None, "exact NO"))
        return ShellDecision("NO", None, history, work)
    if dot(word, powers) % prime or dot(word, word) != energy or not any(word):
        raise ArithmeticError("Invalid physical word from the exact native price")
    history.append(Price(prime, 1, powers, word, 0, "exact YES"))
    return ShellDecision("YES", word, history, work)


def replay(n, prime, omega, energy, seed):
    """Check every priced answer against an independent physical enumeration."""
    powers = tuple(pow(omega, j, prime) for j in range(n))
    shell = [word for word, e in physical_words(n, energy) if e == energy]
    native = [word for word in shell if not dot(word, powers) % prime]
    decision = adaptive_shell(n, prime, omega, energy, Random(seed))
    assert decision.status == ("YES" if native else "NO")
    if decision.witness is not None:
        assert decision.witness in native
    width = isqrt(4 * energy - 1) + 1
    expected_q = min(prime, 16 * (width + energy + 1))
    failed = set()
    direct_column = [0] * n
    empty_count = 0
    for price in decision.history:
        assert price.modulus == expected_q
        band = 0 if price.modulus == prime else width
        first = next((word for word in shell
                      if abs(centered(dot(word, price.row), price.modulus)) <= band), None)
        assert first == price.word
        if price.modulus != prime:
            assert all(price.modulus * abs(centered(price.multiplier * z, prime))
                       > prime * (width + energy) for z in failed)
        if price.outcome == "foreign":
            assert price.residue not in failed and price.residue != 0
            failed.add(price.residue)
            expected_q = min(prime, 2 * expected_q)
        elif price.word is None and price.modulus != prime:
            empty_count += 1
            err = tuple(prime*y - price.modulus*centered(price.multiplier*a, prime)
                        for y,a in zip(price.row, powers))
            for _ in range(n):
                for j in range(n):
                    direct_column[j] += err[j]*err[0]
                err = (-err[-1],) + err[:-1]
    if decision.certificate_column is not None:
        signed_column = [-energy*v for v in direct_column]
        signed_column[0] += empty_count*width**2*n*prime**2
        assert tuple(signed_column) == decision.certificate_column
        assert Negacyclic(n).psd(fmpz_poly(signed_column))[0]

    print(f'n={n} p={prime} omega={omega} energy={energy} seed={seed} '
          f'physical={len(shell)} native={len(native)} answer={decision.status}')
    print('  prices', [(a.modulus, a.outcome, a.residue) for a in decision.history])
    print('  work', dict(decision.work))
    if decision.witness:
        print('  witness', decision.witness)
    return decision


if __name__ == "__main__":
    # The two fixed seeds exercise failed-residue feedback on both answer paths.
    negative = replay(8, 65537, 4, 2, 20261212)
    positive = replay(8, 65537, 4, 17, 20261208)
    interval = replay(64, 67073, 1266, 1, 20261204)
    exact = replay(4, 17, 2, 1, 20261204)
    assert negative.certificate_column and negative.work["foreign replies"] == 5
    assert negative.work["excluded multiplier draws"] == 2
    assert negative.work["sum DP moduli"] == 6048
    assert positive.work["foreign replies"] == 1 and positive.work["sum DP moduli"] == 1296
    assert interval.status == "NO" and interval.certificate_column
    assert positive.witness and not positive.work["exact modulus prices"]
    assert exact.work["exact modulus prices"] == 1
