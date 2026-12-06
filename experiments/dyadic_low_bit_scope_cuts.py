"""Project dyadic quotient constraints before naming a physical word."""

from itertools import combinations, product
from math import comb, isqrt

from coarse_quotient_kernel import centered_residues
from congruence_dither_anchors import SplitBall, dot, energy
from dyadic_binomial_readout import DyadicRing, sigma
from dyadic_quotient_tower import hnf_kernel_basis, report
from flint import fmpz_mat


def project_basis(basis, n, bits):
    modulus = 1 << bits
    diagonal_slack = [[modulus * int(i == j) for j in range(n)] for i in range(n)]
    projected = fmpz_mat(basis.tolist() + diagonal_slack).hnf()
    lattice = fmpz_mat(projected.tolist()[:n])
    inclusion = modulus * lattice.inv()
    assert all(value.q == 1 for row in inclusion.tolist() for value in row)
    upper = fmpz_mat(
        [[int(value) for value in row] for row in inclusion.tolist()]
    ).hnf()
    return lattice.tolist(), [int(upper[j, j]) for j in range(n)]


def low_bit_image(n, reports, bits):
    """Integral preimage and coordinate box of its smaller modular image."""
    return project_basis(hnf_kernel_basis(n, reports), n, bits)


def partial_image(n, exponent, order, quotient, bits):
    ring = DyadicRing(n, (order + n - 1) // n)
    power = pow(5, exponent, 2 * n)
    moduli = [1 << max(0, (order - j + n - 1) // n) for j in range(n)]
    columns = []
    for u in range(n):
        word = tuple(int(j == u) for j in range(n))
        error = ring.subtract(sigma(word, power), ring.multiply(quotient, word))
        columns.append(
            [dot(row, error[j:]) % moduli[j] for j, row in enumerate(ring.change)]
        )
    columns.extend(
        [modulus * int(i == j) for j in range(n)] for i, modulus in enumerate(moduli)
    )
    hnf, transform = fmpz_mat(columns).hnf(transform=True)
    assert not any(value for row in hnf.tolist()[n:] for value in row)
    basis = fmpz_mat([row[:n] for row in transform.tolist()[n:]])
    return project_basis(basis, n, bits)


def all_images(n, reports, bits):
    modulus = 1 << bits
    basis, diagonal = low_bit_image(n, reports, bits)
    return {
        tuple(value % modulus for value in word)
        for word in centered_residues(basis, diagonal, modulus)
    }


def scopes_with_forbidden_pattern(code, n, width):
    forbidden = {}
    for subset in combinations(range(n), width):
        projected = {tuple(word[i] for i in subset) for word in code}
        forbidden[subset] = next(
            pattern
            for pattern in product((0, 1), repeat=width)
            if pattern not in projected
        )
    return forbidden


def extend_binary_prefixes(n, forbidden):
    by_end = [[] for _ in range(n)]
    for indices, pattern in forbidden.items():
        by_end[indices[-1]].append((indices, pattern))
    prefixes = [()]
    widths = []
    for j, checks in enumerate(by_end):
        following = []
        for prefix in prefixes:
            for bit in (0, 1):
                word = (*prefix, bit)
                if all(
                    tuple(word[i] for i in indices) != pattern
                    for indices, pattern in checks
                ):
                    following.append(word)
        prefixes = following
        widths.append(len(prefixes))
    return set(prefixes), widths


def projected_size_controls():
    carried = 0
    for n in (8, 16, 32):
        ring = DyadicRing(n, 5)
        for d in (1 << j for j in range((n // 2).bit_length() - 1)):
            relative_degree = n // (2 * d)
            for t, low_bits in product(
                (0, 1, relative_degree - 1, relative_degree, n - 1), (1, 2)
            ):
                depth = low_bits + 1
                source = ring.multiply((1, 2) + (0,) * (n - 2), ring.pi_powers[t])
                _, diagonal = low_bit_image(n, [report(source, d, depth)], low_bits)
                assert (
                    sum(value.bit_length() - 1 for value in diagonal)
                    == 2 * d * low_bits
                )
                carried += 1
    print(f"{carried} exact finite projected-image sizes, including nonunit sources")


def partial_precision_controls():
    cases = 0
    for n in (8, 16, 32):
        source = (1, 2) + (0,) * (n - 2)
        for c in range((n // 2).bit_length() - 1):
            d = 1 << c
            degree, relative = 2 * d, n // (2 * d)
            cycles = [
                (1 << min(j - 1, c + 1), 1 << max(0, 2 + c - j))
                for j in range(1, relative.bit_length())
            ]
            for gap in range(degree + 1):
                order = n + relative * gap
                _, _, value = report(source, d, (order + n - 1) // n)
                _, diagonal = partial_image(n, d, order, value, 1)
                actual = sum(v.bit_length() - 1 for v in diagonal)
                expected = degree + sum(
                    amount * max(0, loss - gap) for amount, loss in cycles
                )
                assert actual == expected
                cases += 1
    print(f"{cases} exact partial-uniformizer controls")


def native_control():
    for prime, omega, cap, depth in ((881, 767, 7, 2), (337, 191, 6, 2)):
        n = 8
        weights = [pow(omega, j, prime) for j in range(n)]
        checked = {
            word for word in SplitBall(prime, weights, cap).fiber(0, cap) if any(word)
        }
        target = min(checked, key=lambda word: (energy(word), word))
        assert energy(target) == cap
        code = all_images(n, [report(target, 1, depth)], 1)
        full_bits = (2 * isqrt(cap)).bit_length()
        basis, diagonal = low_bit_image(
            n, [report(target, 1, full_bits + 1)], full_bits
        )
        lifted = {
            word
            for word in centered_residues(basis, diagonal, 1 << full_bits)
            if any(word) and energy(word) <= cap and dot(word, weights) % prime == 0
        }
        assert target in lifted and lifted <= checked
        assert all(energy(word) == cap for word in lifted)
        assert len(code) == 4
        forbidden = scopes_with_forbidden_pattern(code, n, 3)
        surviving, widths = extend_binary_prefixes(n, forbidden)
        minimum_parity = tuple(value % 2 for value in target)
        assert code <= surviving and minimum_parity in surviving
        assert all(
            count <= sum(comb(j + 1, s) for s in range(min(2, j + 1) + 1))
            for j, count in enumerate(widths)
        )
        original_candidates = [
            word for word in checked if tuple(value % 2 for value in word) in code
        ]
        assert target in original_candidates and len(original_candidates) <= 2 * len(
            code
        )
        if prime == 881:
            _, _, value = report(target, 1, 2)
            partial_basis, partial_diagonal = partial_image(n, 1, 12, value, 1)
            partial = {
                tuple(x % 2 for x in word)
                for word in centered_residues(partial_basis, partial_diagonal, 2)
            }
            assert len(partial) == 8 and code <= partial
            quartet_tests = scopes_with_forbidden_pattern(partial, n, 4)
            assert len(quartet_tests) == comb(n, 4)
            print(
                f"native p={prime} order=12 parity_image={len(partial)} all_quartets={len(quartet_tests)}"
            )
        print(
            f"native p={prime} depth={depth} parity_image={len(code)} all_triples={len(forbidden)} "
            f"prefix_widths={widths} checked_native_words={len(original_candidates)} "
            f"full_image={4**full_bits} original_lifts={len(lifted)}"
        )


def fractional_precision_controls():
    cases = 0
    for n in (8, 16, 32):
        ring = DyadicRing(n, 3)
        unit = (1, 2) + (0,) * (n - 2)
        for c in range((n // 2).bit_length() - 1):
            d = 1 << c
            degree, relative = 2 * d, n // (2 * d)
            for t in range(relative):
                source = ring.multiply(unit, ring.pi_powers[t])
                _, _, quotient = report(source, d, 2)
                margin = degree - int(t == relative // 2)
                for gap in (margin - 1, margin):
                    _, diagonal = partial_image(n, d, n + relative * gap, quotient, 1)
                    actual = sum(value.bit_length() - 1 for value in diagonal)
                    assert (actual == degree) == (gap == margin)
                    cases += 1
    print(f"{cases} exact sharp fractional-precision controls")


if __name__ == "__main__":
    projected_size_controls()
    partial_precision_controls()
    fractional_precision_controls()
    native_control()
