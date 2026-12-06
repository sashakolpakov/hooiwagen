"""Check the simultaneous zero-window cover in the original angular coordinates."""

from itertools import combinations
from math import comb, isqrt


def signed_coefficient(power, index, n):
    """Coefficient at index of X**power in Z[X]/(X**n+1)."""
    quotient, remainder = divmod(power, n)
    return (-1 if quotient % 2 else 1) if remainder == index else 0


def physical_row(n, cap):
    t = 1 << isqrt(16 * cap).bit_length()
    digit_bound = 2 * isqrt(cap) * sum(t**j for j in range(4))
    upper = 1 << (4 * digit_bound).bit_length()
    basis_exponent = pow(5, n // 8, 2 * n)
    sign = -1 if basis_exponent >= n else 1
    middle_index = basis_exponent % n
    assert middle_index == n // 2 + 1

    def reading(site, index):
        value = 0
        for j in range(4):
            power = site - 1 - j
            value += (-t) ** j * (
                signed_coefficient(power, index, n)
                - signed_coefficient(-power, index, n)
            )
        return value

    return [upper * sign * reading(i, middle_index) - reading(i, 1) for i in range(n)]


def verify(n, cap, chosen):
    row = physical_row(n, cap)
    positions = {i for i, value in enumerate(row) if value}
    permitted = set(range(6)) | {n // 2 + j for j in range(6)}
    assert positions <= permitted and row[0] % 2
    count = n // 12
    covered_positions = set()
    for i in range(count):
        support = {(site - 6 * i) % n for site in positions}
        assert not (support & covered_positions)
        covered_positions.update(support)

    # A larger set of unspoiled checks contains one of the minimal masks.
    unspoiled = count - cap
    length = (chosen * count + unspoiled - 1) // unspoiled
    assert length <= count
    menu = set()
    for start in range(count):
        block = [(start + j) % count for j in range(length)]
        for indices in combinations(block, chosen):
            menu.add(tuple(sorted(indices)))

    tested = 0
    for good in combinations(range(count), unspoiled):
        assert any(candidate in menu for candidate in combinations(good, chosen))
        tested += 1
    assert tested == comb(count, unspoiled)
    print(f"n={n} B={cap} h={chosen} disjoint checks={count} "
          f"window count={len(menu)} minimal support masks checked={tested}")


if __name__ == "__main__":
    verify(64, 4, 1)
    verify(128, 7, 2)
    verify(256, 17, 3)
