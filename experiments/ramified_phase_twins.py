"""Enumerate a fractional ideal's two unit-shell orbits and their ramified congruences."""

from collections import Counter


degree, prime, omega = 16, 97, 19


def rotate(x):
    return (-x[-1],) + x[:-1]


def root_orbit(x):
    words = []
    for _ in range(2 * degree):
        words.append(x)
        x = rotate(x)
    return words


def centered(t):
    return (t + prime // 2) % prime - prime // 2


def norm_two_valuation(x):
    """v_(1-zeta)(x); exact division in the ordinary power basis while possible."""
    count = 0
    while sum(x) % 2 == 0:
        # (1-X)y=x gives x[0]=y[0]+y[-1], x[k]=y[k]-y[k-1].
        partial = (x[0] - sum(x[1:])) // 2
        y = [partial]
        for digit in x[1:]:
            y.append(y[-1] + digit)
        assert tuple(a - b for a, b in zip(y, rotate(tuple(y)))) == x
        x = tuple(y)
        count += 1
    return count


def main():
    residues = tuple(pow(omega, j, prime) for j in range(degree))
    assert pow(omega, degree, prime) == prime - 1
    rows = [tuple(centered(t * r) for r in residues) for t in range(1, prime)]
    lengths = [sum(a * a for a in row) for row in rows]
    assert min(lengths) == prime**2
    shell = {row for row, sq in zip(rows, lengths) if sq == prime**2}
    u = rows[3]
    assert set(root_orbit(u)) == shell and len(shell) == 2 * degree
    for row in shell:
        for j, shifted in enumerate(root_orbit(row)[:degree]):
            assert sum(a * b for a, b in zip(row, shifted)) == (prime**2 if j == 0 else 0)
    phase_depths = [
        norm_two_valuation((row[0] - prime,) + row[1:])
        for row in root_orbit(u)
    ]
    assert max(phase_depths) == 6
    assert Counter(phase_depths) == {1: 16, 2: 8, 4: 4, 6: 4}
    print(f"{len(rows)} nonintegral cosets; minimum numerator squared {min(lengths)}")
    print(f"{2 * degree} integral roots and {len(shell)} fractional minima; all xx*=1")
    print(f"v_(1-zeta)(zeta^j*u-1): {dict(sorted(Counter(phase_depths).items()))}")
    print("Fractional numerator for t=4:", u)


if __name__ == "__main__":
    main()
