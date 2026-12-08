"""Exhaust the four Gaussian tracks in the worked prime-quotient example."""

from fractions import Fraction
from math import isqrt


def center(residue: int, prime: int) -> int:
    return (residue + prime // 2) % prime - prime // 2


def check() -> None:
    # U = [[1,1],[1,-1]], H = [[h,-i],[1,h]], C = U Z[i]^2.
    # A = [U; I] (UH)^-1, so A U e1 = [h-1,h+1,h,-1]/(h^2+i).
    h = 16
    prime = h**4 + 1
    assert all(prime % j for j in range(2, isqrt(prime) + 1))
    ratio = h**2
    assert ratio**2 % prime == prime - 1
    steps = [(c * h**2) % prime for c in (h - 1, h + 1, h, -1)]
    assert all(steps)

    first = None
    winners = []
    decoded = set()
    least_outside = None
    plane_labels = 0
    for label in range(1, prime):
        v = [(center(label * c, prime), center(label * c * ratio, prime))
             for c in steps]
        energy = sum(a*a + b*b for a, b in v)
        (a, b), (c, d) = v[2:]
        in_plane = v[:2] == [(a + c, b + d), (a - c, b - d)]
        if not in_plane:
            least_outside = energy if least_outside is None else min(least_outside, energy)
        else:
            plane_labels += 1
            # On the plane H(v_3,v_4) is the integral coefficient word before U.
            raw = (h*a + d, h*b - c, a + h*c, b + h*d)
            assert all(t % prime == 0 for t in raw)

        if first is None or energy < first:
            first = energy
            winners = []
            decoded = set()
        if energy == first:
            winners.append(label)
            if in_plane:
                decoded.add(tuple(t // prime for t in raw))

    # U*U = 2I. The eight signed coefficient axes before U form the full
    # source first shell. Check the decoded set and rule out off-plane ties.
    source_axes = {tuple(sign if j == axis else 0 for j in range(4))
                   for axis in range(4) for sign in (-1, 1)}
    assert len(winners) == len(source_axes) and decoded == source_axes
    assert Fraction(first, prime**2) == Fraction(3 * (h*h + 1), prime)
    assert first < least_outside < prime**2
    # det(A* A)=9/(4p). Every nonzero three-row minor with the last
    # column integral has squared magnitude >=1/(4p).
    assert 9 * least_outside >= prime**2 and 9 * first < prime**2
    print(f"prime={prime}  tracks=4  ratio={ratio}  steps={steps}")
    print(f"labels_checked={prime-1}  centered_on_plane={plane_labels}")
    print(f"output_minimum={Fraction(first, prime**2)}  labels={winners}")
    print(f"least_centered_off_plane={Fraction(least_outside, prime**2)}")
    print(f"decoded_source_minimum=2  verified_source_words={len(decoded)}")


if __name__ == "__main__":
    check()
