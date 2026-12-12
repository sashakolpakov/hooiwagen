"""Exact, dimension-independent certificate for the band form in FULL_DEGREE_PHASE_PAIR.md."""
from itertools import product

BAND = (67, 34, 9, -26, -33, -30, -8, 4, 12, 8, 4)
FILTER = (4, 4, 4, -2, -4, -9, -4, -2, 4, 4, 4)
RADIUS = len(BAND) - 1


def gram_certificate():
    """Prove 4q(x) = 51 ||x||² + ||FILTER*x||² by integer autocorrelations."""
    for j, entry in enumerate(BAND):
        autocorrelation = sum(a * b for a, b in zip(FILTER, FILTER[j:]))
        assert 4 * entry == autocorrelation + 51 * (j == 0)


def cluster_certificate():
    """Check connected shapes, translating leftmost entry to zero with sign +."""
    count = 0
    winners = []
    minimum_by_size = []
    for size in range(1, 5):
        least = None
        for gaps in product(range(1, RADIUS + 1), repeat=size-1):
            positions = [0]
            for gap in gaps:
                positions.append(positions[-1] + gap)
            for tail in product((-1, 1), repeat=size-1):
                count += 1
                signs = (1,) + tail
                energy = size * BAND[0]
                for i, left in enumerate(positions):
                    for j in range(i+1, size):
                        lag = positions[j] - left
                        if lag <= RADIUS:
                            energy += 2 * signs[i] * signs[j] * BAND[lag]
                least = energy if least is None else min(least, energy)
                if energy <= 66:
                    winners.append((energy, tuple(positions), signs))
        minimum_by_size.append(least)
    assert set(winners) == {(63, (0, 1, 3), (1, -1, 1)),
                            (63, (0, 2, 3), (1, -1, 1)),
                            (66, (0, 1), (1, -1))}
    assert 4 * BAND[0] > 66
    return count, minimum_by_size, sorted(winners)


if __name__ == '__main__':
    gram_certificate()
    print('Integer sum-of-squares identity verified at every lag.')
    print('Connected clusters, minima by size, all shapes through 66:', cluster_certificate())
