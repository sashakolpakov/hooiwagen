"""Consecutive-pair extraction from signed words with the same evaluation."""

from math import comb
from random import Random


def signed_slice(n, weight, random):
    word = [0] * n
    for i in random.sample(range(n), weight):
        word[i] = 2 * random.getrandbits(1) - 1
    return tuple(word)


def search(samples, evaluation, close, forbidden):
    """Return a verified difference, or None when the fixed budget expires."""
    pending = {}
    for word in samples:
        label = evaluation(word)
        if label not in pending:
            pending[label] = word
            continue
        first = pending.pop(label)
        if first == word or not close(first, word):
            continue
        difference = tuple(a-b for a, b in zip(first, word))
        if difference not in forbidden:
            assert evaluation(difference) == 0
            return difference
    return None


def main():
    # For the strict positive-dot relation, a pairwise nonpositive system
    # on a real d-dimensional sphere has at most 2d elements.
    n, p, weight = 16, 97, 5
    root = next(w for w in range(2, p) if pow(w, n, p) == p-1)
    powers = [pow(root, j, p) for j in range(n)]
    def evaluation(x):
        return sum(v*h for v, h in zip(x, powers)) % p

    def close(x, y):
        return sum(a*b for a, b in zip(x, y)) > 0

    random = Random(81721)
    forbidden = set()
    energies = []
    for _ in range(5):
        assert 2**weight * comb(n, weight) >= 4*p*(2*n)*(len(forbidden)+1)
        samples = (signed_slice(n, weight, random) for _ in range(8192))
        result = search(samples, evaluation, close, forbidden)
        assert result is not None and result not in forbidden
        energy = sum(v*v for v in result)
        assert 0 < energy < 2*weight and energy % 2 == 0
        energies.append(energy)
        forbidden.update((result, tuple(-v for v in result)))
    print(f"PASS: five pairs outside all previous signed differences, energies {energies}")


if __name__ == "__main__":
    main()
