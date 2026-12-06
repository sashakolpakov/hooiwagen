"""Price all completions of three signed rotations of native reduced rows."""
from argparse import ArgumentParser
from collections import Counter

import numpy as np

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def rotate_rows(rows):
    shifted = np.roll(rows, 1, axis=1)
    shifted[:, 0] *= -1
    return shifted


def run(n, prime, root):
    if pow(root, n, prime) != prime-1 or n < 2 or n & (n-1):
        raise ValueError('Expected a dyadic root with omega^n = -1.')
    native = reduce_rows(native_basis(n, prime, root), .99)
    assert all(evaluate(row, root, prime) == 0 for row in native)
    # Every three-term energy fits in the chosen integer type.
    cap = 9 * max(map(energy, native))
    dtype = np.int32 if cap < 2**30 else (np.int64 if cap < 2**62 else object)
    rows = np.array(native, dtype=dtype)
    rotations = [rows]
    for _ in range(1, 2*n):
        rotations.append(rotate_rows(rotations[-1]))
    vectors = np.concatenate(rotations)
    gram = vectors @ vectors.T
    norms = gram.diagonal().copy()
    pairs = norms[:, None] + norms + 2*gram
    single = min(map(energy, native))
    pair = int(np.min(pairs[pairs > 0]))
    best_by_anchor = []
    by_pair = Counter()
    by_triple = Counter()
    first_words = []
    # A common signed rotation makes the first row unrotated.
    for i in range(n):
        scores = pairs + norms[i] + 2*(gram[i] + gram[i][:, None])
        scores[scores == 0] = cap+1
        per_pair = scores.min(axis=1)
        value = int(per_pair.min())
        best_by_anchor.append(value)
        by_pair.update(int(x) for x in per_pair)
        by_triple[value] += int(np.count_nonzero(scores == value))
        j, k = np.unravel_index(int(scores.argmin()), scores.shape)
        word = tuple(int(x) for x in vectors[i]+vectors[j]+vectors[k])
        assert energy(word) == value and evaluate(word, root, prime) == 0
        first_words.append(word)
    attained = min(best_by_anchor)
    return dict(basis_min=single, two_row_min=pair, three_row_min=attained,
                raw_good=by_triple[attained], raw_total=n*len(vectors)**2,
                completed_pair_good=by_pair[attained], pairs=n*len(vectors),
                completed_anchor_good=best_by_anchor.count(attained), anchors=n,
                distinct_canonical_outputs=len(set(first_words)),
                canonical_ground_word=first_words[best_by_anchor.index(attained)])


if __name__ == '__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--dimension', type=int, default=32)
    cli.add_argument('--prime', type=int, default=79228162514264337593544297601)
    cli.add_argument('--root', type=int, default=10036722331269305444635444603)
    args = cli.parse_args()
    print(run(args.dimension, args.prime, args.root))
