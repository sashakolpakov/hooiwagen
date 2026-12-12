"""Audit the weighted global limit for posterior phase fitting."""

from collections import Counter
from fractions import Fraction

import numpy as np
from congruence_dither_anchors import ball, dot


def residue_table(n, root, prime, cap, exact):
    weights = tuple(pow(root, i, prime) for i in range(n))
    return Counter(
        dot(word, weights) % prime
        for grade, word in ball(n, cap)
        if grade == cap or not exact
    )


def convolution(left, right, prime):
    out = Counter()
    for a, a_count in left.items():
        for b, b_count in right.items():
            out[(a + b) % prime] += a_count * b_count
    return out


def posterior_labels(prime):
    """Two conditional split policies with unrelated bins and references."""
    for h in range(prime):
        arc = 3 * h // prime
        shift = (17 * h + 9 * arc) % prime
        yield arc, int(shift >= prime // 2) if arc != 1 else int(h % 3 == 0)


def fit(prime, signal, spectral, selected_score=None):
    mass = sum(spectral.values())
    frequencies = np.arange(prime)
    all_labels = tuple(posterior_labels(prime))
    labels = sorted(set(all_labels))
    residual = np.zeros(prime)
    dimension = 0
    for j, label in enumerate(labels):
        hs = np.array([h for h in range(prime) if all_labels[h] == label])
        weights = np.array([spectral[h] / mass for h in hs])
        phase = np.exp(2j * np.pi * np.outer(hs, frequencies) / prime)
        work = np.sqrt(weights)[:, None] * phase
        references = [0, 11 + 9 * j, 17 + 5 * j]
        if selected_score is not None:
            references.append(selected_score)
        references = sorted(set(references))
        basis, triangle = np.linalg.qr(work[:, references], mode="reduced")
        assert np.min(np.abs(np.diag(triangle))) > 1e-6
        leftover = work - basis @ (basis.conj().T @ work)
        residual += np.sum(np.abs(leftover) ** 2, axis=0)
        dimension += len(references)
    signal_total = sum(signal.values())
    score_l2 = Fraction(sum(w * w for w in signal.values()), signal_total**2)
    spectral_l2 = Fraction(sum(w * w for w in spectral.values()), mass**2)
    lower = max(0, 1 - np.sqrt(float(prime * dimension * score_l2 * spectral_l2)))
    measured = sum(weight * residual[s] for s, weight in signal.items()) / signal_total
    assert measured >= lower - 1e-10
    return dimension, measured, lower, residual


def run():
    n, prime, root, grade = 8, 337, 191, 6
    assert pow(root, n, prime) == prime - 1
    assert residue_table(n, root, prime, grade - 1, exact=False)[0] == 1
    signal = residue_table(n, root, prime, grade, exact=True)
    light = residue_table(n, root, prime, grade // 2, exact=False)
    assert signal[0] == 16
    spectral = Counter({0: 1})
    for slope in (1, 19, 73):
        spectral = convolution(
            spectral, {(slope * h) % prime: w for h, w in light.items()}, prime
        )
    chosen = max((h for h in signal if h), key=signal.__getitem__)
    before = fit(prime, signal, spectral)
    after = fit(prime, signal, spectral, selected_score=chosen)
    assert before[3][chosen] > 0.5 and after[3][chosen] < 1e-25
    assert after[1] > 0.8
    print("Actual grade", sum(signal.values()), "words", len(signal), "score labels")
    print("Light ball", sum(light.values()), "words", len(spectral), "spectral labels")
    print("Baseline rank, global loss, lower bound:", before[:3])
    print("Repaired rank, global loss, lower bound:", after[:3])
    print("One chosen score residual:", before[3][chosen], "to", after[3][chosen])


if __name__ == "__main__":
    run()
