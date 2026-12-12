"""Exact D4 coefficient check for a cyclic quotient and its walk spectral gap.

D4 is the even-coordinate-sum sublattice of Z^4 with ordinary squared
length. The mark rotates each consecutive coordinate pair by i. The columns
of F give a sublattice. For the generator g of D4/FZ^4 put a=Q F^-1 g.
Label k has centered residue vector r=k a mod Q in (-Q/2,Q/2)^4, physical
representative F r/Q, squared torus cost ||r||^2/Q^2, and four positive
walk steps a_i along with their negatives. The ordinary walk eigenvalue is
the mean of cos(2 pi r_i/Q). Equal sorted absolute residues give equal
eigenvalues exactly. Certified disjoint Arb intervals order the signatures.

The proposed generator (2,0,2,0) has equal Gaussian coordinates, and F
acts on that diagonal by 2t+2+i. Its additive order therefore divides
(2t+2)^2+1, which is less than Q for every positive t. We keep the
original pencil, take t=4, and select the first two-site D4 root of full
order in the support/sign ordering below, before computing any costs.
The source minimum is two because its coordinate sum is even and roots
of the form (+/-1,+/-1,0,0), with all coordinate permutations, attain it.

Run with Python, SymPy and python-flint. Pass --all for all nonzero labels.
This checks one finite rank-two Gaussian input. It exhausts its cyclic group.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import gcd

from flint import arb, ctx
from sympy import Matrix, eye


def main(show_all=False):
    ctx.prec = 128
    t = 4
    W = Matrix([[1, -1, 1, 0], [1, 1, 0, 1],
                [0, 0, 2, -1], [0, 0, 1, 2]])
    F = 2 * t * eye(4) + W
    mark = Matrix([[0, -1, 0, 0], [1, 0, 0, 0],
                   [0, 0, 0, -1], [0, 0, 1, 0]])
    assert F * mark == mark * F
    assert all(sum(F.col(j)) % 2 == 0 for j in range(4))
    Q = int(F.det()) // 2
    assert Q % 2 and F.det() == 2 * Q
    scaled_inverse = Q * F.inv()

    def coordinates(g):
        a = scaled_inverse * Matrix(g)
        assert all(v.is_Integer for v in a)
        return tuple(map(int, a))

    def order(g):
        return Q // gcd(Q, *coordinates(g))

    given = (2, 0, 2, 0)
    trials = [(given, order(given))]
    for first, second in combinations(range(4), 2):
        for sign in (-1, 1):
            g = [0] * 4
            g[first], g[second] = 1, sign
            trials.append((tuple(g), order(g)))
            if trials[-1][1] == Q:
                break
        if trials[-1][1] == Q:
            break
    generator, found_order = trials[-1]
    assert found_order == Q
    a = coordinates(generator)
    entries = F.tolist()
    entries = [[int(z) for z in row] for row in entries]
    sq_labels = defaultdict(list)
    sig_labels = defaultdict(list)
    words = {}
    digest = sha256()
    if show_all:
        print("label | centered residue | squared numerator | physical word | source grade | cosine signature")
    for k in range(1, Q):
        r = tuple((k * v + Q // 2) % Q - Q // 2 for v in a)
        physical = [sum(c * v for c, v in zip(row, r)) for row in entries]
        assert all(v % Q == 0 for v in physical)
        w = tuple(v // Q for v in physical)
        assert sum(w) % 2 == 0 and any(w)
        grade = sum(v * v for v in w)
        cost = sum(v * v for v in r)
        sig = tuple(sorted(map(abs, r)))
        sq_labels[cost].append(k)
        sig_labels[sig].append(k)
        words[k] = w
        record = f"{k}|{r}|{cost}|{w}|{grade}|{sig}"
        digest.update((record + "\n").encode())
        if show_all:
            print(record)
    assert len(set(words.values())) == Q - 1

    one_minus_cos = [1 - (arb(2 * j) / Q).cos_pi() for j in range(Q // 2 + 1)]
    gaps = {sig: sum(one_minus_cos[j] for j in sig) / 4 for sig in sig_labels}
    signatures = sorted(gaps, key=lambda sig: float(gaps[sig].mid()))
    for lower, upper in zip(signatures, signatures[1:]):
        assert gaps[lower] < gaps[upper], (lower, upper)
    winner_sig, runner_up = signatures[:2]
    sq_min, sq_next = sorted(sq_labels)[:2]
    fourier = sig_labels[winner_sig]
    squared = sq_labels[sq_min]
    def grades(labels):
        return dict(sorted(Counter(sum(v*v for v in words[k]) for k in labels).items()))

    assert grades(fourier) == {2: len(fourier)}
    assert grades(squared) == {2: len(squared)}
    assert len([w for w in words.values() if sum(v*v for v in w) == 2]) == 24
    print(f"t={t} determinant={2*Q} quotient_order={Q} generator_trials={trials}")
    print(f"a=Q*F^-1*g={a} nonzero_labels={len(words)} grade_two_words=24")
    print(f"distinct_squared_costs={len(sq_labels)} distinct_walk_gaps={len(gaps)}")
    print(f"squared_cost_min={sq_min}/{Q**2} minimizing_labels={squared} source_grades={grades(squared)}")
    print(f"squared_cost_next={sq_next}/{Q**2} next_labels={sq_labels[sq_next]}")
    print(f"Fourier_min_labels={fourier} signature={winner_sig} source_grades={grades(fourier)}")
    print(f"Fourier_winning_words={[(k,words[k]) for k in fourier]}")
    print(f"walk_gap={gaps[winner_sig]} next_gap={gaps[runner_up]} precision_bits={ctx.prec}")
    print(f"all_label_rows_sha256={digest.hexdigest()}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="also print every exact label row")
    main(parser.parse_args().all)
