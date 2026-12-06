"""Acquire an orthogonal conductor line and certify a native minimum on a degree-64 fixture.

Only n, p and omega are inputs. The default prime was originally found by
taking the norm of a short complementary-field integer. The replay searches
that entire field's coefficient ball of squared radius five up to sign.
It uses python-flint and the existing exact conductor projection routines.
"""
import argparse
from itertools import combinations, combinations_with_replacement, product
import json

from flint import fmpz, fmpz_mat, fmpz_poly

from conductor_projection_cover import identity, list_coefficients, physical_projectors
from conductor_quotient_proposals import combination, gram_matrix, projection
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_support_sphere import sphere


def complementary_candidates(n):
    """Fixed by X -> -X^-1. The integral basis has squared lengths 1,2,...,2."""
    for constant in range(3):
        for count in range((5 - constant * constant) // 2 + 1):
            for slots in combinations(range(1, n // 2), count):
                for signs in product((-1, 1), repeat=count):
                    if constant == 0 and (not signs or signs[0] == -1):
                        continue
                    word = [0] * n
                    word[0] = constant
                    for j, sign in zip(slots, signs):
                        word[j] = sign
                        word[n - j] = sign if j % 2 else -sign
                    yield word


def acquire_line(n, p, omega):
    cyclotomic = fmpz_poly([1] + [0] * (n - 1) + [1])
    other_root = -pow(omega, -1, p) % p
    assert other_root != omega
    tested = 0
    for word in complementary_candidates(n):
        tested += 1
        if evaluate(word, omega, p):
            continue
        assert evaluate(word, other_root, p) == 0
        norm = abs(int(fmpz_poly(word).resultant(cyclotomic)))
        if norm == p * p:
            # Two distinct index-p primes divide the principal ideal; their
            # product has its full norm. In particular the line is oriented.
            assert evaluate(word, -omega, p) != 0
            return word, tested
    return None, tested


def run(n, p, omega):
    if n < 8 or n & (n - 1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("Require a power-of-two degree >= 8 and an odd prime with a primitive 2n-th root.")
    seed, tested = acquire_line(n, p, omega)
    result = {"n": n, "p": p, "omega": omega, "candidate_words_tested": tested}
    if seed is None:
        return {**result, "status": "no qualifying generator through energy five"}
    off_line, rotated = physical_projectors(seed)
    assert off_line + rotated == identity(n)
    rows = reduce_rows(native_basis(n, p, omega), .99)
    pure, projected, _, scale = projection(rows, seed, n // 2)
    pure_gram = fmpz_mat(gram_matrix(pure))
    assert pure_gram.det() == p ** 2
    scaled_gram = gram_matrix(projected)
    assert all(value % scale ** 2 == 0 for row in scaled_gram for value in row)
    gram = [[value // scale ** 2 for value in row] for row in scaled_gram]
    assert fmpz_mat(gram).det() == 1

    witness = seed
    pure_searches = []
    while True:
        bound = energy(witness) - 1
        shorter, nodes, aborted = sphere(pure, bound, None)
        assert not aborted
        pure_searches.append({"through": bound, "nodes": nodes, "found": shorter is not None})
        if shorter is None:
            break
        witness = shorter
    assert evaluate(witness, omega, p) == 0
    assert not any((fmpz_mat([witness]) * off_line).entries())
    child_minimum = energy(witness)
    cutoff = child_minimum // 2
    smaller_projections, nodes = list_coefficients(gram, cutoff)
    result.update({
        "seed": seed, "seed_energy": energy(seed), "seed_absolute_field_norm": p ** 2,
        "native_lll_incumbent": min(map(energy, rows)),
        "pure_rank": len(pure), "pure_gram_determinant": p ** 2,
        "projected_rank": len(gram), "projected_gram_determinant": 1,
        "pure_searches": pure_searches, "pure_minimum": child_minimum, "pure_witness": witness,
        "projected_through": cutoff, "projected_nonzero_count": len(smaller_projections),
        "projected_search_nodes": nodes,
    })
    if smaller_projections:
        return {**result, "status": "pure minimum found; mixed vectors remain possible"}

    # A mixed vector has two nonzero orthogonal projections. Rotation carries
    # either projected lattice onto the other, so both have energy > cutoff.
    result.update({"status": "native minimum certified by the two pure children",
                   "native_minimum": child_minimum})
    # On the default input the next shell supplies a sharp quotient minimum.
    next_shell, nodes = list_coefficients(gram, cutoff + 1)
    if next_shell:
        coeff = min(next_shell)
        vector = combination(coeff, projected)
        assert energy(vector) == (cutoff + 1) * scale ** 2
        result.update({"projected_minimum": cutoff + 1, "projected_minimum_count": len(next_shell),
                       "projected_next_shell_nodes": nodes})
    return result


def mixed_control():
    """Certify all native minima and test the two extra evaluations for every rotation."""
    n, p, omega = 128, 6394600193, 2277866849
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    # Every integral word of squared length <= 5 has at most five signed
    # unit terms. Repeats cover coefficients of magnitude two. Match
    # opposite syndromes of up to two and up to three terms, respectively.
    powers = [pow(omega, i, p) for i in range(n)]
    residues = powers + [-v for v in powers]
    short_parts = {}
    for length in range(3):
        for part in combinations_with_replacement(range(2 * n), length):
            key = sum(residues[i] for i in part) % p
            short_parts.setdefault(key, []).append(part)
    words = set()
    for length in range(4):
        for part in combinations_with_replacement(range(2 * n), length):
            key = -sum(residues[i] for i in part) % p
            for rest in short_parts.get(key, ()):
                word = [0] * n
                for i in part + rest:
                    word[i % n] += 1 if i < n else -1
                if any(word) and energy(word) <= 5:
                    words.add(tuple(word))
    counts = [sum(energy(word) == j for word in words) for j in range(1, 6)]
    assert counts == [0, 0, 0, 0, 2 * n]
    representative = max(words)
    orbit = set()
    word = representative
    for _ in range(2 * n):
        orbit.add(word)
        word = (-word[-1],) + word[:-1]
    assert len(orbit) == 2 * n and word == representative
    assert words == orbit
    complementary_roots = [(-omega) % p, (-pow(omega, -1, p)) % p]
    for word in orbit:
        assert energy(word) == 5 and evaluate(word, omega, p) == 0
        assert all(evaluate(word, root, p) != 0 for root in complementary_roots)
    return {
        "n": n, "p": p, "omega": omega, "counts_through_five": counts,
        "minimum": 5, "minimum_words": len(orbit), "signed_rotation_orbits": 1,
        "representative_support": [[i, d] for i, d in enumerate(representative) if d],
        "complementary_roots": complementary_roots,
        "representative_complementary_values": [evaluate(representative, root, p)
                                                 for root in complementary_roots],
        "words_vanishing_at_either_complementary_root": 0,
    }


def scan_grams(records):
    """Check the full degree-64 native interval and the out-of-interval positive control."""
    n, m = 64, 32
    positive_control = 47001601
    expected = {p for p in range(2 ** 16 + 1, 2 ** 17, 128) if fmpz(p).is_prime()}
    seen = {}
    for line in records:
        p, omega, gram = json.loads(line)
        if p in seen or p not in expected | {positive_control}:
            raise ValueError(f"unexpected or duplicate prime {p}")
        assert pow(omega, n, p) == p - 1
        assert len(gram) == m and all(len(row) == m for row in gram)
        matrix = fmpz_mat(gram)
        assert matrix == matrix.transpose() and matrix.det() == 2 ** (m - 1)
        units, nodes = list_coefficients(gram, 1)
        seen[p] = (len(units), nodes)
    if seen.keys() != expected | {positive_control}:
        raise ValueError("the list must include every split prime in the interval and the positive control")
    assert all(seen[p][0] == 0 for p in expected)
    # The complementary CM field has only the two roots of unity +/-1.
    assert seen[positive_control][0] == 2
    return {
        "n": n, "interval": [2 ** 16, 2 ** 17], "split_primes": len(expected),
        "primes_with_unitary_generator": 0, "nodes": sum(seen[p][1] for p in expected),
        "largest_node_count": max(seen[p][1] for p in expected),
        "positive_control_prime": positive_control, "positive_control_vectors": 2,
        "positive_control_nodes": seen[positive_control][1],
        "orientations": "all primitive roots for each prime are Galois-conjugate",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=64)
    parser.add_argument("--p", type=int, default=47001601)
    parser.add_argument("--omega", type=int, default=1191336)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--mixed-control", action="store_true",
                       help="certify the native degree-128 example with no pure minimum")
    modes.add_argument("--scan-grams", type=argparse.FileType("r"),
                        help="validate JSON lines from unimodular_neighbor_scan.gp; use - for stdin")
    args = parser.parse_args()
    if args.mixed_control:
        report = mixed_control()
    elif args.scan_grams is not None:
        report = scan_grams(args.scan_grams)
    else:
        report = run(args.n, args.p, args.omega)
    print(json.dumps(report, indent=2))
