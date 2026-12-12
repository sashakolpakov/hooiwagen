"""Retrospective phase-row coverage at p=70657 using all independently enumerated minima."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb

from conductor_subline_sieve import evaluations
from independent_anchor_phase_pairs import incident, key, normalize, phase_row, read
from paired_subline_grade_five import conjugate
from rotated_subline_lll import split
from two_anchor_grade_five import orbit
from two_anchor_subline_renewal import (
    AUX,
    ETA,
    MODULUS,
    M,
    N,
    Y,
    anchor_pool,
    determinant,
    independent_counts,
    native,
    polynomial,
    rotate,
    squared,
)


def independent_ground_orbits(prime, omega):
    powers = [pow(omega, j, prime) for j in range(N)]
    pairs = defaultdict(list)
    representatives = {}
    normalized_words = []

    def collect(terms):
        a = polynomial([(j // 2, c) for j, c in terms if j % 2 == 0])
        b = polynomial([(j // 2, c) for j, c in terms if j % 2 == 1])
        assert squared(a) + squared(b) == 5 and native((a, b), prime, omega)
        normalized_words.append((a, b))
        representatives[orbit((a, b))] = None

    for j in range(1, N):
        for k in range(j + 1, N):
            for a, b in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                residue = (-1 - a * powers[j] - b * powers[k]) % prime
                for left in pairs.get(residue, ()):
                    collect(((0, 1), *left, (j, a), (k, b)))
        for i in range(1, j):
            for a, b in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                pairs[(a * powers[i] + b * powers[j]) % prime].append(((i, a), (j, b)))
    for j in range(1, N):
        for c in (-1, 1):
            if (2 + c * powers[j]) % prime == 0:
                collect(((0, 2), (j, c)))
    counts = independent_counts(prime, omega)
    assert counts[:4] == [0, 0, 0, 0] and counts[4] == len(representatives) * 2 * N
    return sorted(representatives), counts


def main():
    p = 70657
    omega = next(x for x in range(2, p) if pow(x, N, p) == p - 1)
    anchors, pure = anchor_pool(p, omega)
    assert not pure and len(anchors) == 129
    # Freeze all bank rows before accessing the independent native minimum list.
    lines = []
    owner = []
    line_ids = {}
    raw_points = [w for g in anchors for w in (g, rotate(g))]
    for i, g in enumerate(raw_points):
        k = key(normalize(g, MODULUS))
        if k not in line_ids:
            line_ids[k] = len(lines)
            lines.append(g)
            owner.append([])
        owner[line_ids[k]].append(divmod(i, 2))
    left = evaluations(lines, ETA, AUX).tolist()
    right = evaluations(lines, -ETA, AUX).tolist()
    ground, counts = independent_ground_orbits(p, omega)
    stats = Counter()
    table = []
    lower = Y ** (M // 2) + 1
    example = None
    seen_rows = {}
    for orbit_id, word in enumerate(ground):
        f = (
            polynomial([(j // 2, c) for j, c in enumerate(word) if not j % 2 and c]),
            polynomial([(j // 2, c) for j, c in enumerate(word) if j % 2 and c]),
        )
        assert all(determinant(f, g) and determinant(rotate(f), g) for g in lines)
        lf = evaluations([f], ETA, AUX)[0].tolist()
        rf = evaluations([f], -ETA, AUX)[0].tolist()
        buckets = defaultdict(list)
        bad = []
        for i, ((a, b), (c, d)) in enumerate(zip(left, right)):
            numerator = ((lf[0] * b - lf[1] * a) * (rf[0] * c + ETA * rf[1] * d)) % AUX
            denominator = (
                (lf[0] * a - ETA * lf[1] * b) * (rf[0] * d - rf[1] * c)
            ) % AUX
            if not (numerator or denominator):
                bad.append(i)
            else:
                label = (
                    numerator * pow(denominator, -1, AUX) % AUX if denominator else None
                )
                buckets[label].append(i)
        # Independent number-field fingerprint for EVERY source, including ones
        # discarded by the split-place filter. n*tau(d) is E-proportional to n/d.
        exact_buckets = defaultdict(list)
        for i, g in enumerate(lines):
            numerator = determinant(f, g)
            denominator = determinant(g, rotate(f))
            coords = split(numerator * conjugate(denominator) % MODULUS)
            exact_buckets[key(normalize(coords, lower))].append(i)
        all_exact_pairs = {
            pair for b in exact_buckets.values() for pair in combinations(b, 2)
        }
        stats["exact source tags"] += len(lines)
        tests = {pair for b in buckets.values() for pair in combinations(b, 2)}
        tests.update(
            tuple(sorted((i, j))) for i in bad for j in range(len(lines)) if i != j
        )
        stats["bad entries"] += len(bad)
        stats["exact incidence tests"] += len(tests)
        # Exact equality of phase rows including all conjugate and reduction collisions.
        pairs = []
        rows = defaultdict(list)
        for i, j in sorted(tests):
            if not incident(f, lines[i], lines[j], MODULUS):
                continue
            pairs.append((i, j))
            if (i, j) not in seen_rows:
                r = normalize(phase_row(lines[i], lines[j], MODULUS), lower)
                seen_rows[i, j] = key(r), r
            k, r = seen_rows[i, j]
            rows[k].append((i, j))
        assert all_exact_pairs == set(pairs)
        triples = Counter(k for pair in pairs for k in pair)
        assert all(
            z == 1 for z in triples.values()
        )  # independent audit of the triple obstruction
        compatible = []
        share_raw = 0
        share_line = 0
        for r, s in combinations(rows, 2):
            a = rows[r][0]
            b = rows[s][0]
            recovered = list(read([seen_rows[a][1], seen_rows[b][1]], N))
            assert any(
                not determinant(g, f) or not determinant(rotate(g), f)
                for g in recovered
            )
            stats["independent row matches"] += 1
            for ab in rows[r]:
                for cd in rows[s]:
                    share_line += bool(set(ab) & set(cd))
                    raw1 = {i for point in ab for i, o in owner[point]}
                    raw2 = {i for point in cd for i, o in owner[point]}
                    share_raw += bool(raw1 & raw2)
            compatible.append((a, b))
            if example is None:
                example = (
                    orbit_id,
                    tuple((j, c) for j, c in enumerate(word) if c),
                    tuple(
                        tuple(owner[vertex][0] for vertex in pair) for pair in (a, b)
                    ),
                )
        table.append(
            (
                orbit_id,
                len(tests),
                len(pairs),
                len(rows),
                len(compatible),
                share_line,
                share_raw,
            )
        )
    assert len(lines) == 256 and counts == [0, 0, 0, 0, 2688]
    assert all(row[2] == 0 for row in table)
    print(
        "p",
        p,
        "omega",
        omega,
        "raw labels",
        len(raw_points),
        "distinct F-lines",
        len(lines),
        "true grade counts",
        counts,
        "pair hypotheses before merging rows",
        comb(len(lines), 2),
    )
    print(
        "orbit,refined tests,exact pairs,distinct rows,independent row pairs,shared line,shared original index"
    )
    for row in table:
        print(*row)
    print(
        "histogram of (#pairs,#independent-projective-rows):",
        dict(Counter((r[2], r[3]) for r in table)),
    )
    import sys

    if sys.argv[1:] == ["--count-all-rows"]:
        bank = {
            key(normalize(phase_row(lines[i], lines[j], MODULUS), lower))
            for i, j in combinations(range(len(lines)), 2)
        }
        print(
            "distinct exact rows in full blind pool",
            len(bank),
            "unrestricted projective-row pairs",
            comb(len(bank), 2),
        )
    print(
        "stats",
        dict(stats),
        "distinct incident anchor pairs across all orbits",
        len(seen_rows),
        "example",
        example,
    )


if __name__ == "__main__":
    main()
