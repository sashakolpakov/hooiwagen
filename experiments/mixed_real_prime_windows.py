"""Combine four independently chosen real-prime residue directions.

The systematic native basis supplies all local readings on the degree-eight
fixture. No shortest word or source assignment enters selection. The auxiliary
prime splits in the real quartic field: each prime corresponds to one pair of
inverse roots. A tuple of four local lines gives a modular real line by the
inverse finite Fourier transform. If x,y lie on this tuple then all coefficients
of x*bar(y)-y*bar(x) vanish mod q. When 2 sqrt(B*energy(y))<q, every matching
word through B lies on the exact real line of y.

The input was selected in a finite scan over small degrees, primes and roots.
The early search (--mode early) builds only the 49 prefixes from the two
smallest menus. It uses the original prime and both auxiliary sites to
certify a real line, enumerates its bounded native words, and checks every
remaining label on each actual word. The comparison (--mode compare, the
default) also runs the 3,128 full four-site HNF/LLL calls. Both use a whole
physical ball join only after acquisition. The separate --audit128 mode tests
rotation-closed menu coverage on ten certified native minimum orbits. It checks
single source terms and differences of two terms. The latter uses a reference
word's local ratio to find equal defects. It then checks the inherited
projectors on reference-identified parents and prices the surviving
rank-eight leaves. The audit omits blind subset and menu branching. Requires
python-flint; --audit128 also uses NumPy.
"""

import argparse
from collections import Counter
from itertools import product

from flint import fmpz, fmpz_mat

from affine_projective_dyadic_window import price_affine
from cm_reflection_targets import fixed_equation, multiply, rotations
from exact_svp import enumerate_minimum, ldl
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from projective_dyadic_window import original_line, window_basis
from half_degree_carrier_cut import price_basis
from multiplicative_tower_cut import impose_evaluation
from skew_product_path_basis import direct_ball


def local_directions(word, root_pairs, q):
    values = []
    for a, b in root_pairs:
        x, y = evaluate(word, a, q), evaluate(word, b, q)
        if y:
            values.append((x * pow(y, -1, q) % q, 1))
        elif x:
            values.append((1, 0))
        else:
            values.append(None)
    return tuple(values)


def fits(readings, labels):
    # The zero pair belongs to every line, though it supplies no direction.
    return all(r is None or r == label for r, label in zip(readings, labels))


def interpolate(labels, root_pairs, q):
    n = 2 * len(root_pairs)
    inverse = pow(n, -1, q)
    return tuple(
        inverse * sum(x * pow(a, -j, q) + y * pow(b, -j, q)
                      for (a, b), (x, y) in zip(root_pairs, labels)) % q
        for j in range(n)
    )


def prepare(n, p, root):
    rows = [tuple(r) for r in native_basis(n, p, root)]
    reduced = [tuple(r) for r in reduce_rows(rows, .75)]
    budget = min(map(energy, reduced))
    # First split auxiliary prime q>2B, then its least root of order 2n.
    q = 1 + 2 * n
    while q <= 2 * budget or q == p or not fmpz(q).is_prime():
        q += 2 * n
    z = next(u for u in range(2, q) if pow(u, n, q) == q - 1)
    root_pairs = [(pow(z, j, q), pow(z, -j, q)) for j in range(1, n, 2)]
    readings = [local_directions(r, root_pairs, q) for r in rows]
    menus = [sorted(set(options) - {None}) for options in zip(*readings)]
    return rows, reduced, budget, q, root_pairs, readings, menus


def solve(n, p, root):
    rows, reduced, budget, q, root_pairs, readings, menus = prepare(n, p, root)
    hits = {}
    tried = skipped = 0
    for labels in product(*menus):
        if any(fits(r, labels) for r in readings):
            skipped += 1
            continue
        s = interpolate(labels, root_pairs, q)
        assert local_directions(s, root_pairs, q) == labels
        W = window_basis(s, q, p, root)
        lll = W.lll(gram="exact")
        tried += 1
        y = min((tuple(map(int, row)) for row in lll.tolist()), key=energy)
        if energy(y) > budget:
            continue
        assert 0 < energy(y) and evaluate(y, root, p) == 0
        assert fits(local_directions(y, root_pairs, q), labels)
        assert 4 * budget * energy(y) < q**2
        line = price_basis(original_line(y, p, root), 100_000)
        assert line["status"] == "exact"
        hits[y] = labels, line
    return rows, reduced, budget, q, root_pairs, readings, menus, hits, tried, skipped


def partial_basis(rows, indices, labels, pairs, q):
    # Enforce the selected scalar cross-products as leading HNF columns.
    # The input rows already form a basis of the original prime kernel.
    generators = []
    for r in rows:
        checks = []
        for j, (u, v) in zip(indices, labels):
            a, b = pairs[j]
            checks.append((v * evaluate(r, a, q) - u * evaluate(r, b, q)) % q)
        generators.append(tuple(checks) + r)
    count = len(indices)
    for j in range(count):
        leading = tuple(q * int(j == k) for k in range(count))
        generators.append(leading + (0,) * len(rows[0]))
    hnf = fmpz_mat(generators).hnf()
    return fmpz_mat([r[count:] for r in hnf.tolist() if not any(r[:count]) and any(r[count:])])


def full_labels(word_readings, menus, sources, pinned):
    # A zero pair can complete any menu label, regardless of the corresponding
    # pair of the recovered line generator. Test the actual integral word.
    options = []
    for j, (r, menu) in enumerate(zip(word_readings, menus)):
        allowed = (pinned[j],) if j in pinned else menu
        options.append(tuple(label for label in allowed if r is None or r == label))
    for labels in product(*options):
        if not any(fits(source, labels) for source in sources):
            yield labels


def early_solve(n, p, root):
    rows, _, B, q, pairs, readings, menus = prepare(n, p, root)
    indices = tuple(sorted(range(len(menus)), key=lambda j: (len(menus[j]), j))[:2])
    e = n // 2
    ideal_norm = p * q**len(indices)
    assert 2 * ideal_norm > (2 * B)**e
    results = set()
    stats = Counter()
    for labels in product(*(menus[j] for j in indices)):
        pinned = dict(zip(indices, labels))
        W = partial_basis(rows, indices, labels, pairs, q)
        assert int(abs(W.det())) == ideal_norm
        reduced = W.lll(gram="exact")
        stats["full_rank_calls"] += 1
        y = min((tuple(map(int, r)) for r in reduced.tolist()), key=energy)
        assert evaluate(y, root, p) == 0
        loc = local_directions(y, pairs, q)
        assert fits([loc[j] for j in indices], labels)
        qy = energy(y)
        stats["max_LLL_energy"] = max(stats["max_LLL_energy"], qy)

        # Write x and y in the basis 1,zeta over the real integers. Their
        # determinant d=(x*bar(y)-y*bar(x))/(zeta-bar(zeta)) is integral.
        # It vanishes at the native real prime and each selected real prime.
        # Multiplication over the e real embeddings bounds |N(d)| by
        # 2^(e-1)*(B*qy)^(e/2): the product of the denominator moduli is 2.
        # A strict inequality therefore forces every matching x into F*y.
        det_bound = 2**(2*e - 2) * (B * qy)**e
        if ideal_norm**2 > det_bound:
            stats["certified_LLL_rows"] += 1
        gram = [[int(z) for z in r] for r in (reduced * reduced.transpose()).tolist()]
        # The last nonzero integer coefficient contributes at least its
        # Gram-Schmidt squared length in the exact triangular expansion.
        if min(ldl(gram)[1]) > B:
            stats["empty_by_Gram_Schmidt"] += 1
            continue
        if ideal_norm**2 <= det_bound:
            # The fixture avoids this additional full-rank search entirely.
            stats["full_rank_exact_fallbacks"] += 1
            best, coeffs, _ = enumerate_minimum(gram, qy)
            if best > B:
                continue
            y = tuple(int(z) for z in (fmpz_mat([list(coeffs[0])]) * reduced).tolist()[0])
            assert energy(y) == best and ideal_norm**2 > 2**(2*e - 2) * (B * best)**e
        through_cap, tested = price_affine((0,) * n, y, B, p, root)
        stats["real_line_prices"] += 1
        stats["coefficient_tuples"] += tested
        stats["line_points_before_filtering"] += len(through_cap)
        for word in through_cap:
            loc = local_directions(word, pairs, q)
            for complete in full_labels(loc, menus, readings, pinned):
                results.add((word, complete))
    return indices, results, stats


def early_replay():
    n, p, root = 8, 241, 111
    indices, results, stats = early_solve(n, p, root)
    _, _, B, q, pairs, sources, menus = prepare(n, p, root)
    # Reference all literal four-site matches, including zero-pair completions
    # and the exclusion of any tuple already admitted by one source.
    reference = direct_ball(n, p, root, B)
    literal = {(word, labels) for word in reference
               for labels in full_labels(local_directions(word, pairs, q), menus, sources, {})}
    assert results == literal and len(results) == 2
    assert indices == (0, 2) and stats["full_rank_calls"] == 49
    assert stats["full_rank_exact_fallbacks"] == 0
    assert {energy(word) for word, _ in results} == {min(map(energy, reference))} == {5}
    print("PASS two-site search, sites", indices, "menus", [len(menus[j]) for j in indices],
          "ideal norm", p*q*q, "stats", dict(stats))
    print("Complete nonsingle-source word/label matches", len(results), "example", min(results))
    return results


def replay():
    n, p, root = 8, 241, 111
    rows, reduced, budget, q, pairs, readings, menus, hits, tried, skipped = solve(n, p, root)
    reference = direct_ball(n, p, root, budget)
    minimum = min(map(energy, reference))
    winners = {w for w in reference if energy(w) == minimum}
    assert (budget, q, minimum, len(winners)) == (5, 17, 5, 16)
    assert (list(map(len, menus)), tried, skipped) == ([7, 8, 7, 8], 3128, 8)
    assert len(hits) == 1
    y, (labels, line) = next(iter(hits.items()))
    assert y in winners and line["price"] == minimum and line["rank"] == n // 2
    matches = {w for w in reference if fits(local_directions(w, pairs, q), labels)}
    assert all(not any(fixed_equation(w, y, 0)) for w in matches)
    assert matches == {y, tuple(-x for x in y)}
    # Check the full eligible relation independently of the early solver's
    # label-completion routine, including source exclusion for each tuple.
    physical_readings = {w: local_directions(w, pairs, q) for w in reference}
    all_matches = set()
    for complete in product(*menus):
        if not any(fits(source, complete) for source in readings):
            all_matches.update((w, complete) for w, r in physical_readings.items() if fits(r, complete))
    assert all_matches == {(w, labels) for w in matches}

    suppliers = [[i for i, r in enumerate(readings) if r[j] == label]
                 for j, label in enumerate(labels)]
    assert suppliers == [[7], [1], [2], [0]]
    assert all(any(fixed_equation(y, r, 0)) for r in reduced)
    for r in rows:
        for _ in range(n):
            assert any(fixed_equation(y, r, 0))
            r = (-r[-1],) + r[:-1]
    print("PASS", (n, p, root), "B", budget, "auxiliary prime", q, "inverse root pairs", pairs)
    print("local menu sizes", list(map(len, menus)), "single-source tuples excluded", skipped,
          "window HNF/LLL calls", tried)
    print("local readings", labels, "unique systematic-basis supplier per site", suppliers)
    print("verified energy", minimum, "word", y, "matching minima", len(matches), "of", len(winners))
    print("Original LLL already attains this energy on a different line.")
    return all_matches


# Signed one-based positions from the canonical representatives in the exact
# seven-digit join in oriented_norm_window.check_every_minimum. Caching these
# avoids rerunning that join or the independent lower-shell proof for this audit.
AUDIT128_ORBITS = (
    (-1, -2, -22, -38, -40, -47, 74),
    (-1, -2, 6, 17, -75, -93, 112),
    (-1, -3, -9, 11, 38, 51, -59),
    (-1, -3, -24, 43, 74, 84, -96),
    (-1, -4, 23, -69, 89, 95, 123),
    (-1, -4, 7, 37, 72, -78, -128),
    (-1, -5, 51, 67, 74, -94, -98),
    (-1, -6, -66, 75, -76, 115, 123),
    (-1, -8, -46, 69, 80, -113, 119),
    (-1, -9, 25, -39, 42, -51, 72),
)


def rotated_key(direction, n, p):
    if direction is None:
        return None
    num, den = direction
    if den == 0:
        return "infinity"
    if num == 0:
        return "zero"
    # X rotates the ratio by rho^2, which generates the order-n subgroup
    # at every site. Equality of nth powers tests coset equality exactly.
    return pow(num, n, p)


def rotated_menu(rows, pairs, n, p):
    menus = [set() for _ in pairs]
    for row in rows:
        for menu, reading in zip(menus, local_directions(row, pairs, p)):
            key = rotated_key(reading, n, p)
            if key is not None:
                menu.add(key)
    return menus


def raw_rotated_pairs(rows, rho, inverse_rho, n, p):
    powers = [(pow(rho, j, p), pow(inverse_rho, j, p)) for j in range(2 * n)]
    points = []
    for row in rows:
        a, b = evaluate(row, rho, p), evaluate(row, inverse_rho, p)
        points.extend((a * u % p, b * v % p) for u, v in powers)
    return points


def collision_in(points, target, p, seen, stats):
    """Return a nonzero pair difference on the target line, or exhaust points.

    Keep the first actual point per defect, compare later points with it,
    and retain the table when extending the pool. The signed rotations allow
    this difference to be written as the sum of two allowed terms.
    """
    num, den = target
    for tested, point in enumerate(points, 1):
        x, y = point
        defect = (x - num * y) % p if den else y
        first = seen.setdefault(defect, point)
        if first != point:
            dx, dy = (x - first[0]) % p, (y - first[1]) % p
            assert (dx or dy) and (dx * den - dy * num) % p == 0
            stats["defect_tests"] += tested
            return True
    stats["defect_tests"] += len(points)
    return False


def two_summand_audit(reduced, systematic, pairs, words, n, p, threshold):
    directions = [local_directions(w, pairs, p) for w in words]
    counts = [[0] * len(words) for _ in range(2)]
    stats = Counter()
    for j, (a, b) in enumerate(pairs):
        ordinary = raw_rotated_pairs(reduced, a, b, n, p)
        extra = raw_rotated_pairs(systematic, a, b, n, p)
        stats["rotated_pair_evaluations"] += len(ordinary) + len(extra)
        for i, row in enumerate(directions):
            target = row[j]
            assert target is not None
            seen = {}
            base_hit = collision_in(ordinary, target, p, seen, stats)
            union_hit = base_hit or collision_in(extra, target, p, seen, stats)
            counts[0][i] += int(base_hit)
            counts[1][i] += int(union_hit)
            if j == 0:
                assert base_hit and union_hit
    print("Two summands per site, nonzero difference required; reference audit", dict(stats))
    for name, hits in zip(("LLL", "LLL+systematic"), counts):
        print(name, "two-summand matching sites per orbit", hits,
              "reaching", threshold, "sites:", sum(v >= threshold for v in hits), "of", len(words))
    return counts


def inherited_audit128(reduced, systematic, words, first_counts, n, p, root, budget):
    """Test menus inside the same minimum's parent line at each tower level.

    A block generator can be rescaled independently at each parent place:
    the projected vector is invariant, and both the target and the projected
    coefficient acquire the same inverse scale. Here f supplies coordinates
    only for auditing the already identified parent f*F. Rotating both f and a
    source g by the same root leaves each reciprocal product unchanged, so
    one tested representative suffices for its whole signed rotation orbit.
    """
    import numpy as np

    rows = reduced + systematic
    n_rotations = 2 * n
    base_length = n_rotations * len(reduced)
    term_count = n_rotations * len(rows)
    mod = np.uint64(p)
    shift = np.uint64(16)
    radix = np.uint64(1 << 16)

    def mul_mod(a, b):
        # p < 2^33. Split b in base 2^16 and reduce before the shift,
        # so both products and their sum fit an unsigned 64-bit integer.
        a = np.asarray(a, dtype=np.uint64)
        b = np.asarray(b, dtype=np.uint64)
        return (a * (b & (radix - np.uint64(1))) + ((a * (b >> shift)) % mod) * radix) % mod

    e0 = n // 2
    exponents = [pow(5, i, 2 * n) for i in range(e0)]
    assert len({j % (2 * n) for r in exponents for j in (r, -r)}) == n
    pairs = [(pow(root, r, p), pow(root, -r, p)) for r in exponents]
    raw = np.empty((e0, 2, term_count), dtype=np.uint64)
    for i, pair in enumerate(pairs):
        for side, rho in enumerate(pair):
            values = [evaluate(row, rho, p) for row in rows]
            phases = [pow(rho, j, p) for j in range(n_rotations)]
            raw[i, side] = mul_mod(np.array(values, dtype=np.uint64)[:, None], phases).ravel()

    def differential_hit(left, right):
        # Equal defects and unequal second coordinates certify a nonzero
        # diagonal difference. Sort once; within one equal-defect run two
        # distinct second coordinates must differ at some consecutive pair.
        defects = (left + mod - right) % mod
        order = np.argsort(defects, kind="stable")
        prior, following = order[:-1], order[1:]
        matches = (defects[prior] == defects[following]) & (right[prior] != right[following])
        if not matches.any():
            return None
        k = int(matches.argmax())
        return int(prior[k]), int(following[k])

    def verify_source_difference(f, e, j, witness):
        # Re-evaluate the two physical terms on every original root above
        # each parent place. This uses Python integers and groups directly
        # by congruence of odd exponents, independently of the array sums.
        a, b = (divmod(t, n_rotations) for t in witness)
        values = []
        for representative in (exponents[j], exponents[j + e]):
            den = num = roots_used = 0
            for r in range(1, 2 * n, 2):
                if (r - representative) % (8 * e) and (r + representative) % (8 * e):
                    continue
                rho, inv = pow(root, r, p), pow(root, -r, p)
                rb = evaluate(f, inv, p)
                den += evaluate(f, rho, p) * rb
                first = pow(rho, a[1], p) * evaluate(rows[a[0]], rho, p)
                second = pow(rho, b[1], p) * evaluate(rows[b[0]], rho, p)
                num += (first - second) * rb
                roots_used += 1
            assert roots_used * 2 * e == n and den % p
            values.append(num * pow(den, -1, p) % p)
        assert values[0] == values[1] and values[0] != 0

    degrees = (32, 16, 8)
    counts = {e: [[], []] for e in degrees}
    skipped = {e: [] for e in degrees}
    sort_entries = 0
    for f in words:
        f_at = np.array([[evaluate(f, rho, p) for rho in pair] for pair in pairs],
                        dtype=np.uint64)
        # N(g)=sum g(rho)*f(rho^-1), D=sum f(rho)*f(rho^-1).
        # Keep the numerators unnormalized so coarser blocks can add them.
        numer = (mul_mod(raw[:, 0, :], f_at[:, 1, None])
                 + mul_mod(raw[:, 1, :], f_at[:, 0, None])) % mod
        denom = (2 * mul_mod(f_at[:, 0], f_at[:, 1])) % mod
        for e in degrees:
            assert len(denom) == 2 * e
            conductor = 4 * e
            nmiss = 0
            good = [0, 0]
            for j in range(e):
                # Both parent places restrict to the same child place,
                # with characters indexed by the residue modulo 4e up to sign.
                assert (exponents[j] - exponents[j + e]) % conductor == 0
                if not denom[j] or not denom[j + e]:
                    nmiss += 1
                    continue
                # Cross-multiply by the same nonzero product D_plus*D_minus.
                left = mul_mod(numer[j], denom[j + e])
                right = mul_mod(numer[j + e], denom[j])
                base = differential_hit(left[:base_length], right[:base_length])
                sort_entries += base_length
                if base is None:
                    union = differential_hit(left, right)
                    sort_entries += term_count
                else:
                    union = base
                if union is not None:
                    verify_source_difference(f, e, j, union)
                good[0] += int(base is not None)
                good[1] += int(union is not None)
            for k in range(2):
                counts[e][k].append(good[k])
            skipped[e].append(nmiss)
            numer = (numer[:e] + numer[e:]) % mod
            denom = (denom[:e] + denom[e:]) % mod

    threshold = {}
    for e in (64, *degrees):
        h = 1
        while p**h <= 2**(e - 1) * budget**e:
            h += 1
        threshold[e] = h
    assert [threshold[e] for e in (64, *degrees)] == [8, 4, 2, 1]
    print("Inherited source data, original root/rotated-term entries", raw.size,
          "reference sort entries", sort_entries)
    for e in degrees:
        print("child degree", e, "threshold", threshold[e], "omitted by orbit", skipped[e],
              "LLL hits", counts[e][0], "LLL+systematic hits", counts[e][1])
    passes = []
    for k, name in enumerate(("LLL", "LLL+systematic")):
        selected = [i for i, first in enumerate(first_counts[k])
                    if first >= threshold[64] and all(counts[e][k][i] >= threshold[e] for e in degrees)]
        passes.append(selected)
        print(name, "zero-based orbit indices passing all first cuts through degree eight", selected)
    return counts, skipped, passes


def price_reference_leaf(f, e, p, root):
    """Price P intersect f*E on a reference-identified winning branch."""
    n = len(f)
    step = n // (2 * e)
    products = [tuple(f)]
    for j in range(1, e):
        real = [0] * n
        real[j * step], real[n - j * step] = 1, -1
        products.append(multiply(f, real))
    C = fmpz_mat(products).transpose()
    H, U = C.hnf(transform=True)
    assert U * C == H and H.rank() == e and all(not any(row) for row in H.tolist()[e:])
    # U maps the rational span onto the first e coordinate axes. Inverting
    # this unimodular map returns the saturated lattice, including nontrivial
    # cofactors of the source products, before imposing the native prime.
    basis = fmpz_mat(U.inv(integer=True).transpose().tolist()[:e])
    result = price_basis(impose_evaluation(basis, root, p), 100_000)
    assert result["status"] == "exact" and result["rank"] == e
    assert evaluate(result["witness"], root, p) == 0
    return result


def audit128():
    n, p, root, budget = 128, 5_233_184_513, 3_567_123_032, 7
    e = n // 2
    assert pow(root, n, p) == p - 1
    pairs = [(pow(root, j, p), pow(root, -j, p)) for j in range(1, n, 2)]
    systematic = [tuple(r) for r in native_basis(n, p, root)]
    reduced = [tuple(r) for r in reduce_rows(systematic, .99)]
    assert all(evaluate(r, root, p) == 0 for r in reduced + systematic)
    assert min(map(energy, reduced)) > budget and min(map(energy, systematic)) > budget
    lll_menu = rotated_menu(reduced, pairs, n, p)
    systematic_menu = rotated_menu(systematic, pairs, n, p)
    families = [("LLL", lll_menu),
                ("LLL+systematic", [a | b for a, b in zip(lll_menu, systematic_menu)])]
    h = 1
    while p**h <= 2**(e - 1) * budget**e:
        h += 1
    assert h == 8
    # Both menus are frozen before reading the reference words.
    words = []
    for positions in AUDIT128_ORBITS:
        word = [0] * n
        for v in positions:
            word[abs(v) - 1] = 1 if v > 0 else -1
        assert energy(word) == budget and evaluate(word, root, p) == 0
        words.append(tuple(word))
    assert len({min(rotations(w)) for w in words}) == 10
    keys_by_orbit = [[rotated_key(d, n, p) for d in local_directions(w, pairs, p)]
                     for w in words]
    print("n=128 native source audit; delta=.99 LLL once, reduced row energies",
          min(map(energy, reduced)), "through", max(map(energy, reduced)),
          "; required real sites", h, "of", e, "including the native place")
    for name, menus in families:
        sizes = [sum(n if isinstance(key, int) else 1 for key in menu) for menu in menus]
        counts = []
        for keys in keys_by_orbit:
            assert keys[0] == "zero" and all(isinstance(key, int) for key in keys[1:])
            assert "zero" in menus[0]
            counts.append(sum(key is None or key in menu for key, menu in zip(keys, menus)))
        assert counts == [1] * 10
        row_count = n if name == "LLL" else 2 * n
        print(name, "source rows", row_count, "source row/site evaluations", row_count * e,
              "rotation-closed projective menu sizes min/max/sum", min(sizes), max(sizes), sum(sizes),
              "matching sites per minimum orbit", counts)

    counts = two_summand_audit(reduced, systematic, pairs, words, n, p, h)
    assert counts == [[4, 5, 7, 7, 4, 2, 3, 5, 7, 1],
                      [14, 11, 11, 15, 13, 13, 6, 19, 17, 9]]

    _, omitted, passes = inherited_audit128(reduced, systematic, words, counts, n, p, root, budget)
    assert omitted == {32: [1] * 10, 16: [0] * 10, 8: [0] * 10} and passes == [[], [2, 8]]
    for i in passes[1]:
        leaf = price_reference_leaf(words[i], 8, p, root)
        assert leaf["price"] == budget
        print("Reference-identified leaf", i, "exact price", leaf["price"],
              "rank", leaf["rank"], "enumeration nodes", leaf["nodes"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("early", "full", "compare"), default="compare")
    parser.add_argument("--audit128", action="store_true",
                        help="check rotated-menu coverage and inherited real-field cuts on the degree-128 first shell")
    args = parser.parse_args()
    mode = args.mode
    if args.audit128:
        audit128()
    elif mode == "early":
        early_replay()
    elif mode == "full":
        replay()
    else:
        early_matches = early_replay()
        full_matches = replay()
        assert early_matches == full_matches
