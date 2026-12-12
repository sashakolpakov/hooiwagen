"""Price native rational binomial denominators from input LLL references. Requires python-flint.

Search (u + v X^d) f = s g for [u:v] in P^1(Q), s in Q*, and native f
through the strict input-row energy cap. Root rotations of the numerator need
no additional search: they rotate the output and preserve its native energy.
The default prime was the 25th split prime tested starting at 2^32. The feature
and global-minimum checks run after discovery.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import comb, gcd, isqrt
from flint import fmpz, fmpz_mat, fmpz_poly


def energy(word):
    return sum(x * x for x in word)


def evaluate(word, root, modulus):
    value = 0
    for coefficient in reversed(word):
        value = (value * root + coefficient) % modulus
    return value


def native_basis(n, p, omega):
    inverse = pow(pow(omega, n - 1, p), -1, p)
    rows = [[int(i == j) for j in range(n - 1)] + [-pow(omega, i, p) * inverse % p]
            for i in range(n - 1)]
    rows.append([0] * (n - 1) + [p])
    return rows


def integer_rows(matrix):
    return [[int(x) for x in row] for row in matrix.tolist()]


def reduce_rows(rows, delta):
    reduced, change = fmpz_mat(rows).lll(delta=delta, eta=.51, gram="exact", transform=True)
    assert abs(change.det()) == 1 and change * fmpz_mat(rows) == reduced
    return integer_rows(reduced)


def rotate(word, d):
    n = len(word)
    d %= 2*n
    if d >= n:
        return [-x for x in rotate(word, d - n)]
    if not d:
        return list(word)
    return [-x for x in word[-d:]] + list(word[:-d])


def rational_roots(poly):
    if poly.degree() < 1:
        return set()
    return {Fraction(-int(f[0]), int(f[1])) for f, _ in poly.factor()[1] if f.degree() == 1}


def exact_line(word, p, omega, bound):
    divisor = gcd(*word)
    if not divisor:
        raise ValueError("expected a nonzero physical ray")
    primitive = [x // divisor for x in word]
    if next(x for x in primitive if x) < 0:
        primitive = [-x for x in primitive]
    multiplier = p if evaluate(primitive, omega, p) else 1
    q = multiplier**2 * energy(primitive)
    if q > bound:
        return None
    return [multiplier * x for x in primitive]


def pencil(reference, step, p, omega, cap):
    n = len(reference)
    degree = n // gcd(n, step)
    assert degree >= 2 and 0 < step < n
    columns = [reference]
    for _ in range(1, degree):
        columns.append([-x for x in rotate(columns[-1], step)])
    polynomials = [fmpz_poly(list(column)) for column in zip(*columns)]
    # The geometric powers are independent, as is their product with nonzero g.
    # Lower-degree physical coordinate polynomials reduce the factoring cost.
    indices = sorted((j for j in range(n) if polynomials[j]),
                     key=lambda j: (polynomials[j].degree(), j))
    first = polynomials[indices[0]]
    second = next(polynomials[j] for j in indices[1:]
                  if first * polynomials[j].leading_coefficient()
                  != polynomials[j] * first.leading_coefficient())
    # Both chosen physical coordinates can vanish at a legitimate finite t.
    # Those parameters occur among the rational roots of their gcd.
    shapes = rational_roots(first.gcd(second))
    factorizations = 0
    # Only the primitive ratio of two physically bounded OUTPUT entries is enumerated.
    for a in range(isqrt(cap) + 1):
        radius = isqrt(cap - a*a)
        for b in range(-radius, radius + 1):
            if gcd(a, b) != 1 or (a == 0 and b < 0):
                continue
            shapes.update(rational_roots(b * first - a * second))
            factorizations += 1
    passing = []
    for shape in [None] + sorted(shapes):
        if shape is None:
            ray = rotate(reference, -step)
            u, v = 0, 1
        else:
            u, v = shape.denominator, shape.numerator
            # Homogenized geometric inverse of 1+tX^step up to a nonzero scalar.
            weights = [v**k * u**(degree - 1 - k) for k in range(degree)]
            ray = [sum(x * c for x, c in zip(entry, weights)) for entry in zip(*columns)]
        word = exact_line(ray, p, omega, cap)
        if word is None:
            continue
        left = [u*x + v*y for x, y in zip(word, rotate(word, step))]
        lead = next(k for k, x in enumerate(reference) if x)
        scale = Fraction(left[lead], reference[lead])
        assert scale and all(a == scale * b for a, b in zip(left, reference))
        assert evaluate(word, omega, p) == 0
        passing.append((energy(word), word, (u, v), str(scale)))
    return passing, {"coordinate_ratio_polynomials": factorizations, "gcd_polynomials": 1,
                     "rational_shape_roots": len(shapes), "rays_priced": len(shapes) + 1}


def gram_minors(rows):
    """Compute GS numerators and leading Gram determinants without fractions."""
    matrix = fmpz_mat(rows)
    gram = [list(map(int, row)) for row in (matrix * matrix.transpose()).tolist()]
    minors = [1]
    for k in range(len(rows)):
        pivot = gram[k][k]
        previous = minors[-1]
        assert pivot > 0
        minors.append(pivot)
        for i in range(k + 1, len(rows)):
            for j in range(k + 1, i + 1):
                numerator = pivot * gram[i][j] - gram[i][k] * gram[j][k]
                assert numerator % previous == 0
                gram[i][j] = numerator // previous
    return gram, minors


def sphere(rows, bound, limit):
    """Return the first nonzero hit, actual node count, and whether the budget ran out."""
    if not rows:
        return None, 1, False
    gram, minors = gram_minors(rows)
    rank = len(rows)
    coefficients = [0] * rank
    nodes = 0

    class BudgetReached(Exception):
        pass

    def visit(j, spent):
        nonlocal nodes
        if nodes == limit:
            raise BudgetReached
        nodes += 1
        if j < 0:
            return tuple(coefficients) if spent else None
        # spent is the tail energy multiplied by minors[j+1]. One step
        # changes that denominator to minors[j], keeping every radius exact.
        det = minors[j + 1]
        previous = minors[j]
        shift = sum(coefficients[i] * gram[i][j] for i in range(j + 1, rank))
        radius = isqrt((bound * det - spent) * previous)
        lo, hi = -((radius + shift) // det), (radius - shift) // det
        left = -shift // det
        right = left + 1
        while left >= lo or right <= hi:
            if right > hi or (left >= lo and abs(det * left + shift) <= abs(det * right + shift)):
                value = left
                left -= 1
            else:
                value = right
                right += 1
            coefficients[j] = value
            numerator = previous * spent + (det * value + shift) ** 2
            assert numerator % det == 0
            hit = visit(j - 1, numerator // det)
            if hit is not None:
                return hit
        return None

    try:
        hit = visit(rank - 1, 0)
    except BudgetReached:
        return None, nodes, True
    if hit is None:
        return None, nodes, False
    word = [sum(x * y for x, y in zip(hit, column)) for column in zip(*rows)]
    assert 0 < energy(word) <= bound
    return word, nodes, False


def collision_degree_bound(n, p, t, collisions, energy_cap):
    h = 0
    norm_cap = (2 * energy_cap) ** n
    while p ** (h + 1) <= norm_cap:
        h += 1
    bound = None
    if t > h and collisions > n * h:
        bound = min(n, n * (t - h) // (collisions - n * h))
    return {"feature_energy_cap": energy_cap, "minor_zero_bound": h,
            "projective_field_degree_upper_bound": bound}


def signed_feature_counts(reference, sign, word, stepped_word, sites, p):
    """Direct residue test for the unscaled features (sign*g-x, X^d*x)."""
    first = [sign * g - x for g, x in zip(reference, word)]
    labels = Counter()
    for r in sites:
        a, b = evaluate(first, r, p), evaluate(stepped_word, r, p)
        if a:
            labels[1, b * pow(a, -1, p) % p] += 1
        elif b:
            labels[0, 1] += 1
    return sum(labels.values()), sum(count**2 for count in labels.values()), labels


def blind_signed_monic(refs, ids, steps, p, omega, cap):
    """Select signed monic charts using the collision threshold before pricing."""
    n = len(refs[0])
    # At the prescribed native root both features vanish for every native word.
    # A qualifying pair thus has exactly n-1 nonzero rows if it has at least t_min.
    t_min = n - 1
    collision_min = t_min**2
    sites = [pow(omega, 2*j + 1, p) for j in range(n)]
    gates = {j: collision_degree_bound(n, p, t_min, collision_min, 2 * (energy(refs[j]) + cap))
             for j in ids}
    statuses = Counter({"rational": 0, "insufficient_collision_bound": 0, "other_degree_bound": 0})
    for gate in gates.values():
        degree = gate["projective_field_degree_upper_bound"]
        if degree == 1:
            statuses["rational"] += 1
        elif degree is None:
            statuses["insufficient_collision_bound"] += 1
        else:
            statuses["other_degree_bound"] += 1
    counts = Counter({"skipped_signed_charts_insufficient_gate": 0,
                      "skipped_signed_charts_unimplemented_degree": 0})
    result = {"prospective_nonzero_roots": t_min, "prospective_ordered_collisions": collision_min,
              "reference_gate_counts": dict(statuses), "counts": counts,
              "eligible_degree_bounds_searched": [1], "both_reference_signs": True}
    for step in steps:
        for j in ids:
            gate = gates[j]
            degree = gate["projective_field_degree_upper_bound"]
            counts["unsigned_charts_visited"] += 1
            if degree != 1:
                counts["skipped_signed_charts_insufficient_gate" if degree is None else
                       "skipped_signed_charts_unimplemented_degree"] += 2
                continue
            # Both reference signs have the same projective rays. Share their one price.
            counts["signed_charts_priced"] += 2
            hits, work = pencil(refs[j], step, p, omega, cap)
            counts.update(work)
            matched = []
            for _, y, (u, v), scale_text in hits:
                if not u:
                    continue
                scale = Fraction(scale_text)
                multiplier = Fraction(u) / scale
                # y generates the entire native intersection with its rational ray.
                if multiplier.denominator != 1 or multiplier**2 * energy(y) > cap:
                    counts["ineligible_monic_rescalings"] += 1
                    continue
                for sign in (-1, 1):
                    word = [sign * multiplier.numerator * a for a in y]
                    q = energy(word)
                    assert 0 < q <= cap and not evaluate(word, omega, p)
                    stepped = rotate(word, step)
                    assert all(u * (sign*g - x) == v*z for g, x, z in zip(refs[j], word, stepped))
                    t, collisions, labels = signed_feature_counts(refs[j], sign, word, stepped, sites, p)
                    counts["signed_candidates_checked"] += 1
                    if t >= t_min and collisions >= collision_min:
                        matched.append((q, sign, word, u, v, t, collisions, labels))
            if matched:
                q, sign, word, u, v, t, collisions, labels = min(matched, key=lambda x: x[:5])
                result.update({"found": True, "reference_index_zero_based": j, "reference_sign": sign,
                               "reference_energy": energy(refs[j]), "step": step, "input_gate": gate,
                               "recovered_ratio_v_over_u": str(Fraction(v, u)),
                               "nonzero_roots": t, "ordered_collisions_including_self": collisions,
                               "projective_labels": sorted([list(k), count] for k, count in labels.items()),
                               "squared_energy": q, "word": word})
                return result
    result["found"] = False
    return result


def feature_audit(f, g, step, u, v, scale, p, omega, search_cap):
    """Check the recovered feature pair in ordinary split-ring coordinates."""
    n = len(f)
    sites = [pow(omega, 2*j + 1, p) for j in range(n)]
    assert len(set(sites)) == n
    # Clear the recovered rational s in (s*g-u*f, X^d*f).
    first = [scale.numerator * y - scale.denominator * u * x for x, y in zip(f, g)]
    second = [scale.denominator * x for x in rotate(f, step)]
    assert first == [v * x for x in second]
    values = {r: (evaluate(first, r, p), evaluate(second, r, p)) for r in sites}

    def key(pair):
        a, b = pair
        if a:
            return (1, b * pow(a, -1, p) % p)
        return (0, 1) if b else None

    def summarize(orbit):
        labels = Counter(key(values[r]) for r in orbit)
        zero = labels.pop(None, 0)
        ranks = Counter()
        two_nonzero = 0
        for r in orbit:
            left, right = values[r], values[pow(r, 5, p)]
            det = (left[0]*right[1] - left[1]*right[0]) % p
            ranks[2 if det else int(any(left) or any(right))] += 1
            two_nonzero += int(any(left) and any(right))
        pairs = sum(comb(count, 2) for count in labels.values())
        return {"starts": len(orbit), "zero_rows": zero,
                "nonzero_projective_labels": sorted([list(k), count] for k, count in labels.items()),
                "unordered_distinct_collisions": pairs,
                "ordered_distinct_collisions": 2*pairs,
                "ordered_collisions_including_self": 2*pairs + len(orbit) - zero,
                "two_row_folded_rank_histogram": dict(sorted(ranks.items())),
                "two_nonzero_rows_in_window": two_nonzero}

    unseen = set(sites)
    orbits = []
    for start in sites:
        if start not in unseen:
            continue
        orbit = []
        r = start
        while r in unseen:
            unseen.remove(r)
            orbit.append(r)
            r = pow(r, 5, p)
        assert r == start and len(orbit) == n // 2
        orbits.append(summarize(orbit))
    total = summarize(sites)
    t = n - total["zero_rows"]
    collisions = total["ordered_collisions_including_self"]
    # Once the signed chart is specified, this bound only needs g and the input cap.
    first_cap = 2 * (scale.numerator**2 * energy(g) + (scale.denominator * u)**2 * search_cap)
    chart_cap = max(first_cap, scale.denominator**2 * search_cap)
    return {"ordinary_ring_evaluations": total, "sigma5_orbits": orbits,
            "zero_roots": [r for r in sites if not any(values[r])],
            "nonzero_roots_t": t,
            "realized_cap_test": collision_degree_bound(n, p, t, collisions, max(energy(first), energy(second))),
            "signed_chart_cap_test": collision_degree_bound(n, p, t, collisions, chart_cap)}


def run(n=32, p=4294981441, omega=1806468881, max_degree=8, pool=None, audit_nodes=10_000_000):
    if n < 4 or n & (n-1) or p < 3 or not fmpz(p).is_prime() or pow(omega, n, p) != p-1:
        raise ValueError("expected a dyadic degree and an order-2n root at an odd split prime")
    if max_degree < 2 or (pool is not None and not 1 <= pool <= n) or audit_nodes < 0:
        raise ValueError("invalid chart or audit budget")
    omega %= p
    native = native_basis(n, p, omega)
    refs = reduce_rows(native, .75)
    bounds = list(map(energy, refs))
    cap = min(bounds) - 1
    ids = sorted(range(n), key=lambda i: (bounds[i], i))[:pool]
    steps = sorted((d for d in range(1, n) if n // gcd(n, d) <= max_degree),
                   key=lambda d: (n // gcd(n, d), d))
    costs = Counter()
    result = {"n": n, "p": p, "omega": omega, "full_input_basis_least_row": cap + 1,
              "discovery_cap": cap, "dictionary_steps": steps, "dictionary_reference_order": ids,
              "maximum_half_order": max_degree, "costs": costs}
    # This search receives only the original reference dictionary and pre-specified
    # thresholds. The unrestricted pencil search below runs independently afterwards.
    result["blind_signed_monic"] = blind_signed_monic(refs, ids, steps, p, omega, cap)
    for d in steps:
        for j in ids:
            hits, work = pencil(refs[j], d, p, omega, cap)
            costs["charts"] += 1
            costs.update(work)
            if not hits:
                continue
            q, f, denominator, scalar_text = min(hits)
            u, v = denominator
            scale = Fraction(scalar_text)
            assert all(f != rotate(row, k) for row in refs for k in range(2*n))
            result.update({"found": True, "reference_index_zero_based": j, "reference_energy": bounds[j],
                           "step": d, "denominator_coefficients": [u, v], "numerator_scalar": str(scale),
                           "word": f, "squared_energy": q, "outside_all_reference_orbits": True,
                           "features": feature_audit(f, refs[j], d, u, v, scale, p, omega, cap)})
            direct = reduce_rows(native, .99)
            result["direct_099_least_row"] = min(map(energy, direct))
            if audit_nodes:
                shorter, nodes, aborted = sphere(direct, q-1, audit_nodes)
                if shorter is not None:
                    assert 0 < energy(shorter) < q and evaluate(shorter, omega, p) == 0
                result["original_lower_check"] = {"cap": q-1, "nodes": nodes,
                                                  "exhausted": not aborted and shorter is None,
                                                  "shorter_word": shorter, "budget_reached": aborted}
            return result
    result["found"] = False
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--n", type=int, default=32)
    cli.add_argument("--p", type=int, default=4294981441)
    cli.add_argument("--omega", type=int, default=1806468881)
    cli.add_argument("--max-degree", type=int, default=8)
    cli.add_argument("--pool", type=int)
    cli.add_argument("--audit-nodes", type=int, default=10_000_000)
    args = cli.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.max_degree, args.pool, args.audit_nodes),
                     sort_keys=True))
