"""Decode multiple native norm profiles from one invariant residue panel."""

import argparse
from collections import Counter

from congruence_dither_anchors import SplitBall, energy
from determinant_slack_profile import (
    conjugate,
    embeds,
    evaluate,
    exact_sqrt,
    gram,
    ideal_basis,
    lll_on_gram,
    mul_matrix,
    nearest_plane,
    vec,
    vector_poly,
)
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz
from overflow_difference_jets import ChildMoments
from overflow_profile_refinement import envelope
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_vector_source import polynomial_fit, prefix_feature_gram, trace


def accumulate(table, key, value):
    if key not in table:
        table[key] = value
    else:
        for row, incoming in zip(table[key], value, strict=True):
            for i, digit in enumerate(incoming):
                row[i] += digit


def labeled_side(backend, edges, layer, prime, root, stats, terminal=None):
    states = {
        (0, 0) if terminal is None else terminal: {
            (0, 0): backend.origin(int(terminal is None))
        }
    }
    sites = range(layer) if terminal is None else range(len(edges) - 1, layer - 1, -1)
    for site in sites:
        curr = {}
        pos, neg = pow(root, site, prime), pow(root, -site, prime)
        for source, dest, digit, raw in edges[site]:
            if terminal is not None:
                source, dest, raw = dest, source, -raw
            for (a, b), row in states.get(source, {}).items():
                stats["labeled_arc_updates"] += 1
                new_key = ((a + pos * digit) % prime, (b + neg * digit) % prime)
                moved = backend.move(row, site, digit, raw)
                accumulate(curr.setdefault(dest, {}), new_key, moved)
        states = curr
    return states


def chart_labels(backend, left, right, target, prime, stats):
    labels = {}
    right = {coord: backend.shift(row, target) for coord, row in right.items()}
    for (a, b), prefix in left.items():
        for (c, d), suffix in right.items():
            stats["mark_joins"] += 1
            key = ((a + c) * (b + d)) % prime
            joint = backend.product(prefix, suffix)
            if key not in labels:
                labels[key] = joint
            else:
                for lhs, rhs in zip(labels[key], joint, strict=True):
                    for out, incoming in zip(lhs, rhs, strict=True):
                        for j, entry in enumerate(incoming):
                            out[j] += entry
    return labels


def signed_orbit(word):
    result = set()
    for _ in range(len(word)):
        result.add(word)
        result.add(tuple(-d for d in word))
        word = (-word[-1],) + word[:-1]
    return result


def suffix_tags(backend, edges, layer, bridge, terminal, mod, theta, stats):
    """Suffix moments of the actual chart, indexed by its two physical tags."""
    n = len(edges)
    tape = [None] * (n + 1)
    tape[-1] = {terminal: {(0, 0): backend.origin(1)}}
    for site in range(n - 1, -1, -1):
        table = {}
        a, b = pow(theta, site, mod), pow(theta, -site, mod)
        for source, dest, digit, raw in edges[site]:
            if site == layer and source != bridge:
                continue
            for (c, d), row in tape[site + 1].get(dest, {}).items():
                stats["conditional_arc_updates"] += 1
                key = ((c + a * digit) % mod, (d + b * digit) % mod)
                accumulate(
                    table.setdefault(source, {}),
                    key,
                    backend.move(row, site, digit, raw),
                )
        tape[site] = table
    return tape


def marked_prefix_price(
    backend, degree, fit, metric, moments, prefix, raw, a, b, mark, mod
):
    price = fmpq(0)
    for (c, d), row in moments.items():
        if ((a + c) * (b + d)) % mod != mark:
            continue
        gram = prefix_feature_gram(backend, degree, row, prefix, raw)
        price += trace(metric * fit * gram * fit.transpose())
    return price


def marked_spectral_descent(
    backend, degree, edges, layer, plans, metric, mark, mod, theta, stats
):
    threshold = fmpq(1, 2)
    n = len(edges)
    by_source = []
    for arcs in edges:
        dst = {}
        for source, dest, digit, error in arcs:
            dst.setdefault(source, []).append((dest, digit, error))
        by_source.append(dst)

    # The common envelope normalizes all chart weights of this label at once.
    assert sum(trace(metric * cov) for _, _, _, _, cov in plans) == 2 * n
    for bridge, terminal, target, fit, cov in plans:
        weight = trace(metric * cov)
        if weight < threshold:
            continue
        tape = suffix_tags(backend, edges, layer, bridge, terminal, mod, theta, stats)
        init = (0, 0)
        assert (
            marked_prefix_price(
                backend,
                degree,
                fit,
                metric,
                tape[0][init],
                (),
                -target,
                0,
                0,
                mark,
                mod,
            )
            == weight
        )
        live = [(init, (), -target, 0, 0, weight)]
        for site in range(n):
            children = []
            c, d = pow(theta, site, mod), pow(theta, -site, mod)
            for node, prefix, raw, a, b, parent_price in live:
                subtotal = fmpq(0)
                for dest, digit, error in by_source[site].get(node, ()):
                    suffix = tape[site + 1].get(dest)
                    if not suffix or (site == layer and node != bridge):
                        continue
                    extended = prefix + (digit,)
                    score = raw + error
                    u, v = (a + c * digit) % mod, (b + d * digit) % mod
                    stats["prefix_prices"] += 1
                    price = marked_prefix_price(
                        backend,
                        degree,
                        fit,
                        metric,
                        suffix,
                        extended,
                        score,
                        u,
                        v,
                        mark,
                        mod,
                    )
                    assert price >= 0
                    subtotal += price
                    if price < threshold:
                        continue
                    if site == n - 1:
                        stats["full_words_checked"] += 1
                        if score == 0:
                            return extended
                    else:
                        children.append((dest, extended, score, u, v, price))
                assert subtotal == parent_price
            live = children
    return None


def lift_dyadic_profile(profile, field, prime, root, grade):
    """Finite fixture lift when the only extra prime in the norm is 2."""
    n = field.degree()
    cofactor = exact_sqrt(field.resultant(profile)) / prime
    if cofactor < 1 or cofactor.q != 1:
        return None
    power = int(cofactor.p).bit_length() - 1
    if cofactor != 2**power:
        return None
    lattice = mul_matrix(fmpq_poly([1, -1]) ** power, field) * ideal_basis(
        root, prime, n
    )
    metric = mul_matrix(profile, field).inv()
    reduced = lll_on_gram(lattice, metric)
    if gram(reduced, metric) != fmpq_mat(
        [[int(i == j) for j in range(n)] for i in range(n)]
    ):
        return None
    assert all(reduced[i, 0].q == 1 for i in range(n))
    word = tuple(int(reduced[i, 0]) for i in range(n))
    polynomial = fmpq_poly(list(word))
    assert polynomial * conjugate(polynomial, n) % field == profile
    assert energy(word) == grade and evaluate(polynomial, root, prime) == 0
    return word, cofactor


def decode_labels(matrices, field, prime, root, grade, mod, theta):
    n = field.degree()
    basis = ideal_basis(root, prime, n, real=True)
    output, resolved, bounds = set(), [], {}
    report = Counter()
    for label, cov in sorted(matrices.items()):
        w = envelope(cov)
        bound = exact_sqrt(field.resultant(w))
        bounds[label] = bound / prime
        if bound < prime:
            report["empty"] += 1
            continue
        if bound >= (2 ** (n // 2)) * prime:
            report["determinant_unresolved"] += 1
            continue
        assert all(x > 0 for x in embeds(w, n))
        inverse = mul_matrix(w, field).inv()
        metric = inverse.transpose() * inverse
        profile = vector_poly(nearest_plane(basis, metric, vec(fmpq(3, 4) * w, n)))
        if (
            profile[0] != grade
            or evaluate(profile, theta, mod) != label
            or not all(x > 0 for x in embeds(profile, n))
            or not all(x >= 0 for x in embeds(w - profile, n))
        ):
            report["profile_unresolved"] += 1
            continue
        lifted = lift_dyadic_profile(profile, field, prime, root, grade)
        if lifted is None:
            report["phase_unresolved"] += 1
            continue
        word, cofactor = lifted
        orbit = signed_orbit(word)
        output |= orbit
        resolved.append((label, cofactor, word))
        report["lifted"] += 1
    return output, resolved, report, bounds


def replay(n, prime, root, grade, cap, mod, degree, audit=True):
    assert fmpz(mod).is_prime() and mod != prime and (mod - 1) % (2 * n) == 0
    theta = next(a for a in range(2, mod) if pow(a, n, mod) == mod - 1)
    field = fmpq_poly([1] + [0] * (n - 1) + [1])
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, edges, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    stats = Counter()
    backend = ChildMoments(n + 1, 2 * degree)
    left = labeled_side(backend, edges, layer, mod, theta, stats)
    matrices, plans = {}, {}
    right_cache = {}
    for terminal, target in terminal_targets(edges, prime, scale):
        if terminal not in right_cache:
            right_cache[terminal] = labeled_side(
                backend, edges, layer, mod, theta, stats, terminal
            )
        right = right_cache[terminal]
        for bridge in sorted(left.keys() & right.keys()):
            stats["charts"] += 1
            for mark, joint in chart_labels(
                backend, left[bridge], right[bridge], target, mod, stats
            ).items():
                stats["marked_chart_fits"] += 1
                fit, v = polynomial_fit(joint, degree, list(range(n)))
                matrices[mark] = matrices[mark] + v if mark in matrices else v
                if trace(v):
                    plans.setdefault(mark, []).append(
                        (bridge, terminal, target, fit, v)
                    )
    # Price the spectral source before the independent profile-and-phase route.
    bounds = {
        mark: exact_sqrt(field.resultant(envelope(cov))) / prime
        for mark, cov in matrices.items()
    }
    spectral_output = set()
    spectral_stats = Counter()
    for mark, cov in sorted(matrices.items()):
        if not 1 <= bounds[mark] < 2 ** (n // 2):
            continue
        metric = mul_matrix(envelope(cov), field).inv()
        word = marked_spectral_descent(
            backend,
            degree,
            edges,
            layer,
            plans[mark],
            metric,
            mark,
            mod,
            theta,
            spectral_stats,
        )
        if word is not None:
            part = fmpq_poly(list(word))
            assert energy(word) == grade and evaluate(part, root, prime) == 0
            assert evaluate(part * conjugate(part, n) % field, theta, mod) == mark
            spectral_output |= signed_orbit(word)
    output, resolved, report, _ = decode_labels(
        matrices, field, prime, root, grade, mod, theta
    )
    if audit:
        truth = {f for f in SplitBall(prime, weights, grade).fiber(0, grade) if any(f)}
        assert all(energy(f) == grade for f in truth)
        assert output <= truth
        assert spectral_output <= truth
        if mod in (97, 193) and degree == 1:
            assert spectral_output == output == truth
        for word in truth:
            polynomial = fmpq_poly(list(word))
            mark = evaluate(polynomial * conjugate(polynomial, n) % field, theta, mod)
            assert bounds[mark] >= 1
        print(
            f"audited words={len(truth)}, recovered all={output == truth}", flush=True
        )
    print(
        f"p={prime}, degree={degree}, scale={scale}, width={width}, mod={mod}, "
        f"root={theta}, reached labels={len(matrices)}, result={dict(report)}, "
        f"output={len(output)}, work={dict(stats)}",
        flush=True,
    )
    for label, cofactor, word in resolved:
        print(
            f"label={label}, upper norm ratio={float(bounds[label]):.8f}, "
            f"cofactor={cofactor}, lift={word}",
            flush=True,
        )
    print(
        f"spectral original readout={len(spectral_output)}, "
        f"matches profile route={spectral_output == output}, work={dict(spectral_stats)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=1)
    parser.add_argument("--prime", type=int, default=97)
    args = parser.parse_args()
    if args.degree < 1:
        parser.error("degree must be positive")
    replay(16, 641, 160, 4, 100, args.prime, args.degree)
