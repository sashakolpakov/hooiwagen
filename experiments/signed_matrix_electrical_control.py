"""Exact matrix prefix response for the measured failed p641 chart."""

from collections import Counter
from math import comb

from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_physical_polynomial_source import (
    MarkedMoments,
    fit_vector,
    physical_dictionary,
    source_gram,
)
from overflow_regression_cuts import first_overflow
from signed_prefix_mass_refinement import boundary_poly
from targeted_polynomial_prefix import (
    candidate_charts,
    chart_suffixes,
    compile_marker,
    positive_direction,
    price_prefix,
)


def cross(a, b, features, grade):
    guard = ((0, 1), (2, -1))
    aa = compile_marker(features, a, grade, guard)
    bb = compile_marker(features, b, grade, guard)
    ab = compile_marker(features, a + b, grade, guard)
    return {
        key: value
        for key in aa.keys() | bb.keys() | ab.keys()
        if (value := (ab.get(key, 0) - aa.get(key, 0) - bb.get(key, 0)) / 2)
    }


def matrix_frequency(marks, suffix, depth):
    n = len(marks)
    output = {}
    for i, row in enumerate(marks):
        for j, pol in enumerate(row):
            for key, value in boundary_poly(pol, suffix, depth).items():
                if key not in output:
                    output[key] = fmpq_mat(n, n)
                output[key][i, j] = value
    return output


def response(pencil, inverse):
    terms = list(pencil.items())
    output = {}
    for i, ((a, d), left) in enumerate(terms):
        partial = left * inverse
        for j, ((b, e), right) in enumerate(terms[: i + 1]):
            value = partial * right
            if i != j:
                value += value.transpose()
            key = tuple(sorted(a + b)), d + e
            if value:
                if key not in output:
                    output[key] = value
                else:
                    output[key] += value
    return {key: v for key, v in output.items() if v}


def cached_response(edges, depth, bridge_layer, bridge, marks, ordinary, inverse, work):
    tape = [None] * (depth + 1)
    tape[depth] = {
        state: response(matrix_frequency(marks, tail, depth), inverse)
        for state, tail in ordinary[depth].items()
    }
    for site in range(depth - 1, -1, -1):
        layer = {}
        for src, dest, digit, error in edges[site]:
            if dest not in tape[site + 1] or (site == bridge_layer and src != bridge):
                continue
            work["matrix_arcs"] += 1
            output = layer.setdefault(src, {})
            for (monomial, power), matrix in tape[site + 1][dest].items():
                at = monomial.count(site)
                if at and not digit:
                    continue
                fixed = tuple(i for i in monomial if i != site)
                for j in range(power + 1) if error else (power,):
                    factor = comb(power, j) * digit**at * error ** (power - j)
                    if factor:
                        term = factor * matrix
                        key = fixed, j
                        if key not in output:
                            output[key] = term
                        else:
                            output[key] += term
        tape[site] = {
            a: {tag: mat for tag, mat in pol.items() if mat} for a, pol in layer.items()
        }
    work["matrix_polynomial_terms"] = sum(len(c) for row in tape for c in row.values())
    return tape


def evaluate(pencil, physical, score, n):
    result = fmpq_mat(n, n)
    for (word, degree), mass in pencil.items():
        factor = score**degree
        for i in word:
            factor *= physical[i]
        if factor:
            result += factor * mass
    return result


def run():
    n, p, omega, grade, cap = 16, 641, 160, 4, 100
    w = tuple((pow(omega, j, p) + p // 2) % p - p // 2 for j in range(n))
    scale, live, raw, _, width = first_overflow(w, p, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    edges, candidates = candidate_charts(raw, live, p, scale, layer, work)
    _, terminal, bridge, target = next(
        row[:4] for row in candidates if row[1:4] == ((4, 1), (2, 64), 0)
    )
    backend = MarkedMoments(2, 4)
    left = backend.side(edges, layer, work)[bridge]
    right = backend.side(edges, layer, work, terminal)[bridge]
    moment = backend.join(left, right, layer, target)

    def loss(mark, k):
        return moment(mark, k + 2) - moment(mark, k)

    features, residual, _ = fit_vector(
        loss, n, 1, physical_dictionary(n, 1), grade, work
    )
    unguarded = residual * source_gram(moment, features) * residual.transpose()
    rref, rank = unguarded.rref()
    active = [next(j for j in range(n) if rref[i, j]) for i in range(rank)]
    residual = fmpq_mat([residual.tolist()[i] for i in active])
    failing = -(residual * source_gram(loss, features) * residual.transpose()) / grade
    assert positive_direction(failing) is None
    eps = fmpq(1, 2**24)
    metric = fmpq_mat(
        [[eps * int(i == j) - failing[i, j] for j in range(rank)] for i in range(rank)]
    ).inv()
    vectors = [fmpq_mat([row]) for row in residual.tolist()]
    marks = [[cross(a, b, features, grade) for b in vectors] for a in vectors]
    union = {tag: 1 for row in marks for poly in row for tag in poly}
    suffix = chart_suffixes(backend, edges, layer, bridge, terminal, union, work)
    start = (0, 0)
    assert (
        fmpq_mat(
            [
                [
                    price_prefix(backend, pol, suffix[0][start], (), -target)
                    for pol in row
                ]
                for row in marks
            ]
        )
        == failing
    )
    dep = n // 2
    tape = cached_response(edges, dep, layer, bridge, marks, suffix, metric, work)
    q = evaluate(tape[0][start], (), -target, rank)
    detector = q + failing
    cert = positive_direction(detector)
    assert cert is not None
    root_gap = (cert * detector * cert.transpose())[0, 0]
    directions = 0
    prefix, score, node = (), -target, start
    direction = None
    for site in range(n):
        candidates = []
        for source, dest, digit, raw_score in edges[site]:
            if (
                node != source
                or dest not in suffix[site + 1]
                or (site == layer and node != bridge)
            ):
                continue
            extension = prefix + (digit,)
            raw = score + raw_score
            cc = fmpq_mat(
                [
                    [
                        price_prefix(
                            backend, poly, suffix[site + 1][dest], extension, raw
                        )
                        for poly in row
                    ]
                    for row in marks
                ]
            )
            work["matrix_prefix_prices"] += 1
            if direction is not None:
                candidates.append(
                    (
                        (direction * cc * direction.transpose())[0, 0],
                        dest,
                        extension,
                        raw,
                    )
                )
                continue
            witness = positive_direction(cc)
            if witness is not None:
                direction = witness
                directions += 1
                node, prefix, score = dest, extension, raw
                break
            if site + 1 <= dep:
                qq = evaluate(tape[site + 1].get(dest, {}), extension, raw, rank)
                if positive_direction(cc + qq) is not None:
                    candidates.append((fmpq(1), dest, extension, raw))
        else:
            price, node, prefix, score = max(candidates)
            assert price > 0
        if direction is None:
            assert site + 1 < dep
    assert score == 0 and directions == 1 and energy(prefix) == grade
    assert sum(d * a for d, a in zip(prefix, w)) % p == 0
    truth = {x for x in SplitBall(p, w, grade).fiber(0, grade) if any(x)}
    assert prefix in truth and len(truth) == 96
    print(
        f"p={p}, width={width}, failed chart rank={rank}, depth={dep}, "
        f"positive response witness={float(root_gap):.9g}, word={prefix}, "
        f"oracle work={dict(work)}"
    )


if __name__ == "__main__":
    run()
