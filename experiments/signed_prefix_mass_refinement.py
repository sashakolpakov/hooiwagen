"""Refine a failed signed fit using exact squared physical-prefix masses."""

import argparse
from collections import Counter, defaultdict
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
from targeted_polynomial_prefix import (
    candidate_charts,
    chart_suffixes,
    compile_marker,
    positive_direction,
    price_prefix,
)


def square(poly):
    output = defaultdict(fmpq)
    terms = list(poly.items())
    for j, ((a, d), value) in enumerate(terms):
        for i, ((b, e), other) in enumerate(terms[: j + 1]):
            key = tuple(sorted(a + b)), d + e
            output[key] += value * other * (1 if i == j else 2)
    return {key: v for key, v in output.items() if v}


def boundary_poly(marker, suffix, depth):
    output = defaultdict(fmpq)
    for (mark, k), value in marker.items():
        head = tuple(i for i in mark if i < depth)
        tail = tuple(i for i in mark if i >= depth)
        row = suffix.get(tail)
        if row is None:
            continue
        for j in range(k + 1):
            z = value * comb(k, j) * row[j]
            if z:
                output[head, k - j] += z
    return {key: v for key, v in output.items() if v}


def substitute(at, poly, digit, change, output):
    for (mark, k), value in poly.items():
        power = mark.count(at)
        if not digit and power:
            continue
        fixed = value * digit**power
        keep = tuple(i for i in mark if i != at)
        for j in range(k + 1) if change else [k]:
            contribution = fixed * comb(k, j) * change ** (k - j)
            if contribution:
                output[keep, j] += contribution


def square_tape(edges, depth, bridge_layer, bridge, marker, ordinary, work):
    tape = [None] * (depth + 1)
    tape[depth] = {
        node: square(boundary_poly(marker, row, depth))
        for node, row in ordinary[depth].items()
    }
    for site in range(depth - 1, -1, -1):
        here = {}
        for source, dest, digit, error in edges[site]:
            if dest not in tape[site + 1] or (
                site == bridge_layer and source != bridge
            ):
                continue
            work["square_arc_updates"] += 1
            at = here.setdefault(source, defaultdict(fmpq))
            substitute(site, tape[site + 1][dest], digit, error, at)
        tape[site] = {
            state: {tag: v for tag, v in pol.items() if v}
            for state, pol in here.items()
        }
    work["square_polynomial_terms"] += sum(
        len(poly) for layer in tape for poly in layer.values()
    )
    return tape


def evaluate(poly, physical, score):
    total = fmpq(0)
    for (mark, k), value in poly.items():
        term = value * score**k
        for i in mark:
            term *= physical[i]
        total += term
    return total


def locate(
    backend, edges, layer, bridge, target, marker, ordinary, qtape, depth, root, work
):
    routes = []
    for arcs in edges:
        block = {}
        for a, b, d, g in arcs:
            block.setdefault(a, []).append((b, d, g))
        routes.append(block)
    start = (0, 0)
    parent = start, (), -target, root
    while len(parent[1]) < len(edges):
        node, prefix, score, mass = parent
        i = len(prefix)
        children = []
        for dest, digit, change in routes[i].get(node, ()):
            if dest not in ordinary[i + 1] or (i == layer and node != bridge):
                continue
            next_prefix = prefix + (digit,)
            shift = score + change
            value = price_prefix(
                backend, marker, ordinary[i + 1][dest], next_prefix, shift
            )
            work["signed_prefix_prices"] += 1
            children.append((dest, next_prefix, shift, value))
        assert sum(c[-1] for c in children) == mass
        positive = [c for c in children if c[-1] > 0]
        if positive:
            parent = max(positive, key=lambda c: c[-1])
        else:
            assert mass <= 0 and i < depth
            preserved = []
            for state, path, shift, t in children:
                q = evaluate(qtape[i + 1].get(state, {}), path, shift)
                work["square_prefix_prices"] += 1
                if q > t * t:
                    preserved.append((state, path, shift, t))
            assert preserved
            parent = preserved[0]
    assert parent[2] == 0 and parent[3] > 0
    return parent[1]


def replay(n, prime, omega, grade, cap, physical_order):
    weights = tuple(
        (pow(omega, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, raw, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    work = Counter()
    edges, candidates = candidate_charts(raw, live, prime, scale, layer, work)
    degree = 1
    bank = physical_dictionary(n, physical_order)
    backend = MarkedMoments(2 * physical_order, 2 * degree + 2)
    left = backend.side(edges, layer, work)
    rights = {}
    word = None
    for option in candidates:
        population, terminal, bridge, target = option[:4]
        if terminal not in rights:
            rights[terminal] = backend.side(edges, layer, work, terminal)
        moment = backend.join(left[bridge], rights[terminal][bridge], layer, target)

        def loss(mark, k, moment=moment):
            return moment(mark, k + 2) - moment(mark, k)

        features, residual, _ = fit_vector(loss, n, degree, bank, grade, work)
        gram = source_gram(loss, features)
        signed = -(residual * gram * residual.transpose())
        if positive_direction(signed) is not None:
            work["already_positive"] += 1
            continue
        work["failed_angular"] += 1
        picks = [("trace", residual)]
        for j in range(n):
            if signed[j, j]:
                picks.append((f"coordinate{j}", fmpq_mat([residual.tolist()[j]])))
        if signed.det():
            inv = (-signed).inv()
            for j in range(n):
                direction = fmpq_mat([[inv[i, j] for i in range(n)]])
                picks.append((f"adjoint{j}", direction * residual))
        for mark_name, vector in picks:
            marker = compile_marker(features, vector, grade, ((0, 1), (2, -1)))
            if not marker:
                continue
            ordinary = chart_suffixes(
                backend, edges, layer, bridge, terminal, marker, work
            )
            root = price_prefix(backend, marker, ordinary[0][0, 0], (), -target)
            assert root <= 0
            for depth in (n, n // 2):
                work["square_tests"] += 1
                qtape = square_tape(edges, depth, layer, bridge, marker, ordinary, work)
                qroot = evaluate(qtape[0].get((0, 0), {}), (), -target)
                if qroot <= root * root:
                    continue
                word = locate(
                    backend,
                    edges,
                    layer,
                    bridge,
                    target,
                    marker,
                    ordinary,
                    qtape,
                    depth,
                    root,
                    work,
                )
                print(
                    f"p={prime}, width={width}, failed chart={terminal, bridge, target}, "
                    f"population={population}, marker={mark_name}, depth={depth}, "
                    f"T={float(root):.8g}, Q={float(qroot):.8g}, "
                    f"Q/T²={float(qroot / root**2) if root else 'infinite'}, word={word}",
                    flush=True,
                )
                break
            if word is not None:
                break
        if word is not None:
            break
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert not word or word in truth and energy(word) == grade
    print(
        f"p={prime}, expected first-grade native={len(truth)}, recovered={word is not None}, work={dict(work)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=range(3), default=0)
    parser.add_argument("--physical-degree", type=int, default=1)
    args = parser.parse_args()
    fixtures = (
        (8, 337, 191, 6, 45),
        (16, 641, 160, 4, 100),
        (16, 47809, 21588, 8, 500),
    )
    replay(*fixtures[args.case], args.physical_degree)
