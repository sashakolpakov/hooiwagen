"""Close a stalled carry by sharing short lifts of auxiliary cosets.

Projection from the kernel of [h,-M] onto the physical coordinates is
bijective onto {z: h.z == 0 mod M}. The discarded coordinate is determined
by z and is never charged in the physical norm. The same projection of a
Bezout lift gives all affine cosets with attainable residues.

For each actual boundary vertex pair, circular bitsets compute attainable
endpoint differences and middle residues. Their intersection supplies all
necessary labels without expanding raw boundary pairs. Open at most the
declared number of exact ellipsoid nodes per occupied coset. Each gap lift
is checked in the trimmed graph, then its exact raw score gives hash
lookups in the smaller original boundary buckets. Counts multiply the
original boundary multiplicities. Every complete path has one endpoint
pair, one middle word and one residual, including when lifts are reused
across several endpoint pairs or grades.

A refused residue can split into its two classes modulo twice the modulus.
The child kernel is shared across all splits at the same depth. Refining a
bin requires no new bitset table. Zero-count completed leaves supply actual
exclusions even when other bins still refuse.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt

from affine_carry_geometry import (
    bridge_count,
    centered_integers,
    literal_audit,
    rational_interval,
)
from congruence_dither_anchors import dot, energy, native_rows
from flint import fmpz_mat
from snapped_halfspace_histograms import SnappedHistogram, digit_graph
from threshold_contact_join import contact_join, prepare_contact


class ModularKernel:
    def __init__(self, row, modulus):
        self.row, self.modulus = tuple(row), modulus
        hnf, transform = fmpz_mat([[a] for a in [*row, -modulus]]).hnf(transform=True)
        self.divisor = int(hnf[0, 0])
        lifts = [tuple(map(int, v[:-1])) for v in transform.tolist()]
        self.lift = lifts[0]
        reduced = fmpz_mat(lifts[1:]).lll(delta=0.99, eta=0.51, gram="exact")
        self.basis = [tuple(map(int, v)) for v in reduced.tolist()]
        self.gs, self.norms, self.mu = [], [], []
        for basis_row in self.basis:
            coeff = [dot(basis_row, u) / q for u, q in zip(self.gs, self.norms)]
            orth = tuple(
                Fraction(a) - sum(c * u[j] for c, u in zip(coeff, self.gs))
                for j, a in enumerate(basis_row)
            )
            self.gs.append(orth)
            self.norms.append(energy(orth))
            self.mu.append(coeff)

    def lift_ball(self, residue, cap, node_cap, work):
        if residue % self.divisor:
            return []
        origin = tuple(x * (residue // self.divisor) for x in self.lift)
        for row, orth, q in reversed(list(zip(self.basis, self.gs, self.norms))):
            shift = round(-dot(origin, orth) / q)
            origin = tuple(a + shift * b for a, b in zip(origin, row))
        work["cosets"] += 1
        if 4 * cap < min(self.norms):
            work["nearest_only"] += 1
            return [origin] if energy(origin) <= cap else []

        centers = [dot(origin, u) / q for u, q in zip(self.gs, self.norms)]
        digits = [0] * len(centers)
        words = []
        nodes = 0

        def visit(i, budget):
            nonlocal nodes
            if nodes == node_cap:
                return False
            nodes += 1
            if i < 0:
                word = tuple(
                    x + dot(digits, col) for x, col in zip(origin, zip(*self.basis))
                )
                assert (
                    energy(word) <= cap
                    and dot(word, self.row) % self.modulus == residue
                )
                words.append(word)
                return True
            center = -centers[i] - sum(
                self.mu[j][i] * digits[j] for j in range(i + 1, len(digits))
            )
            lo, hi = rational_interval(center, budget / self.norms[i])
            for d in centered_integers(lo, hi, center.numerator, center.denominator):
                digits[i] = d
                if not visit(i - 1, budget - self.norms[i] * (d - center) ** 2):
                    return False
            return True

        complete = visit(len(digits) - 1, cap)
        work["geometry_nodes"] += nodes
        if not complete:
            work["refused"] += 1
            return None
        return words


def bit_indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def endpoint_tables(frontier, modulus, reflect=0):
    buckets = defaultdict(lambda: defaultdict(dict))
    residues = defaultdict(int)
    for (v, key), data in frontier.items():
        r = (reflect - key) % modulus
        residues[v] |= 1 << r
        buckets[v][r][key] = data
    return buckets, residues


def close_bridge(
    raw,
    middle,
    forward,
    backward,
    target,
    modulus,
    node_cap=64,
    share_grades=False,
    refine_depth=0,
    retain_cuts=False,
):
    """Acquire middle residue labels without emitting complete boundary pairs."""
    start = len(next(iter(forward.values()))[1])
    coefficient = raw[start : start + len(middle)]
    assert all(
        weight == a * digit
        for a, layer in zip(coefficient, middle, strict=True)
        for moves in layer.values()
        for _, digit, weight in moves
    )
    work = Counter()
    mask = (1 << modulus) - 1

    def shifted(bits, r):
        r %= modulus
        return ((bits << r) | (bits >> (modulus - r))) & mask

    left, left_residues = endpoint_tables(forward, modulus)
    right, right_residues = endpoint_tables(backward, modulus, target)
    plans = defaultdict(list)
    for u, lbits in left_residues.items():
        attainable = {u: 1}
        for layer in middle:
            new = defaultdict(int)
            for v, bits in attainable.items():
                for w, _, offset in layer.get(v, ()):
                    new[w] |= shifted(bits, offset)
                    work["arc_bitsets"] += 1
            attainable = new
        for v, middle_bits in attainable.items():
            rbits = right_residues.get(v, 0)
            if not rbits:
                continue
            a, b = sorted((lbits, rbits), key=int.bit_count)
            sum_bits = 0
            for r in bit_indices(a):
                sum_bits |= shifted(b, r)
                work["endpoint_rotations"] += 1
            for r in bit_indices(sum_bits & middle_bits):
                plans[v[0] - u[0], r].append((u, v))
                work["endpoint_plans"] += 1

    kernels = {modulus: ModularKernel(coefficient, modulus)}
    transitions = [
        {(u, digit): v for u, moves in layer.items() for v, digit, _ in moves}
        for layer in middle
    ]
    outer = defaultdict(dict)
    for (grade, r), endpoints in plans.items():
        key = r, 0 if share_grades else grade
        outer[key][grade] = endpoints
    total, witness = 0, None
    cuts = []
    for (r, _), endpoints_by_grade in outer.items():
        pending = [(modulus, r, 0)]
        words, closed, hits = [], [], set()
        while pending:
            m, residue, depth = pending.pop()
            if m not in kernels:
                kernels[m] = ModularKernel(coefficient, m)
            found = kernels[m].lift_ball(
                residue, max(endpoints_by_grade), node_cap, work
            )
            if found is not None:
                words.extend((m, residue, word) for word in found)
                closed.append((m, residue))
            elif depth < refine_depth:
                work["refinements"] += 1
                pending.append((2 * m, residue + m, depth + 1))
                pending.append((2 * m, residue, depth + 1))
            else:
                work["unresolved"] += 1
        for m, residue, word in words:
            grade = energy(word)
            endpoints = endpoints_by_grade.get(grade)
            if endpoints is None:
                continue
            work["proposed_middle_words"] += 1
            middle_score = dot(coefficient, word)
            for u, v in endpoints:
                work["path_checks"] += 1
                reached = u
                for digit, moves in zip(word, transitions, strict=True):
                    reached = moves.get((reached, digit))
                    if reached is None:
                        break
                if reached != v:
                    continue
                rhs = target - middle_score
                for lres, left_score in left[u].items():
                    work["bucket_probes"] += 1
                    right_score = right[v].get((middle_score - lres) % modulus)
                    if not right_score:
                        continue
                    lsmaller = len(left_score) <= len(right_score)
                    small, other = (
                        (left_score, right_score)
                        if lsmaller
                        else (right_score, left_score)
                    )
                    for k, entry in small.items():
                        work["exact_key_probes"] += 1
                        mate = other.get(rhs - k)
                        if mate is None:
                            continue
                        (lc, prefix), (rc, suffix) = (
                            (entry, mate) if lsmaller else (mate, entry)
                        )
                        total += lc * rc
                        hits.add((grade, m, residue))
                        if witness is None:
                            witness = (*prefix, *word, *reversed(suffix))
                            assert dot(witness, raw) == target
        for m, residue in closed:
            for grade in endpoints_by_grade:
                cut = grade, m, residue
                if cut not in hits:
                    work["closed_empty_bins"] += 1
                    if retain_cuts:
                        cuts.append(cut)
    work["left_keys"], work["right_keys"], work["bridge_length"] = (
        len(forward),
        len(backward),
        len(middle),
    )
    work["grade_residues"] = len(plans)
    work["kernel_count"] = len(kernels)
    work["max_kernel_modulus"] = max(kernels)
    metrics = dict(work)
    metrics["min_gs_square"] = str(min(kernels[modulus].norms))
    if retain_cuts:
        metrics["certified_cuts"] = cuts
    return (None if work["unresolved"] else total), witness, metrics


def replay(moduli, include_zero=False, share_grades=False, refine_depth=0):
    n, p, omega = 16, 47809, 21588
    powers = [pow(omega, i, p) for i in range(n)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    grade = min(map(energy, native_rows(p, powers))) - 1
    assert grade == 8
    alphabet = tuple(range(-isqrt(grade), isqrt(grade) + 1))
    graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, [(1,)] + [alphabet] * (n - 1))
    tape = SnappedHistogram(graph, sink, 1, 128)
    catalog, _ = prepare_contact(tape, 128)
    for carry in (-1, 0, 1) if include_zero else (-1, 1):
        target = carry * p

        def capture(middle, forward, backward, target):
            return None, None, {"bridge": (middle, forward, backward, target)}

        unpriced, _, cap_info = contact_join(
            tape, target, 250, 128, catalog=catalog, finish_gap=capture
        )
        assert unpriced is None
        bridge = cap_info["bridge"]
        checked, _ = literal_audit(raw[1:], target - raw[0], grade - 1)
        expected = checked[grade - 1]
        assert expected > 0
        count, _, comparison = bridge_count(raw, *bridge, 128, 64, True)
        assert count == expected
        print(
            f"p={p} q={grade} carry={carry} boundary={cap_info['gap_boundaries']} "
            f"contact_arcs={cap_info['arc_attempts']} raw_control={comparison}"
        )
        for modulus in moduli:
            count, word, stats = close_bridge(
                raw,
                *bridge,
                modulus,
                share_grades=share_grades,
                refine_depth=refine_depth,
            )
            if count is not None:
                assert count == expected and energy(word) == grade
                assert dot(word, raw) == target and dot(word, powers) % p == 0
            print(
                f"  modulus={modulus} share_grades={share_grades} count={count} {stats}"
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--moduli", type=int, nargs="+", default=[257, 1021, 8191])
    parser.add_argument("--zero-carry", action="store_true")
    parser.add_argument("--share-grades", action="store_true")
    parser.add_argument("--refine-depth", type=int, default=0)
    args = parser.parse_args()
    if any(m < 2 for m in args.moduli) or args.refine_depth < 0:
        parser.error("moduli must be at least two and refinement depth nonnegative")
    replay(args.moduli, args.zero_carry, args.share_grades, args.refine_depth)
