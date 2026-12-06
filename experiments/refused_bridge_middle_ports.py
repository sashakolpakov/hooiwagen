"""Close refused affine bridge classes through actual middle residue ports.

The two short transfers remember only (origin, vertex, auxiliary residue).
Their shared residue counts exactly price each refused endpoint language.
An accepted scope emits at most its charged number of middle paths. Raw
target and multiplicities are then checked in the original boundary maps.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from math import isqrt
from statistics import median
from time import perf_counter

from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from modular_light_bridge import (
    ModularKernel,
    bit_indices,
    close_bridge,
    endpoint_tables,
)
from snapped_halfspace_histograms import SnappedHistogram, digit_graph
from threshold_contact_join import contact_join, prepare_contact, reverse_graph


class HalfPorts:
    def __init__(self, graph, origins, modulus, state_cap, work):
        self.modulus = modulus
        self.reverse = reverse_graph(graph)
        self.work = work
        self.lifts = {}
        self.tables = [{(u, u, 0): 1 for u in origins}]
        for layer in graph:
            new = defaultdict(int)
            for (origin, v, r), count in self.tables[-1].items():
                for w, _, score in layer.get(v, ()):
                    new[origin, w, (r + score) % modulus] += count
                    work["half_updates"] += 1
                    if len(new) > state_cap:
                        raise OverflowError("half-port state cap")
            work["peak_half_states"] = max(work["peak_half_states"], len(new))
            self.tables.append(new)
        self.endpoints = defaultdict(lambda: defaultdict(dict))
        for (origin, v, r), count in self.tables[-1].items():
            self.endpoints[origin][v][r] = count

    def read(self, origin, end, residue):
        def walk(i, v, r):
            key = i, origin, v, r
            if key in self.lifts:
                return self.lifts[key]
            if not i:
                assert v == origin and r == 0
                return ((),)
            result = []
            for previous, digit, score in self.reverse[len(self.reverse) - i].get(
                v, ()
            ):
                wanted = (r - score) % self.modulus
                self.work["lift_edge_tests"] += 1
                if (origin, previous, wanted) in self.tables[i - 1]:
                    for path in walk(i - 1, previous, wanted):
                        result.append((*path, digit))
            self.lifts[key] = tuple(result)
            return self.lifts[key]

        return walk(len(self.reverse), end, residue)


def acquire_plans(graph, left_bits, right_bits, modulus, work):
    """All necessary endpoint plans from the original residue-only pass."""
    mask = (1 << modulus) - 1

    def rotate(bits, r):
        r %= modulus
        return ((bits << r) | (bits >> (modulus - r))) & mask

    plans = defaultdict(lambda: defaultdict(set))
    for u, sources in left_bits.items():
        current = {u: 1}
        for layer in graph:
            new = defaultdict(int)
            for v, bits in current.items():
                for w, _, score in layer.get(v, ()):
                    new[w] |= rotate(bits, score)
                    work["base_arc_bitsets"] += 1
            current = new
        for v, possible in current.items():
            if v not in right_bits:
                continue
            a, b = sorted((sources, right_bits[v]), key=int.bit_count)
            combined = 0
            for r in bit_indices(a):
                combined |= rotate(b, r)
                work["base_endpoint_rotations"] += 1
            for r in bit_indices(combined & possible):
                plans[r][v[0] - u[0]].add((u, v))
                work["endpoint_plans"] += 1
    return plans


def pay_ports(graph, rejected, modulus, path_cap, total_cap, state_cap, work):
    """Price every rejected label by shared half counts before unranking."""
    wanted = {
        (u, v, r)
        for r, grades in rejected.items()
        for endpoints in grades.values()
        for u, v in endpoints
    }
    counters = defaultdict(list)
    if not wanted:
        return counters, None, None
    mid = len(graph) // 2
    direct = HalfPorts(graph[:mid], {u for u, _, _ in wanted}, modulus, state_cap, work)
    reverse = HalfPorts(
        reverse_graph(graph[mid:]), {v for _, v, _ in wanted}, modulus, state_cap, work
    )
    for u, v, r in sorted(wanted):
        a, b = direct.endpoints[u], reverse.endpoints[v]
        for w in a.keys() & b.keys():
            left, right = a[w], b[w]
            lsmaller = len(left) <= len(right)
            small, other = (left, right) if lsmaller else (right, left)
            for k, count in small.items():
                m = (r - k) % modulus
                work["port_residue_probes"] += 1
                if m in other:
                    first, last = (k, m) if lsmaller else (m, k)
                    counters[r].append((u, v, w, first, last, count * other[m]))
    # A full class refuses if its counted true graph language exceeds the cap.
    counts = sorted((sum(x[-1] for x in counters[r]), r) for r in rejected)
    accepted = 0
    for number, r in counts:
        work["conditioned_paths"] += number
        work["max_conditioned_paths"] = max(work["max_conditioned_paths"], number)
        if number > path_cap or accepted + number > total_cap:
            work["port_refused"] += 1
            del counters[r]
        else:
            accepted += number
    work["paid_path_bound"] = accepted
    return counters, direct, reverse


def close(
    raw,
    graph,
    forward,
    backward,
    target,
    modulus,
    affine_cap,
    path_cap,
    total_cap=2048,
    retain_cuts=False,
):
    start = len(next(iter(forward.values()))[1])
    row = raw[start : start + len(graph)]
    work = Counter()
    left, left_bits = endpoint_tables(forward, modulus)
    right, right_bits = endpoint_tables(backward, modulus, target)
    plans = acquire_plans(graph, left_bits, right_bits, modulus, work)
    transitions = [
        {(u, digit): v for u, moves in layer.items() for v, digit, _ in moves}
        for layer in graph
    ]
    rejected = {}
    witness = None
    bin_pairs = {}

    def get_bins(u, v, residue):
        key = u, v, residue
        if key not in bin_pairs:
            a, b = left[u], right[v]
            lsmaller = len(a) <= len(b)
            small, large = (a, b) if lsmaller else (b, a)
            pairs = []
            for r, entry in small.items():
                work["bucket_probes"] += 1
                mate = large.get((residue - r) % modulus)
                if mate:
                    pairs.append((entry, mate) if lsmaller else (mate, entry))
            bin_pairs[key] = pairs
        return bin_pairs[key]

    def price_word(word, u, v):
        nonlocal witness
        score = dot(row, word)
        result = 0
        for a, b in get_bins(u, v, score % modulus):
            lsmaller = len(a) <= len(b)
            small, large = (a, b) if lsmaller else (b, a)
            for x, r1 in small.items():
                work["exact_key_probes"] += 1
                r2 = large.get(target - score - x)
                if r2 is not None:
                    (cl, prefix), (cr, suffix) = (r1, r2) if lsmaller else (r2, r1)
                    result += cl * cr
                    if witness is None:
                        witness = (*prefix, *word, *reversed(suffix))
                        assert dot(raw, witness) == target
        return result

    first_count = 0
    # A zero affine cap is a direct scheduling choice and constructs no kernel.
    if not affine_cap:
        work["direct_routed"] = len(plans)
        rejected.update(plans)
    kernel = ModularKernel(row, modulus) if affine_cap else None
    for residue, by_grade in plans.items() if affine_cap else ():
        words = kernel.lift_ball(residue, max(by_grade), affine_cap, work)
        if words is None:
            rejected[residue] = by_grade
            continue
        for word in words:
            for u, v in by_grade.get(energy(word), ()):
                w = u
                for digit, edges in zip(word, transitions, strict=True):
                    w = edges.get((w, digit))
                    if w is None:
                        break
                if w == v:
                    first_count += price_word(word, u, v)
    work["first_count"] = first_count
    work["base_residues"] = len(plans)
    first_bucket_probes = work["bucket_probes"]
    first_key_probes = work["exact_key_probes"]
    try:
        counters, direct, reverse = pay_ports(
            graph, rejected, modulus, path_cap, total_cap, 8192, work
        )
    except OverflowError:
        work["port_refused"] = len(rejected)
        return None, witness, dict(work)
    closed = 0
    empty = []
    for residue, records in counters.items():
        before = closed
        for u, v, w, r, s, paths in records:
            a = list(direct.read(u, w, r))
            b = [x[::-1] for x in reverse.read(v, w, s)]
            assert len(a) * len(b) == paths
            for x in a:
                for y in b:
                    word = x + y
                    assert energy(word) == v[0] - u[0]
                    work["emitted_paths"] += 1
                    closed += price_word(word, u, v)
        if closed == before:
            empty.append(residue)
    work["empty_ports"] = len(empty)
    assert work["emitted_paths"] == work["paid_path_bound"]
    work["repaired_count"] = closed
    work["repair_bucket_probes"] = work["bucket_probes"] - first_bucket_probes
    work["repair_key_probes"] = work["exact_key_probes"] - first_key_probes
    metrics = dict(work)
    metrics["unpriced_geometry_labels"] = len(rejected)
    if retain_cuts:
        metrics["empty_port_residues"] = sorted(empty)
    if len(rejected) <= 8:
        metrics["unpriced_residues"] = sorted(rejected)
    count = None if work["port_refused"] else first_count + closed
    return count, witness, metrics


def replay(affine_caps, timing, partial_cap):
    p, omega, n, modulus = 47809, 21588, 16, 257
    powers = [pow(omega, i, p) for i in range(n)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    grade = min(map(energy, native_rows(p, powers))) - 1
    assert grade == 8
    alphabet = tuple(range(-isqrt(grade), isqrt(grade) + 1))
    graph, sink = digit_graph(raw, grade, 1, 0, 0, 0, [(1,)] + [alphabet] * (n - 1))
    tape = SnappedHistogram(graph, sink, 1, 128)
    catalogue, _ = prepare_contact(tape, 128)

    def capture(mid, left, right, target):
        return None, None, {"bridge": (mid, left, right, target)}

    stopped, _, stats = contact_join(
        tape, 0, 250, 128, catalog=catalogue, finish_gap=capture
    )
    assert stopped is None and stats["gap_boundaries"] == (5, 12)
    audited = {
        x
        for x in SplitBall(p, powers, grade).fiber(0, grade)
        if x[0] == 1 and energy(x) == grade and dot(raw, x) == 0
    }
    for cap in affine_caps:
        count, word, work = close(raw, *stats["bridge"], modulus, cap, 64)
        assert count is not None and energy(word) == grade
        assert dot(raw, word) == 0 and dot(powers, word) % p == 0
        print(
            f"p={p} grade={grade} modulus={modulus} affine_cap={cap} count={count} {work}"
        )
        assert len(audited) == count and word in audited
    if partial_cap:
        count, _, work = close(
            raw,
            *stats["bridge"],
            modulus,
            0,
            64,
            total_cap=partial_cap,
            retain_cuts=True,
        )
        first, last = stats["gap_boundaries"]
        genuine = {dot(raw[first:last], x[first:last]) % modulus for x in audited}
        assert not genuine.intersection(work["empty_port_residues"])
        print(
            f"  partial_cap={partial_cap} count={count} paths={work['emitted_paths']} "
            f"empty={work['empty_ports']} remaining={work.get('port_refused', 0)} "
            f"genuine_residues={sorted(genuine)}"
        )
    if timing:
        bridge = stats["bridge"]
        callbacks = [
            ("direct_mod257", lambda: close(raw, *bridge, 257, 0, 64)),
            (
                "shared_affine_mod8191",
                lambda: close_bridge(raw, *bridge, 8191, 64, True),
            ),
        ]
        for description, price in callbacks:
            elapsed = []
            for _ in range(timing + 1):
                start = perf_counter()
                count, word, _ = price()
                elapsed.append(perf_counter() - start)
                assert count == len(audited) and word in audited
            print(
                f"  {description} repetitions={timing} median_seconds={median(elapsed[1:]):.6f}"
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--affine-caps", nargs="+", type=int, default=[64, 32, 0])
    parser.add_argument("--timing", type=int, default=0)
    parser.add_argument("--partial-cap", type=int, default=0)
    args = parser.parse_args()
    if min(args.timing, args.partial_cap, *args.affine_caps) < 0:
        parser.error("affine caps and timing repetitions must be nonnegative")
    replay(args.affine_caps, args.timing, args.partial_cap)
