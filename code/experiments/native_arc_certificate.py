"""Learn and verify circular-interval certificates on modular additive DAGs.

Run python3 experiments/native_arc_certificate.py 8 337 191 --cap 64 --audit.
An overflow proves a limit of the specified arc budget at this multiplier.
It provides no emptiness conclusion for the shell.
"""

import argparse
from bisect import bisect_left, bisect_right
from dataclasses import asdict, dataclass
import json
from math import gcd, isqrt
from random import Random

if __package__:
    from .native_target_selection import _parameters
else:
    from native_target_selection import _parameters


@dataclass(frozen=True)
class Edge:
    tail: int
    head: int
    weight: int
    digit: int | None = None


class DAG:
    """Trim a topologically numbered DAG with source 0 and sink size-1.

    Proof paths contain edge indices in this trimmed graph, including when
    there are parallel edges. All retained vertices lie on a complete walk.
    An empty language is represented by two isolated vertices.
    """

    def __init__(self, size, edges):
        if size < 2:
            raise ValueError("expected distinct source and sink")
        outgoing = [[] for _ in range(size)]
        for edge in edges:
            if not 0 <= edge.tail < edge.head < size:
                raise ValueError("edge violates the given topological order")
            outgoing[edge.tail].append(edge)
        reachable = {0}
        for u in range(size):
            if u in reachable:
                reachable.update(edge.head for edge in outgoing[u])
        viable = {size-1}
        for u in reversed(range(size-1)):
            if any(edge.head in viable for edge in outgoing[u]):
                viable.add(u)
        kept = sorted(reachable & viable) or [0, size-1]
        renumber = {v: i for i, v in enumerate(kept)}
        self.size = len(kept)
        self.sink = self.size-1
        self.edges = tuple(Edge(renumber[u], renumber[e.head], e.weight, e.digit)
                           for u in kept for e in outgoing[u] if e.head in renumber)
        self.outgoing = [[] for _ in kept]
        for index, edge in enumerate(self.edges):
            self.outgoing[edge.tail].append(index)


@dataclass(frozen=True)
class Arc:
    """Closed positively oriented arc, endpoints reduced modulo p."""
    start: int
    end: int


@dataclass(frozen=True)
class Alternation:
    vertex: int
    # Each forbidden suffix is followed clockwise by its reachable prefix.
    pairs: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]


@dataclass(frozen=True)
class ArcResult:
    status: str
    passes: int
    walk: tuple[int, ...] = ()
    certificate: tuple[tuple[Arc, ...], ...] = ()
    alternation: Alternation | None = None


def _path_residue(graph, start, end, path, modulus, scale):
    vertex = start
    total = 0
    for edge_id in path:
        if not 0 <= edge_id < len(graph.edges):
            raise ValueError("invalid witness edge")
        edge = graph.edges[edge_id]
        if edge.tail != vertex:
            raise ValueError("witness edges do not form a walk")
        total += edge.weight
        vertex = edge.head
    if vertex != end:
        raise ValueError("incorrect witness endpoint")
    return total*scale % modulus


def _pieces(arc, p):
    if not (0 <= arc.start < p and 0 <= arc.end < p):
        raise ValueError("invalid arc endpoint")
    if arc.start <= arc.end:
        return [(arc.start, arc.end)]
    return [(0, arc.end), (arc.start, p-1)]


def _merged(arcs, p):
    result = []
    for lo, hi in sorted(piece for arc in arcs for piece in _pieces(arc, p)):
        if result and lo <= result[-1][1]+1:
            result[-1] = (result[-1][0], max(hi, result[-1][1]))
        else:
            result.append((lo, hi))
    return result


def verify_result(graph, p, scale, cap, result):
    """Check a path, an inductive proof, or a lower bound on every such proof."""
    if p < 2 or gcd(scale, p) != 1 or cap < 1:
        raise ValueError("invalid modulus, scale or cap")
    if result.status == "hit":
        return _path_residue(graph, 0, graph.sink, result.walk, p, scale) == 0
    if result.status == "overflow":
        alt = result.alternation
        if alt is None or not 0 <= alt.vertex < graph.size or len(alt.pairs) <= cap:
            return False
        cuts = []
        prefixes = []
        for suffix, prefix in alt.pairs:
            cuts.append(-_path_residue(graph, alt.vertex, graph.sink, suffix, p, scale) % p)
            prefixes.append(_path_residue(graph, 0, alt.vertex, prefix, p, scale))
        if cuts != sorted(set(cuts)):
            return False
        return all(0 < (a-b) % p < (after-b) % p
                   for b, a, after in zip(cuts, prefixes, cuts[1:]+cuts[:1]))
    if result.status != "no" or len(result.certificate) != graph.size:
        return False
    if any(len(arcs) > cap for arcs in result.certificate):
        return False
    sets = [_merged(arcs, p) for arcs in result.certificate]
    if not sets[0] or sets[0][0][0] != 0 or (sets[-1] and sets[-1][0][0] == 0):
        return False
    for edge in graph.edges:
        shift = edge.weight*scale
        for lo, hi in sets[edge.tail]:
            moved = Arc((lo+shift) % p, (hi+shift) % p)
            for left, right in _pieces(moved, p):
                if not any(a <= left <= right <= b for a, b in sets[edge.head]):
                    return False
    return True


@dataclass
class _Hull:
    left: int
    right: int
    left_path: tuple
    right_path: tuple


def _extend(hulls, boundaries, left, right, left_path, right_path, p):
    """Merge inside a previously checked cut-free sector, keeping actual extrema."""
    cut = boundaries[bisect_left(boundaries, left % p)-1]
    low = cut+(left-cut) % p
    high = low+(right-left)
    old = hulls.get(cut)
    if old is None:
        hulls[cut] = _Hull(low, high, left_path, right_path)
    else:
        if low < old.left:
            old.left, old.left_path = low, left_path
        if high > old.right:
            old.right, old.right_path = high, right_path


def learn_arcs(graph, p, scale, cap):
    """Find a zero walk or an inductive NO proof with at most cap arcs per vertex.

    On overflow, actual alternating prefix and suffix paths prove that no
    such bounded proof exists. Each refinement splits one occupied sector.
    There are at most 1+(cap-1)*graph.size full or partial forward passes.
    No table or iteration indexed by the modulus is required.
    """
    if p < 2 or gcd(scale, p) != 1 or cap < 1:
        raise ValueError("expected a positive arc budget and an invertible scale")
    if not graph.edges:
        return ArcResult("no", 0, certificate=((Arc(0, 0),), ()))
    shifts = [scale*edge.weight % p for edge in graph.edges]
    end = graph.sink
    suffix = [()] * graph.size
    cuts = [{} for _ in range(graph.size)]
    cuts[end][0] = ()
    for u in reversed(range(end)):
        index = graph.outgoing[u][0]
        v = graph.edges[index].head
        suffix[u] = (index,)+suffix[v]
        cut = (next(iter(cuts[v]))-shifts[index]) % p
        cuts[u][cut] = suffix[u]

    # Each cut carries one real prefix in the open sector immediately after it.
    prefix = [None] * graph.size
    prefix[0] = ()
    occupied = [{} for _ in range(graph.size)]
    for u in range(graph.size):
        cut = next(iter(cuts[u]))
        if _path_residue(graph, 0, u, prefix[u], p, scale) == cut:
            return ArcResult("hit", 0, walk=prefix[u]+cuts[u][cut])
        occupied[u][cut] = prefix[u]
        for index in graph.outgoing[u]:
            v = graph.edges[index].head
            if prefix[v] is None:
                prefix[v] = prefix[u]+(index,)

    passes = 0
    while True:
        passes += 1
        boundaries = [sorted(row) for row in cuts]
        hulls = [{} for _ in range(graph.size)]
        _extend(hulls[0], boundaries[0], 0, 0, (), (), p)
        refined = False
        for u in range(end):
            for index in graph.outgoing[u]:
                v = graph.edges[index].head
                shift = shifts[index]
                for sector, hull in hulls[u].items():
                    low, high = hull.left+shift, hull.right+shift
                    for point, path in ((low, hull.left_path), (high, hull.right_path)):
                        suffix_path = cuts[v].get(point % p)
                        if suffix_path is not None:
                            return ArcResult("hit", passes, walk=path+(index,)+suffix_path)
                    points = boundaries[v]
                    blocked = points[bisect_right(points, low % p) % len(points)]
                    if (blocked-low) % p < high-low:
                        pulled = (blocked-shift) % p
                        cuts[u][pulled] = (index,)+cuts[v][blocked]
                        occupied[u][sector] = hull.left_path
                        occupied[u][pulled] = hull.right_path
                        if len(cuts[u]) > cap:
                            pairs = tuple((cuts[u][c], occupied[u][c]) for c in sorted(cuts[u]))
                            return ArcResult("overflow", passes, alternation=Alternation(u, pairs))
                        refined = True
                        break
                    _extend(hulls[v], points, low, high,
                            hull.left_path+(index,), hull.right_path+(index,), p)
                if refined:
                    break
            if refined:
                break
        if not refined:
            certificate = tuple(tuple(Arc(h.left % p, h.right % p) for h in row.values())
                                for row in hulls)
            return ArcResult("no", passes, certificate=certificate)


def native_shell_dag(n, p, omega, energy):
    """A path chooses each physical coefficient once and attains exactly energy."""
    if energy < 1:
        raise ValueError("a native search shell must have positive energy")
    vertices = {(0, 0): 0}
    edges = []
    used = [0]
    for i in range(n):
        next_energies = set()
        pending = []
        residue = pow(omega, i, p)
        for spent in used:
            bound = isqrt(energy-spent)
            for digit in range(-bound, bound+1):
                cost = spent+digit*digit
                if i+1 == n and cost != energy:
                    continue
                next_energies.add(cost)
                pending.append((spent, cost, digit))
        used = sorted(next_energies)
        for cost in used:
            vertices[i+1, cost] = len(vertices)
        for spent, cost, digit in pending:
            edges.append(Edge(vertices[i, spent], vertices[i+1, cost], digit*residue, digit))
    size = len(vertices) + int((n, energy) not in vertices)
    return DAG(size, edges)


def _reference(graph, p, scale):
    """Independent exhaustive residues, used only in the optional small audit."""
    pref = [set() for _ in range(graph.size)]
    forbidden = [set() for _ in range(graph.size)]
    pref[0].add(0)
    forbidden[-1].add(0)
    for edge in graph.edges:
        pref[edge.head].update((z+scale*edge.weight) % p for z in pref[edge.tail])
    for edge in reversed(graph.edges):
        forbidden[edge.tail].update((z-scale*edge.weight) % p for z in forbidden[edge.head])
    if 0 in pref[-1]:
        return None
    counts = []
    for a, b in zip(pref, forbidden):
        if not a or not b:
            counts.append(int(bool(a)))
            continue
        combined = sorted(a | b)
        counts.append(sum(z in a and combined[i-1] in b for i, z in enumerate(combined)))
    return counts


def _audit_examples():
    empty = DAG(4, [Edge(0, 1, 0), Edge(2, 3, 1)])
    assert not empty.edges and verify_result(empty, 17, 1, 1, learn_arcs(empty, 17, 1, 1))
    tiny = DAG(2, [Edge(0, 1, 0), Edge(0, 1, 1)])
    assert not verify_result(tiny, 17, 1, 1, ArcResult("hit", 0, walk=(1,)))
    false_no = ArcResult("no", 0, certificate=((Arc(0, 0),), (Arc(1, 1),)))
    assert not verify_result(tiny, 17, 1, 1, false_no)

    rng = Random(57)
    for p in (7, 17, 31):
        for _ in range(16):
            edges = [Edge(u, v, rng.randrange(p)) for u, v in
                     ((0, 1), (0, 1), (0, 2), (1, 3), (1, 3), (2, 3), (2, 3))]
            graph = DAG(4, edges)
            scale = rng.randrange(1, p)
            truth = _reference(graph, p, scale)
            result = learn_arcs(graph, p, scale, p)
            assert verify_result(graph, p, scale, p, result)
            if truth is None:
                assert result.status == "hit"
            else:
                assert result.status == "no" and [len(s) for s in result.certificate] == truth
                if max(truth) > 1:
                    cap = max(truth)-1
                    limited = learn_arcs(graph, p, scale, cap)
                    assert limited.status == "overflow" and verify_result(graph,p,scale,cap,limited)

    # For each h=2^j*c, a middle arc must contain 0,-g*h and exclude g*h,2*g*h.
    # At p=31 these levels permit only the two multipliers +/-1/c.
    p, c = 31, 7
    middle = (p//3).bit_length()
    edges = []
    for j in range(middle):
        h = c*2**j % p
        edges.extend([Edge(0, j+1, 0), Edge(0, j+1, -h),
                      Edge(j+1, middle+1, -h), Edge(j+1, middle+1, -2*h)])
    graph = DAG(middle+2, edges)
    scales = []
    for g in range(1, p):
        result = learn_arcs(graph, p, g, 1)
        assert verify_result(graph, p, g, 1, result)
        if result.status == "no":
            scales.append(g)
    assert set(scales) == {pow(c, -1, p), -pow(c, -1, p) % p}


def search_native(n, p, omega, cap, scale=1, max_energy=None, audit=False, proofs=False):
    n, p, omega = _parameters(n, p, omega)
    if cap < 1 or not scale % p or (max_energy is not None and max_energy < 1):
        raise ValueError("invalid arc cap, multiplier or maximum energy")
    # Two words in {0,...,side}^n have identical residue, giving this upper bound.
    side = 1
    while (side+1)**n <= p:
        side *= 2
    bound = n*side*side
    if max_energy is not None:
        bound = min(bound, max_energy)
    shells = []
    unknown = []
    for energy in range(1, bound+1):
        graph = native_shell_dag(n, p, omega, energy)
        result = learn_arcs(graph, p, scale, cap)
        if not verify_result(graph, p, scale, cap, result):
            raise ArithmeticError("invalid arc evidence")
        row = dict(energy=energy, status=result.status, passes=result.passes,
                   vertices=graph.size, edges=len(graph.edges))
        if result.status == "no":
            row["max_arcs"] = max(map(len, result.certificate))
        elif result.status == "overflow":
            unknown.append(energy)
            row["alternating_pairs"] = len(result.alternation.pairs)
        if audit:
            truth = _reference(graph, p, scale)
            if truth is None:
                assert result.status != "no"
            elif result.status == "overflow":
                assert max(truth) > cap
            else:
                assert result.status == "no" and [len(s) for s in result.certificate] == truth
        if proofs:
            row["evidence"] = asdict(result)
        shells.append(row)
        if result.status == "hit":
            word = tuple(graph.edges[e].digit for e in result.walk)
            assert len(word) == n and sum(z*z for z in word) == energy
            assert sum(z*pow(omega, i, p) for i,z in enumerate(word)) % p == 0
            return dict(status="upper_bound" if unknown else "optimum", energy=energy,
                        word=word, unresolved_energies=unknown, shells=shells)
    return dict(status="unknown" if unknown else "empty_through_bound", bound=bound,
                unresolved_energies=unknown, shells=shells)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("p", type=int)
    parser.add_argument("omega", type=int)
    parser.add_argument("--cap", type=int, default=64, help="maximum arcs per state")
    parser.add_argument("--scale", type=int, default=1, help="invertible residue multiplier")
    parser.add_argument("--max-energy", type=int, help="stop after this shell")
    parser.add_argument("--proofs", action="store_true", help="include verifiable evidence in JSON")
    parser.add_argument("--audit", action="store_true", help="exhaustive small residue cross-checks")
    args = parser.parse_args()
    if args.audit:
        _audit_examples()
    result = search_native(args.n,args.p,args.omega,args.cap,args.scale,
                           args.max_energy,args.audit,args.proofs)
    print(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
