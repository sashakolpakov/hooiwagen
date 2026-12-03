"""Learn a modular multiplier by excluding cyclic orders certified by overflow.

    python3 experiments/native_arc_scale_search.py rare 337 31 --audit
    python3 experiments/native_arc_scale_search.py native 8 337 191 5 --cap 8

The integer-search fallback uses z3-solver. Optional exhaustive audits are
intended for small primes.
The rare family has L=1+floor(log2(p/3)) middle vertices and precisely two
feasible one-arc scales. Each vertex has just two required and two forbidden
points; after its first cut both alternating cyclic orders are excluded.
With a sufficient cut budget and exact feasibility, at most L learned cuts
are needed. The integer-feasibility bound is exp(O(L log(2L))) times
polynomial input cost; Z3's actual checks are reported separately.
"""
import argparse
from dataclasses import asdict, dataclass
import json

if __package__:
    from .extension_fiber_pricing import prime64
    from .native_arc_certificate import (Alternation, ArcResult, DAG, Edge, _path_residue,
                                         _reference, learn_arcs, native_shell_dag, verify_result)
    from .native_target_selection import _parameters
else:
    from extension_fiber_pricing import prime64
    from native_arc_certificate import (Alternation, ArcResult, DAG, Edge, _path_residue,
                                        _reference, learn_arcs, native_shell_dag, verify_result)
    from native_target_selection import _parameters


@dataclass(frozen=True)
class OrderCut:
    scale: int
    evidence: Alternation
    keys: tuple[int, ...]

    def accepts(self, scale, p):
        values = [(scale*key) % p for key in self.keys]
        if len(values) == 3:
            # Relative to the first forbidden point, both reachable points
            # must lie on the same side of the second forbidden point.
            first, boundary, last = values
            return (first < boundary) == (last < boundary)
        return any(a > b for a, b in zip(values, values[1:]))


def order_cut(graph, p, cap, scale, overflow):
    if overflow.status != "overflow" or not verify_result(graph, p, scale, cap, overflow):
        raise ValueError("invalid alternating-path evidence")
    evidence = overflow.alternation
    residues = []
    for suffix, prefix in evidence.pairs:
        forbidden = -_path_residue(graph, evidence.vertex, graph.sink, suffix, p, 1) % p
        reachable = _path_residue(graph, 0, evidence.vertex, prefix, p, 1)
        residues.extend((forbidden, reachable))
    # Moving the first forbidden point to zero fixes the cyclic origin at every scale.
    keys = tuple((v-residues[0]) % p for v in residues[1:])
    if 0 in keys or len(set(keys)) != len(keys):
        raise ArithmeticError("alternating witness contains coincident residues")
    cut = OrderCut(scale, evidence, keys)
    if cut.accepts(scale, p):
        raise ArithmeticError("the proposed order cut did not exclude its source scale")
    return cut


class ScaleOracle:
    """Keep one disjunction of adjacent inversions per learned witness.

    For K>1 a chosen inversion needs two integer quotients. T cuts give at
    most (2K)^T branches in 2T+1 integer variables. For K=1, both possible
    nonalternating cases use the same three quotients per cut, giving at most
    2^T branches in 3T+1 integer variables. A d-dimensional integer feasibility
    algorithm taking d^{O(d)} polynomial-bit work gives an alternative bound;
    this implementation submits the disjunctions to Z3.
    """
    def __init__(self, p, timeout_ms):
        import z3

        self.z3 = z3
        self.p = p
        self.scale = z3.Int("arc_scale")
        self.solver = z3.SolverFor("QF_LIA")
        if timeout_ms:
            self.solver.set(timeout=timeout_ms)
        # Reflecting every certificate gives one for -g, so half the units suffice.
        self.solver.add(self.scale >= 1, self.scale <= p//2)
        self.cuts = self.checks = self.contradictions = 0

    def exclude(self, cut):
        z3 = self.z3
        if len(cut.keys) == 3:
            quotients = [z3.Int(f"arc_quotient_{self.cuts}_{i}") for i in range(3)]
            values = [self.scale*key-self.p*q for key, q in zip(cut.keys,quotients)]
            for value in values:
                self.solver.add(value >= 1, value < self.p)
            first, boundary, last = values
            self.solver.add(z3.Or(z3.And(first < boundary, last < boundary),
                                  z3.And(first > boundary, last > boundary)))
            self.cuts += 1
            return
        q1, q2 = z3.Ints(f"arc_quotient_{self.cuts}_a arc_quotient_{self.cuts}_b")
        options = []
        for a, b in zip(cut.keys, cut.keys[1:]):
            left = self.scale*a - self.p*q1
            right = self.scale*b - self.p*q2
            # Both remainders lie in [1,p-1]; one strict inversion breaks this order.
            options.append(z3.And(right >= 1, left <= self.p-1, left > right))
        self.solver.add(z3.Or(options))
        self.cuts += 1

    def check(self):
        self.checks += 1
        verdict = self.solver.check()
        if verdict == self.z3.unsat:
            self.contradictions += 1
            return "unsat", None
        if verdict == self.z3.sat:
            return "sat", self.solver.model().eval(self.scale).as_long()
        return "unknown", self.solver.reason_unknown()

    def least(self, lower):
        verdict, value = self.check()
        if verdict != "sat":
            return verdict, value
        # Earlier scales have already failed a learned order. SAT models give
        # upper bounds and binary search needs only O(log p) extra checks.
        upper = value
        while lower < upper:
            mid = (lower+upper)//2
            self.solver.push()
            self.solver.add(self.scale <= mid)
            verdict, value = self.check()
            self.solver.pop()
            if verdict == "sat":
                upper = value
            elif verdict == "unsat":
                lower = mid+1
            else:
                return verdict, value
        return "sat", upper


@dataclass
class ScaleResult:
    status: str
    attempted: list[int]
    cuts: list[OrderCut]
    answer: ArcResult | None
    forward_passes: int
    solver_checks: int
    solver_contradictions: int
    main_scales: list[int]
    aligned_scales: list[int]
    alignment_candidates: int
    alignment_excluded: int
    reason: str | None = None


def difference_scales(cut, p):
    """Map every oriented nonzero point difference to one, up to reflection."""
    points = (0, *cut.keys)
    emitted = set()
    for a in points:
        for b in points:
            if a != b:
                inverse = pow((b-a) % p, -1, p)
                scale = min(inverse, p-inverse)
                if scale not in emitted:
                    emitted.add(scale)
                    yield scale


def search_scales(graph, p, cap, max_cuts=32, timeout_ms=0, align_differences=False):
    """Return a path, a bounded NO certificate, or a scoped failure to find one.

    no_cap_certificate rules out such a NO proof at all scales. A scale rejected
    by an order cut could still return a zero path. budget/solver_unknown are
    inconclusive even about the existence of a bounded NO proof.
    """
    if p <= 2 or (p < 1 << 64 and not prime64(p)):
        raise ValueError("expected an odd prime (promised prime above 64 bits)")
    if cap < 1 or max_cuts < 0 or timeout_ms < 0:
        raise ValueError("invalid cap, cut budget or solver timeout")
    oracle = None
    attempted, cuts = [], []
    main_scales, aligned_scales = [], []
    outcomes = {}
    alignment_offers = set()
    alignment_excluded = 0
    passes = 0
    scale = 1

    def finish(status, outcome=None, reason=None):
        return ScaleResult(status, attempted, cuts, outcome, passes,
                           oracle.checks if oracle else 0, oracle.contradictions if oracle else 0,
                           main_scales, aligned_scales,
                           len(alignment_offers), alignment_excluded, reason)

    def trial(candidate):
        nonlocal passes
        if candidate not in outcomes:
            attempted.append(candidate)
            result = learn_arcs(graph, p, candidate, cap)
            passes += result.passes
            if not verify_result(graph, p, candidate, cap, result):
                raise ArithmeticError("invalid fixed-scale evidence")
            outcomes[candidate] = result
        return outcomes[candidate]

    while True:
        main_scales.append(scale)
        outcome = trial(scale)
        if outcome.status in ("hit", "no"):
            return finish(outcome.status, outcome)
        if len(cuts) == max_cuts:
            return finish("cut_budget", outcome)
        cut = order_cut(graph, p, cap, scale, outcome)
        cuts.append(cut)
        if align_differences:
            for aligned in difference_scales(cut, p):
                if aligned in alignment_offers:
                    continue
                alignment_offers.add(aligned)
                if aligned in outcomes:
                    continue
                if not all(known.accepts(aligned, p) for known in cuts):
                    alignment_excluded += 1
                    continue
                aligned_scales.append(aligned)
                result = trial(aligned)
                if result.status in ("no", "hit"):
                    return finish(result.status, result)
        # Only a lexicographically selected main scale supplies a lower bound.
        # Auxiliary failures at larger scales do not justify skipping smaller ones.
        if oracle is None:
            oracle = ScaleOracle(p, timeout_ms)
        oracle.exclude(cut)
        verdict, value = oracle.least(scale+1)
        if verdict == "unsat":
            return finish("no_cap_certificate")
        if verdict == "unknown":
            return finish("solver_unknown", reason=value)
        if value <= scale or not all(c.accepts(value, p) for c in cuts):
            raise ArithmeticError("scale oracle returned a previously excluded order")
        scale = value


def rare_graph(p, c):
    """At cap one each of its O(log p) middle vertices can cause at most one cut."""
    if p <= 3 or not c % p:
        raise ValueError("rare-scale fixture needs p>3 and nonzero c")
    levels = (p//3).bit_length()
    edges = []
    for j in range(levels):
        h = (c << j) % p
        edges.extend([Edge(0,j+1,0), Edge(0,j+1,-h),
                      Edge(j+1,levels+1,-h), Edge(j+1,levels+1,-2*h)])
    return DAG(levels+2, edges)


def audit_scales(graph, p, cap, result):
    """Independently enumerate all orientations and their true alternating runs."""
    if p > 4096:
        raise ValueError("small exhaustive audit supports p <= 4096")
    feasible = []
    for scale in range(1,p):
        widths = _reference(graph, p, scale)
        if widths is not None and max(widths) <= cap:
            feasible.append(scale)
    for cut in result.cuts:
        proof = ArcResult("overflow", 0, alternation=cut.evidence)
        assert verify_result(graph,p,cut.scale,cap,proof)
        assert not cut.accepts(cut.scale,p) and all(cut.accepts(g,p) for g in feasible)
        if cap == 1:
            for g in range(1,p):
                colors = [color for _,color in sorted(
                    ((g*key % p, i % 2) for i,key in enumerate((0,*cut.keys))))]
                alternating = all(color != colors[i-1] for i,color in enumerate(colors))
                assert cut.accepts(g,p) != alternating
    if result.status == "no_cap_certificate":
        assert not feasible
        assert not any(all(cut.accepts(g, p) for cut in result.cuts) for g in range(1,p//2+1))
    elif result.status == "no":
        assert result.attempted[-1] in feasible
    elif result.status == "hit":
        assert _reference(graph,p,1) is None
    return feasible


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    native = sub.add_parser("native", help="try an exact physical energy shell")
    native.add_argument("n", type=int)
    native.add_argument("p", type=int)
    native.add_argument("omega", type=int)
    native.add_argument("energy", type=int)
    rare = sub.add_parser("rare", help="try the graph with two valid one-arc scales")
    rare.add_argument("p", type=int)
    rare.add_argument("c", type=int)
    for cmd in (rare, native):
        cmd.add_argument("--cap", type=int, default=1)
        cmd.add_argument("--max-cuts", type=int, default=32)
        cmd.add_argument("--align-differences", action="store_true",
                         help="try inverse differences from each learned alternating witness")
        cmd.add_argument("--timeout-ms", type=int, default=0, help="timeout per Z3 query")
        cmd.add_argument("--audit", action="store_true", help="brute-force all scales after search")
        cmd.add_argument("--proofs", action="store_true", help="include paths, intervals and order cuts")
    args = parser.parse_args()
    if args.mode == "native":
        n, p, omega = _parameters(args.n,args.p,args.omega)
        graph = native_shell_dag(n,p,omega,args.energy)
    else:
        p = args.p
        graph = rare_graph(p,args.c)
    result = search_scales(graph,p,args.cap,args.max_cuts,args.timeout_ms,args.align_differences)
    out = dict(status=result.status, attempted=result.attempted, learned_cuts=len(result.cuts),
               forward_passes=result.forward_passes, solver_checks=result.solver_checks,
               solver_contradictions=result.solver_contradictions, main_scales=result.main_scales,
               aligned_scales=result.aligned_scales, alignment_candidates=result.alignment_candidates,
               alignment_excluded=result.alignment_excluded)
    if result.status in ("hit","no"):
        out["scale"] = result.attempted[-1]
        if result.status == "hit" and args.mode == "native":
            word = tuple(graph.edges[j].digit for j in result.answer.walk)
            if (len(word) != n or sum(x*x for x in word) != args.energy or
                    sum(x*pow(omega,j,p) for j,x in enumerate(word)) % p):
                raise ArithmeticError("invalid native witness")
            out["word"] = word
    if result.reason is not None:
        out["reason"] = result.reason
    if args.proofs:
        out["evidence"] = dict(cuts=[asdict(cut) for cut in result.cuts],
                               answer=asdict(result.answer) if result.answer else None)
    if args.audit:
        feasible = audit_scales(graph,p,args.cap,result)
        if args.mode == "rare" and args.cap == 1:
            assert set(feasible) == {pow(args.c,-1,p), -pow(args.c,-1,p) % p}
            assert len({cut.evidence.vertex for cut in result.cuts}) == len(result.cuts)
            assert len(result.cuts) <= (p//3).bit_length()
        out["audit_feasible_scales"] = len(feasible)
    print(json.dumps(out,separators=(",",":")))


if __name__ == "__main__":
    main()
