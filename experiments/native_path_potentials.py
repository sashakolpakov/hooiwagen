"""Learn and verify polynomial bounds on counts of exact-score completions.

The replay uses z3-solver for rational linear inequalities. Every positive or
negative answer is checked on entire integer intervals with integer arithmetic.
"""
from fractions import Fraction
from math import comb, lcm
from random import Random

import z3

from native_coarse_path_hulls import coarse_graph, descriptors
from native_coarse_interval import StateCap, brute_words


def newton_value(coeff, t):
    return sum(a * comb(t, j) for j, a in enumerate(coeff) if j <= t)


def differences(values):
    result = []
    while values:
        result.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    return result


def first_true(a, b, predicate):
    hi = b + 1
    while a < hi:
        mid = (a + hi) // 2
        if predicate(mid):
            hi = mid
        else:
            a = mid + 1
    return a


def sign_runs(coeff, high):
    """Signs of an integer polynomial in the forward-difference basis on 0..high."""
    coeff = list(coeff)
    while coeff and coeff[-1] == 0:
        coeff.pop()
    if len(coeff) <= 1 or high == 0:
        v = coeff[0] if coeff else 0
        return [(0, high, int(v > 0) - int(v < 0))]
    output = []

    def append(a, b, sign):
        if a <= b:
            if output and output[-1][2] == sign:
                a = output.pop()[0]
            output.append((a, b, sign))

    for a, b, direction in sign_runs(coeff[1:], high-1):
        a += bool(output)  # Adjacent monotone blocks have a common endpoint.
        b += 1
        if not direction:
            v = newton_value(coeff, a)
            append(a, b, int(v > 0) - int(v < 0))
        else:
            mid = first_true(a, b, lambda t: direction*newton_value(coeff, t) >= 0)
            end = first_true(mid, b, lambda t: direction*newton_value(coeff, t) > 0)
            append(a, mid-1, -direction)
            append(mid, end-1, 0)
            append(end, b, direction)
    return output


def domain_data(edges, total):
    """Clip each forward progression to the reflected suffix interval."""
    forward, backward = descriptors(edges)
    domains, names = [], {}
    for i, layer in enumerate(forward):
        for state, f in layer.items():
            if state not in backward[i]:
                continue
            b = backward[i][state]
            lo, hi = max(f.lo, total-b.hi), min(f.hi, total-b.lo)
            if f.stride:
                lo += (f.residue-lo) % f.stride
                hi -= (hi-f.residue) % f.stride
            if lo <= hi:
                names[i, state] = len(domains)
                domains.append((lo, max(f.stride, 1), hi))
    outgoing = [[] for _ in domains]
    for i, layer in enumerate(edges):
        for a, b, digit, w in layer:
            if (i, a) in names and (i+1, b) in names:
                outgoing[names[i, a]].append((names[i+1, b], digit, w))
    return domains, outgoing, names.get((0, (0, 0))), names.get((len(edges), None))


def pieces(domains, outgoing, sink, pins):
    """Split parent indices where the active outgoing edge list changes."""
    for u, (lo, step, hi) in enumerate(domains):
        if u == sink:
            continue
        last = (hi-lo)//step
        points, arcs = {0, last+1}, []
        for v, _, w in outgoing[u]:
            low, stride, high = domains[v]
            a = max(0, -((lo+w-low)//step))
            b = min(last, (high-lo-w)//step)
            if a <= b:
                assert (lo+a*step+w-low) % stride == 0
                assert a == b or step % stride == 0
                points.update((a, b+1))
                arcs.append((a, b, v, w))
        for v, w in [(u, 0)] + [(child, weight) for child, _, weight in outgoing[u]]:
            base, stride, _ = domains[v]
            for pin in pins[v]:
                idx, rem = divmod(base + stride*pin - w - lo, step)
                if not rem and 0 <= idx <= last:
                    points.update((idx, idx+1))
        cuts = sorted(points)
        for a, end in zip(cuts, cuts[1:]):
            yield u, a, end-1, [(v, w) for low, high, v, w in arcs if low <= a <= high]


def evaluate(row, t):
    val = row[-1]
    for c in reversed(row[:-1]):
        val = val*t + c
    return val


def feature_value(row, x, pins):
    n = len(row) - len(pins)
    val = evaluate(row[:n], x)
    return val + row[n+pins[x]] if x in pins else val


def defect(rows, domains, piece, x, direction, pins):
    u, _, _, children = piece
    lo, step, _ = domains[u]
    y = lo+step*x
    val = -feature_value(rows[u], x, pins[u])
    for v, w in children:
        low, stride, _ = domains[v]
        val += feature_value(rows[v], (y+w-low)//stride, pins[v])
    return direction*val


def counterexample(rows, domains, piece, degree, direction, pins):
    _, a, b, _ = piece
    vals = [defect(rows, domains, piece, x, direction, pins)
            for x in range(a, min(b, a+degree)+1)]
    for i, v in enumerate(vals):
        if v < 0:
            return a+i
    if b-a <= degree:
        return None
    return next((a+t for t, _, sign in sign_runs(differences(vals), b-a) if sign < 0), None)


def certify(edges, total, degree, lower, round_cap=100, timeout_ms=3000, fixed=(), flow=False):
    """Return FOUND/EMPTY only after verification. Solver caps yield UNKNOWN."""
    if degree < 0 or round_cap < 0 or timeout_ms < 0:
        raise ValueError("degree, iteration cap and timeout must be nonnegative")
    domains, outgoing, source, sink = domain_data(edges, total)
    if source is None or sink is None:
        return "empty", None, {"reason": "empty endpoint domain"}
    direction = 1 if lower else -1
    pins = [{} for _ in domains]
    for v, x in fixed:
        if not 0 <= v < len(domains):
            raise ValueError("pin vertex outside the target DAG")
        lo, stride, hi = domains[v]
        if not 0 <= x <= (hi-lo)//stride:
            raise ValueError("pin index outside its vertex progression")
        if hi == lo:
            continue  # Already a free constant, including the source and sink.
        if x not in pins[v]:
            pins[v][x] = len(pins[v])
    rows = [[z3.Real(f"c_{v}_{j}") for j in range(1+min(degree, (hi-lo)//s)+len(pins[v]))]
            for v, (lo, s, hi) in enumerate(domains)]
    solver = z3.SolverFor("QF_LRA")
    solver.set(timeout=timeout_ms)
    solver.add(rows[sink][0] == 1, rows[source][0] > 0 if lower else rows[source][0] < 1)
    cells = list(pieces(domains, outgoing, sink, pins))
    sampled = set()

    def impose(i, x):
        if (i, x) not in sampled:
            solver.add(defect(rows, domains, cells[i], x, direction, pins) >= 0)
            sampled.add((i, x))

    for i, (_, a, b, _) in enumerate(cells):
        impose(i, a)
        impose(i, b)
    info = {"vertices": len(domains), "pieces": len(cells),
            "integer_checks_if_expanded": sum(b-a+1 for _, a, b, _ in cells)}
    for iteration in range(1, round_cap+1):
        check = solver.check()
        info.update(rounds=iteration, constraints=len(sampled))
        if check != z3.sat:
            info["reason"] = str(check)
            if flow and not lower and check == z3.unsat:
                return flow_refinement(domains, outgoing, source, sink, cells, sampled,
                                       degree, pins, info, timeout_ms)
            return "unknown", None, info
        model = solver.model()

        def fraction(symbol):
            value = model.eval(symbol, model_completion=True)
            return Fraction(value.numerator_as_long(), value.denominator_as_long())

        rational = [[fraction(x) for x in row] for row in rows]
        den = lcm(*(c.denominator for row in rational for c in row))
        coeff = [[int(c*den) for c in row] for row in rational]
        assert coeff[sink] == [den]
        assert coeff[source][0] > 0 if lower else coeff[source][0] < den
        bad = [(i, pos) for i, part in enumerate(cells)
               if (pos := counterexample(coeff, domains, part, degree, direction, pins)) is not None]
        if bad:
            for i, pos in bad:
                assert (i, pos) not in sampled
                impose(i, pos)
            continue
        if not lower:
            return "empty", None, info
        word, v, raw = [], source, 0
        while v != sink:
            for child, digit, w in outgoing[v]:
                lo, step, hi = domains[child]
                if lo <= raw+w <= hi and (raw+w-lo) % step == 0:
                    if feature_value(coeff[child], (raw+w-lo)//step, pins[child]) > 0:
                        if digit is not None:
                            word.append(digit)
                        raw += w
                        v = child
                        break
            else:
                raise AssertionError("positive certificate had no positive child")
        assert raw == total
        return "found", tuple(word), info
    info["reason"] = "iteration limit"
    return "unknown", None, info


def flow_refinement(domains, outgoing, source, sink, cells, sampled, degree, pins,
                    info, timeout_ms):
    """Recover a path, or an actual prefix score missing from moment conservation."""
    from collections import defaultdict
    alpha = [dict() for _ in domains]
    arrivals = [defaultdict(list) for _ in domains]
    solver = z3.SolverFor("QF_LRA")
    solver.set(timeout=timeout_ms)
    for idx, (cell, x) in enumerate(sorted(sampled)):
        u, _, _, arcs = cells[cell]
        variable = z3.Real(f"mass_{idx}")
        alpha[u][x] = variable
        solver.add(variable >= 0)
        raw = domains[u][0] + domains[u][1]*x
        for v, w in arcs:
            lo, stride, _ = domains[v]
            idx_v = (raw+w-lo)//stride
            arrivals[v][idx_v].append(variable)
    arrivals[source][0].append(1)
    for u, (lo, step, hi) in enumerate(domains):
        if u == sink:
            solver.add(z3.Sum(arrivals[u][0]) >= 1)
            continue
        points = set(alpha[u]) | set(arrivals[u])
        diffs = {x: alpha[u].get(x, 0) - z3.Sum(arrivals[u][x]) for x in points}
        for j in range(1+min(degree, (hi-lo)//step)):
            solver.add(z3.Sum([val*x**j for x,val in diffs.items()]) == 0)
        for x in pins[u]:
            solver.add(diffs.get(x, 0) == 0)
    check = solver.check()
    if check != z3.sat:
        assert check == z3.unknown  # Exact finite Farkas alternative.
        info["reason"] = "flow timeout"
        return "unknown", None, info
    model = solver.model()
    mass = [dict() for _ in domains]
    for u, indexed in enumerate(alpha):
        for x, symbol in indexed.items():
            val = model.eval(symbol, model_completion=True)
            amount = Fraction(val.numerator_as_long(), val.denominator_as_long())
            assert amount >= 0
            if amount:
                mass[u][x] = amount
    inflow = [defaultdict(Fraction) for _ in domains]
    reached = [dict() for _ in domains]
    inflow[source][0] = 1
    reached[source][0] = ()
    first = None
    for u, indexed in enumerate(mass):
        if u == sink:
            continue
        if first is None:
            for x, weight in inflow[u].items():
                if weight > indexed.get(x, 0):
                    assert x not in pins[u] and x in reached[u]
                    first = (u, x)
                    info["actual_prefix"] = reached[u][x]
                    info["pin_raw"] = domains[u][0] + domains[u][1]*x
                    break
        for x, weight in indexed.items():
            raw = domains[u][0] + domains[u][1]*x
            for v, digit, w in outgoing[u]:
                lo, stride, hi = domains[v]
                if lo <= raw+w <= hi and (raw+w-lo) % stride == 0:
                    j = (raw+w-lo)//stride
                    inflow[v][j] += weight
                    if x in reached[u] and j not in reached[v]:
                        reached[v][j] = reached[u][x] + (() if digit is None else (digit,))
    # Recompute the whole finite dual on the actual graph in exact rationals.
    # This independently checks the clipped edge sets used by the sampled LP.
    assert inflow[sink][0] >= 1 and set(inflow[sink]) == {0}
    for v, (lo, stride, hi) in enumerate(domains):
        if v == sink:
            continue
        points = mass[v].keys() | inflow[v].keys()
        imbalance = {x: mass[v].get(x, 0)-inflow[v].get(x, 0) for x in points}
        for j in range(1+min(degree,(hi-lo)//stride)):
            assert sum(value*x**j for x,value in imbalance.items()) == 0
        assert all(imbalance.get(x, 0) == 0 for x in pins[v])
    info["dual_support"] = sum(map(len, mass))
    info["dual_sink_mass"] = str(inflow[sink][0])
    if 0 in reached[sink]:
        info["reason"] = "path in positive flow support"
        return "found", reached[sink][0], info
    assert first is not None
    info.update(reason="actual prefix cut", pin=first)
    return "refine", None, info


def search_total(edges, total, degree, max_pins, **limits):
    if max_pins < 0:
        raise ValueError("pin cap must be nonnegative")
    fixed, history = [], []
    for _ in range(max_pins+1):
        status, word, info = certify(edges, total, degree, False, fixed=fixed, flow=True, **limits)
        if status != "refine":
            info["pins_used"] = len(fixed)
            info["pin_history"] = history
            return status, word, info
        pin = info["pin"]
        assert pin not in fixed
        if len(fixed) == max_pins:
            info.update(pins_used=len(fixed), pin_history=history, reason="pin cap")
            return "unknown", None, info
        fixed.append(pin)
        history.append((pin, info["pin_raw"], info["actual_prefix"]))


def search_shell(weights, p, target, budget, scale, degree, max_pins, *,
                 generated_cap=None, live_cap=None, **limits):
    """Search all attainable raw carries and verify the original physical word."""
    try:
        edges = coarse_graph(weights,p,target,budget,scale,generated_cap=generated_cap,
                             live_cap=live_cap)
    except StateCap as cap:
        return "unknown", None, {"reason": str(cap), "totals": []}
    totals = []
    if not edges:
        return "empty", None, {"reason": "empty coarse graph", "totals": totals}
    hull = descriptors(edges)[0][-1][None]
    step = scale*p
    for total in range(hull.lo + (-hull.lo)%step, hull.hi+1, step):
        if not hull.has(total):
            continue
        status, word, info = search_total(edges,total,degree,max_pins,**limits)
        totals.append((total,status,info))
        if status == "found":
            assert len(word) == len(weights) and sum(a*a for a in word) == budget
            assert (sum(c*a for c,a in zip(weights,word)) - target) % p == 0
            return "found", word, {"totals": totals}
    return ("unknown" if any(s=="unknown" for _,s,_ in totals) else "empty"), None, {"totals": totals}


def numerical_tests():
    rng = Random(313)
    for _ in range(1000):
        c = [rng.randrange(-300,301) for _ in range(rng.randrange(1,9))]
        length = rng.randrange(70)
        direct = [newton_value(c,t) for t in range(length+1)]
        runs = sign_runs(c,length)
        assert [s for a,b,s in runs for _ in range(a,b+1)] == [int(x>0)-int(x<0) for x in direct]
    # An isolated zero more than 120 bits from either boundary.
    z = 2**133+345
    q = differences([(i-z)**2 for i in range(3)])
    assert sign_runs(q,2*z) == [(0,z-1,1),(z,z,0),(z+1,2*z,1)]
    print("1000 integer sign audits and 134-bit isolated zero passed")


def replay_pin(domains, outgoing, source, record):
    (v, x), raw, digits = record
    u, value = source, 0
    for digit in digits:
        options = [(child,w) for child,d,w in outgoing[u] if d == digit]
        assert len(options) == 1
        u, w = options[0]
        value += w
        lo, stride, hi = domains[u]
        assert lo <= value <= hi and (value-lo) % stride == 0
    assert u == v and value == raw == domains[v][0] + x*domains[v][1]


def native_tests():
    weights = [1, 2, 4, 8]  # n=4, p=17, omega=2
    for B in range(1, 6):
        hits = {x for x in brute_words(4,B,True) if sum(a*c for a,c in zip(x,weights))%17 == 0}
        status, word, run = search_shell(weights,17,0,B,2,0,24)
        assert status == ("found" if hits else "empty")
        assert word in hits if hits else word is None
    assert len(hits) == 8
    totals = run["totals"]
    assert len(totals) == 1 and totals[0][0] == 0
    info = totals[0][2]
    print("n4 p17: energies 1..4 empty; energy 5 witness",word,
          "of 8 exhaustive words; dual support",info["dual_support"],
          "sink mass",info["dual_sink_mass"])

    edges = coarse_graph(weights,17,0,5,2)
    cert, lower_word, details = certify(edges,0,2,True)
    assert cert == "found" and lower_word in hits
    print("independent degree-2 lower potential:",lower_word,
          "constraints",details["constraints"],"rounds",details["rounds"])

    status, word, probe = search_shell(weights,17,8,2,1,0,16)
    assert status == "found" and (sum(a*c for a,c in zip(word,weights))-8)%17 == 0
    assert probe["totals"][-1][:2] == (-17,"found")
    status, word, probe = search_shell(weights,17,6,2,1,0,16)
    assert status == "found" and [(t,s) for t,s,_ in probe["totals"]] == [
        (-17,"empty"), (0,"found")]
    print("nonzero residue checks: carry -17 alone wins for r=8;",
          "r=6 rejects carry -17 and finds carry 0")

    weights = [1, 10, 27, 51]  # n=4, p=73, omega=10
    assert pow(10,4,73) == 72 and not any(
        sum(x*y for x,y in zip(weights,w))%73==0 for w in brute_words(4,2,True))
    edges = coarse_graph(weights,73,0,2,1)
    status, _, limited = search_total(edges,0,0,1)
    assert status == "unknown" and limited["reason"] == "pin cap"
    status, _, result = search_shell(weights,73,0,2,1,0,80)
    assert status == "empty"
    (_,_,info), = result["totals"]
    history = info["pin_history"]
    assert len(history) >= 2 and len({r[0] for r in history}) == len(history)
    domains, out, src, _ = domain_data(edges,0)
    for pin in history:
        replay_pin(domains,out,src,pin)
    print("n4 p73 energy 2: exact NO after",len(history),"distinct replayed prefix pins;",
          info["vertices"],"vertices,",info["pieces"],"pieces,",info["constraints"],
          "sample inequalities,",info["integer_checks_if_expanded"],"integer sites")

    assert search_shell(weights,73,0,2,1,0,1,generated_cap=0)[0] == "unknown"
    assert search_shell(weights,73,0,2,1,0,1,live_cap=0)[0] == "unknown"
    assert search_total(edges,0,0,1,round_cap=0)[0] == "unknown"


def regression_tests():
    rng = Random(9301)
    counts = dict(found=0,empty=0,unknown=0)
    named = edge_checks = 0
    for case in range(54):
        n,p,B,Q = rng.randrange(1,5),rng.randrange(3,20),rng.randrange(6),1<<rng.randrange(3)
        weights = [rng.randrange(-p,p+1) for _ in range(n)]
        physical = list(brute_words(n,B,True))
        evaluate_raw = lambda word: sum(x*c for x,c in zip(word,weights))
        target = (evaluate_raw(rng.choice(physical)) if physical and case%2 else rng.randrange(-p,p+1))
        hits = {word for word in physical if (evaluate_raw(word)-target)%p == 0}
        status, word, _ = search_shell(weights,p,target,B,Q,case%3,2)
        counts[status] += 1
        if status == "found":
            assert word in hits
        if status == "empty":
            assert not hits

        edges = coarse_graph(weights,p,target,B,Q)
        # Independent path expansions check all carry assignments and all merges.
        paths = [((0,0),0,())] if edges else []
        for layer in edges:
            paths = [(child,sc+w,digits+(() if d is None else (d,)))
                     for state,sc,digits in paths for a,child,d,w in layer if a==state]
        expected = {w for node,total,w in paths if node is None and total%(Q*p)==0}
        assert expected == hits
        if not edges:
            continue
        hull = descriptors(edges)[0][-1][None]
        for total in range(hull.lo+(-hull.lo)%(Q*p),hull.hi+1,Q*p):
            named += 1
            true_words = {w for _,score,w in paths if score == total}
            ds,out,src,sink = domain_data(edges,total)
            # On these small examples all pins give the complete integer-state
            # Bellman system. External endpoint pins must be harmless duplicates.
            pins = [(v,j) for v,(lo,step,hi) in enumerate(ds) for j in range((hi-lo)//step+1)]
            resolved, got, _ = certify(edges,total,0,False,fixed=pins,flow=True)
            assert resolved == ("found" if true_words else "empty")
            if got is not None:
                assert got in true_words
            if src is None or sink is None:
                continue
            testpins = [{} for _ in ds]
            for v,j in pins:
                if (v+2*j)%5 == 0:
                    testpins[v][j] = len(testpins[v])
            expected_sites = {(v,j) for v,j in pins if v!=sink}
            visited = set()
            for u,a,b,arcs in pieces(ds,out,sink,testpins):
                for x in range(a,b+1):
                    assert (u,x) not in visited
                    visited.add((u,x))
                    raw = ds[u][0]+ds[u][1]*x
                    actual = [(v,w) for v,_,w in out[u] if ds[v][0]<=raw+w<=ds[v][2]
                              and (raw+w-ds[v][0])%ds[v][1]==0]
                    assert actual==arcs
                    edge_checks += 1
            assert expected_sites==visited
    print("54 brute-force physical shells with cap two:",counts,";",
          named,"fully pinned exact carry tests;",edge_checks,"pointwise active-edge checks")


if __name__ == "__main__":
    numerical_tests()
    native_tests()
    regression_tests()
