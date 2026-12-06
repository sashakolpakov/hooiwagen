"""Exact complementary-price cuts on finite even/odd native tower inputs.

Requires z3-solver and SymPy. All child balls and separation scans are charged.
Run python3 experiments/learned_tower_prices.py; use --help for a custom input.
"""

import argparse
from collections import Counter
from fractions import Fraction
from math import factorial, isqrt
from time import monotonic

import z3
from sympy import Matrix, Rational, integer_nthroot

from tower_seed import ball, energy, evaluate, interleave, right_completions, shift


def centered(x, p):
    return (x + p // 2) % p - p // 2


class Junction:
    """One representative for each orbit of nonzero child labels under omega^2."""

    def __init__(self, n, p, omega, cap, build_tables=True):
        if n < 2 or n & (n - 1) or pow(omega, n, p) != p - 1 or not is_odd_prime(p):
            raise ValueError("expected a dyadic degree and a primitive 2n-th root at an odd prime")
        self.n, self.p, self.omega, self.cap = n, p, omega, cap
        self.rotations = tuple(pow(omega, 2 * j, p) for j in range(n))
        self.sides = [{}, {}]
        self.pure = None
        self.raw_words = 0
        self.reduced = None
        if not build_tables:
            return
        for word in ball(n // 2, cap):
            self.raw_words += 1
            if not any(word):
                continue
            e = energy(word)
            r = evaluate(word, omega**2, p)
            if not r:
                if self.pure is None or e < energy(self.pure):
                    self.pure = interleave(word, (0,) * (n // 2))
                continue
            active = ((self.sides[1], -omega * r % p), (self.sides[0], r))
            for table, label in active:
                if label != min(label * u % p for u in self.rotations):
                    continue
                if label not in table or (e, word) < table[label]:
                    table[label] = (e, word)

    def powers(self, r, k):
        return sum(centered(t * r, self.p) ** (2 * k) for t in self.rotations)

    def build_projection(self, row_count):
        """A lower bound on the left cost from short lifted modular functions."""
        m, p = self.n // 2, self.p
        powers = [pow(self.omega, 2 * j, p) for j in range(m)]
        if self.reduced is None:
            basis = Matrix([powers] + [[p * int(i == j) for i in range(m)] for j in range(1, m)])
            self.reduced = sorted(basis.lll(delta=Rational(99, 100)).tolist(),
                                  key=lambda w: (sum(x*x for x in w), w))
        rows = self.reduced
        selected = Matrix(rows[:row_count])
        assert all(all((x-w[0]*v) % p == 0 for x,v in zip(w,powers)) for w in rows)
        max_norm = int(max(sum(x*x for x in w) for w in selected.tolist()))
        safe = min(self.cap, (p*p-1) // (4*max_norm))
        gram = selected * selected.T
        den = int(gram.det())
        adj = [[int(x) for x in row] for row in gram.adjugate().tolist()]
        scalars = [int(x) for x in selected[:, 0]]
        inverse = inverse_den = None
        if len(scalars) == m:
            inverse = [[int(x) for x in row] for row in selected.adjugate().tolist()]
            inverse_den = int(selected.det())

        def evaluator(r):
            y = [centered(k*r, p) for k in scalars]
            if inverse and any(sum(a*x for a,x in zip(row,y)) % inverse_den for row in inverse):
                return (-(safe+1),)
            num = sum(y[i]*sum(a*x for a,x in zip(row,y)) for i,row in enumerate(adj))
            # Beyond safe the measurements may wrap. Clipping preserves the lower bound.
            return (-min(safe+1, (num+den-1)//den),)
        return evaluator, (len(scalars), max_norm, safe)

    def features(self, r, menu):
        if menu == "none":
            return ()
        if menu == "center":
            return (centered(r, self.p),)
        if menu == "bits":
            return tuple((r >> j) & 1 for j in range(min(4, self.p.bit_length())))
        if menu == "rotated":
            return tuple(centered(t * r, self.p) for t in self.rotations[:3])
        if menu == "moments":
            # The two children exchange when the label is multiplied by omega.
            return tuple(self.powers(r, j) - self.powers(self.omega * r, j) for j in range(1, 4))
        raise ValueError(menu)


def is_odd_prime(p):
    # The replay uses machine-size primes.  The trial divisions are input-only.
    from math import isqrt
    return p > 2 and p % 2 and all(p % d for d in range(3, isqrt(p) + 1, 2))


def value(model, expr):
    x = model.evaluate(expr, model_completion=True)
    return Fraction(x.numerator_as_long(), x.denominator_as_long())


def obstruction(junction, features, removed, threshold, costs):
    """Separation oracle returns rational price or an exact minimal infeasible core."""
    keys = [[r for r in side if r not in removed] for side in junction.sides]
    if not all(keys):
        return None
    dimension = len(next(iter(features.values())))
    weights = [z3.Real(f"w_{j}") for j in range(dimension)]
    split = z3.Real("split")
    solver = z3.Solver()
    assumptions = {}

    def add(side, r):
        key = side, r
        price = z3.Sum([f * w for f, w in zip(features[r], weights)]) if weights else 0
        e = junction.sides[side][r][0]
        formula = e + price >= split if side == 0 else e - price >= threshold - split
        switch = z3.Bool(f"on_{side}_{r}")
        solver.add(z3.Implies(switch, formula))
        assumptions[key] = switch

    for side in (0, 1):
        add(side, min(keys[side], key=lambda r: (junction.sides[side][r][0], r)))
    while True:
        costs["separation_LPs"] += 1
        result = solver.check(*assumptions.values())
        if result == z3.unsat:
            core_switches = set(solver.unsat_core())
            core = [key for key, switch in assumptions.items() if switch in core_switches]
            # Deletion makes the Helly bound independent of the solver's core policy.
            for key in core[:]:
                other = [assumptions[k] for k in core if k != key]
                costs["core_checks"] += 1
                if solver.check(*other) == z3.unsat:
                    core.remove(key)
            if not (2 <= len(core) <= dimension + 2):
                raise AssertionError((dimension, core))
            return core
        if result != z3.sat:
            raise RuntimeError(result)
        model = solver.model()
        w = [value(model, x) for x in weights]
        s = value(model, split)
        found = False
        for side, sign in enumerate((1, -1)):
            rows = ((junction.sides[side][r][0] + sign * sum(
                a * x for a, x in zip(features[r], w)), r) for r in keys[side])
            best, label = min(rows)
            costs["side_row_tests"] += len(keys[side])
            if best < (s if side == 0 else threshold - s):
                assert (side, label) not in assumptions
                add(side, label)
                found = True
        if not found:
            # These inequalities certify that every undeleted joint label exceeds the cap.
            return None


def select(junction, menu):
    projection = None
    if menu.startswith("proj"):
        count = junction.n//2 if menu == "proj-full" else int(menu[4:])
        evaluator, projection = junction.build_projection(count)
    else:
        def evaluator(label):
            return junction.features(label, menu)
    labels = set(junction.sides[0]) | set(junction.sides[1])
    features = {r: evaluator(r) for r in labels}
    costs, layers, candidates = Counter(), [], []
    first_source = None
    left, right = junction.sides
    fallback = (junction.p,) + (0,) * (junction.n - 1)
    for cap in range(1, junction.cap + 1):
        if junction.pure is not None and energy(junction.pure) <= cap:
            candidates.append(junction.pure)
            return candidates, costs, layers, first_source, projection
        removed, supports = set(), []
        while True:
            costs["price_requests"] += 1
            core = obstruction(junction, features, removed, cap + 1, costs)
            if core is None:
                layers.append((cap, len(supports), 0))
                break
            labels = sorted({r for _, r in core})
            # The trial and all its proposal labels are fixed before probing any fiber.
            words = []
            supports.append(len(core))
            costs["obstructions"] += 1
            costs["core_rows"] += len(core)
            costs["max_core"] = max(costs["max_core"], len(core))
            for r in labels:
                costs["opposite_fiber_lookups"] += 1
                if r in left and r in right:
                    word = interleave(left[r][1], right[r][1])
                    assert any(word) and not evaluate(word, junction.omega, junction.p)
                    if energy(word) <= cap:
                        candidates.append(word)
                else:
                    word = fallback
                words.append(word)
            if first_source is None:
                first_source = cap, labels, words, core[:]
            if candidates:
                layers.append((cap, len(supports), len(labels)))
                return candidates, costs, layers, first_source, projection
            removed.update(labels)
    return candidates, costs, layers, first_source, projection


def audit(junction, cap):
    """Independent full native sphere, without using either child table."""
    native = []
    points = 0
    for word in ball(junction.n, cap):
        points += 1
        if any(word) and not evaluate(word, junction.omega, junction.p):
            native.append(word)
    return points, native


def direct_rank_source(junction):
    """Stream right shells, retain only the argmin labels, then complete their left fibers."""
    half = junction.n // 2
    features = [junction.build_projection(k)[0] for k in range(1, half + 1)]
    floors = [None] * half
    winners = [{} for _ in features]
    prices = shells = partials = words = 0
    for e in range(1, junction.cap + 1):
        shells = e
        # The final right coordinate must have square e - energy(prefix).
        for prefix in ball(half - 1, e):
            partials += 1
            square = e - energy(prefix)
            last = isqrt(square)
            if last * last != square:
                continue
            for digit in ((-last, last) if last else (0,)):
                word = prefix + (digit,)
                words += 1
                label = -junction.omega * evaluate(word, junction.omega**2, junction.p) % junction.p
                if not label or label != min(label * u % junction.p for u in junction.rotations):
                    continue
                for i, feature in enumerate(features):
                    if floors[i] is not None and e > floors[i]:
                        continue
                    prices += 1
                    score = e - feature(label)[0]
                    if floors[i] is None or score < floors[i]:
                        floors[i] = score
                        winners[i].clear()
                    if score == floors[i] and (label not in winners[i] or word < winners[i][label]):
                        winners[i][label] = word
        # The omitted cost is nonnegative. Later shells cost strictly more than e.
        if all(best is not None and best <= e for best in floors):
            break
    menus = [(score, sorted(table)) for score, table in zip(floors, winners)]
    right_words = {r: word for table in winners for r, word in table.items()}

    fallback = (junction.p,) + (0,) * (junction.n-1)
    completions, tails = {}, 0
    for label, right_word in sorted(right_words.items()):
        # shift(b) evaluates to omega² b(omega²), so right_completions
        # on this input solves for a(omega²) = -omega b(omega²).
        left, checked = right_completions(shift(right_word), junction.omega,
                                          junction.p, junction.cap)
        completions[label] = (interleave(min(left, key=lambda x: (energy(x), x)), right_word)
                              if left else fallback)
        assert not evaluate(completions[label], junction.omega, junction.p)
        tails += checked
    source = [(floor, labels, [completions[r] for r in labels] or [fallback])
              for floor, labels in menus]
    print(f"direct source: one carrier LLL; right shells 1..{shells}, {words} right words, "
          f"{partials} right prefixes, {prices} right-label prices, "
          f"{len(completions)} exact left-fiber queries, {tails} left tails", flush=True)
    return source


def prepare_word_state(source):
    """Compile conditional rotations from the completed menus without an energy oracle."""
    from math import atan2, cos, sin, sqrt

    weights = Counter()
    for _, _, words in source:
        share = Fraction(1, len(source) * len(words))
        for word in words:
            weights[word] += share
    assert sum(weights.values()) == 1
    ordered = sorted(weights)
    size = 1 << (len(ordered) - 1).bit_length()
    tree = [Fraction(0)] * (2 * size)
    for i, word in enumerate(ordered):
        tree[size + i] = weights[word]
    for node in reversed(range(1, size)):
        tree[node] = tree[2 * node] + tree[2 * node + 1]

    # Breadth-first statevector on occupied index prefixes. At each such
    # prefix the next qubit starts at zero and receives one controlled Ry.
    active = {1: 1.0}
    gates = []
    for depth in range(size.bit_length() - 1):
        children = {}
        for node, amplitude in active.items():
            left, right = tree[2 * node], tree[2 * node + 1]
            angle = 2 * atan2(sqrt(float(right)), sqrt(float(left)))
            if right:
                gates.append((depth, node - (1 << depth), angle))
                children[2 * node + 1] = amplitude * sin(angle / 2)
            if left:
                children[2 * node] = amplitude * cos(angle / 2)
        active = children
    # Reversible table lookup writes the word, and inverse lookup by word
    # XORs its unique index out. Word ordering is independent of energy.
    inverse = {word: i for i, word in enumerate(ordered)}
    for i, word in enumerate(ordered):
        assert (i ^ inverse[word]) == 0
        assert abs(active[size+i]**2 - float(weights[word])) < 1e-12
    assert abs(sum(a*a for a in active.values()) - 1.0) < 1e-12
    return weights, gates


def check_orbit_preparation(weights, character=1):
    """Prepare and audit a chosen scalar-character state with these orbit masses."""
    from cmath import exp
    from math import pi, sqrt

    degree = len(next(iter(weights)))
    order = 2 * degree
    phases = [exp(-2j * pi * character * j / order) for j in range(order)]

    def orbit(word):
        points = []
        for _ in range(order):
            points.append(word)
            word = shift(word)
        assert word == points[0] and len(set(points)) == order
        return points

    orbit_weights = Counter()
    for word, prob in weights.items():
        orbit_weights[min(orbit(word))] += prob
    amplitudes = {}
    for representative, prob in orbit_weights.items():
        for j, word in enumerate(orbit(representative)):
            assert word not in amplitudes
            amplitudes[word] = sqrt(float(prob / order)) * phases[j]
    assert abs(sum(abs(a)**2 for a in amplitudes.values()) - 1) < 1e-12
    assert all(abs(amplitudes[shift(w)] - phases[1]*a) < 1e-12
               for w, a in amplitudes.items())
    return orbit_weights


def report_source(source, minimum):
    masses = []
    for rank, (score, labels, words) in enumerate(source, 1):
        energies = [energy(word) for word in words]
        mass = Fraction(energies.count(minimum), len(energies))
        masses.append(mass)
        print(f"direct rank={rank} right_min_score={score} labels={labels} "
              f"native_energies={energies} ground_mass={mass}")
    if minimum is not None:
        print(f"direct uniform-rank ground_mass={sum(masses)/len(masses)}")


def native_ball_cap(n, p):
    """Round up Blichfeldt's energy bound using 2/pi < 100/157."""
    if n < 2 or n & (n - 1) or p < 3:
        raise ValueError("expected dyadic degree at least two and an odd prime")
    half = n // 2
    numerator = 100**half * factorial(half + 1) * p
    denominator = 157**half
    target = (numerator + denominator - 1) // denominator
    floor, exact = integer_nthroot(target, half)
    return int(floor if exact else floor + 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=int, nargs=3, metavar=("N", "P", "OMEGA"),
                        default=(8, 3217, 279))
    parser.add_argument("--cap", type=int,
                        help="energy cap (default: native Blichfeldt bound for --state-only, else 2n)")
    parser.add_argument("--state-only", action="store_true",
                        help="stream right shells, then complete and audit the rank mixture")
    menus = ["none", "center", "bits", "rotated", "moments", "proj1", "proj2", "proj3", "proj-full"]
    parser.add_argument("--menus", nargs="+", default=menus, choices=menus)
    args = parser.parse_args()
    n, p, omega = args.input
    cap = args.cap
    if cap is None:
        cap = native_ball_cap(n, p) if args.state_only else 2 * n
    junction = Junction(n, p, omega, cap, build_tables=not args.state_only)
    print(f"input={(n,p,omega)} cap={cap}", flush=True)
    if not args.state_only:
        print(f"LP table construction: {junction.raw_words} child words, "
              f"orbit_labels={tuple(map(len, junction.sides))}", flush=True)
    direct = direct_rank_source(junction)
    if args.state_only:
        weights, gates = prepare_word_state(direct)
        orbit_weights = check_orbit_preparation(weights)
        print(f"pure word state: {len(weights)} distinct words, "
              f"{len(gates)} prefix-controlled rotations, squared amplitudes checked; "
              f"primitive scalar character verified on {len(orbit_weights)} orbits")
        check_cap = min(cap, min(energy(w) for _, _, words in direct for w in words))
        points, native = audit(junction, check_cap)
        minimum = min(map(energy, native), default=None)
        report_source(direct, minimum)
        if minimum is not None:
            ground = sum(wt for word, wt in weights.items() if energy(word) == minimum)
            assert ground == sum(wt for word, wt in orbit_weights.items()
                                 if energy(word) == minimum)
            print(f"pure-state minimum probability={ground}")
        print(f"independent audit through {check_cap}: {points} words, minimum={minimum}, "
              f"number_minima={sum(energy(w) == minimum for w in native)}")
        return
    outputs, sources = [], []
    for menu in args.menus:
        start = monotonic()
        candidates, costs, layers, first_source, projection = select(junction, menu)
        if first_source:
            sources.append((menu, first_source))
        outputs.extend(candidates)
        print(f"{menu}: per_cap_core_counts={[x[1] for x in layers]} "
              f"winning_core_distinct_labels={layers[-1][2] if layers else 0} "
              f"verified={len(candidates)} q={min(map(energy,candidates), default=None)} "
              f"projection={projection} costs={dict(costs)} time={monotonic()-start:.3f}s", flush=True)
    check_cap = min(map(energy, outputs), default=cap)
    points, native = audit(junction, check_cap)
    if outputs:
        audited = set(native)
        assert all(word in audited for word in outputs)
        assert all(energy(word) == check_cap for word in native)
    else:
        assert not native
    report_source(direct, check_cap if outputs else None)
    for menu, (trial, labels, words, core) in sources:
        assert all(any(w) and evaluate(w, omega, p) == 0 for w in words)
        hit = sum(energy(w) == check_cap for w in words) if outputs else 0
        print(f"{menu} first source: trial={trial} core={core} labels={labels} "
              f"energies={list(map(energy, words))} minimum_mass={Fraction(hit,len(words))}")
    print(f"independent_ball_words={points} native_at_first_cap={len(native)} "
          f"witness={outputs[0] if outputs else None}", flush=True)


if __name__ == "__main__":
    main()
