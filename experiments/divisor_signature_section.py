"""Integral physical feature sections from low-degree Boolean divisor failures.

Run with python-flint. The compiler propagates HNF rows, without listing words,
joint signatures or raw scores. Native reconstruction prices a bounded binary
section, then checks the integer coordinates, grade and original prime equation.
"""

from dataclasses import dataclass
from itertools import combinations, product
from math import gcd, isqrt, prod

from flint import fmpz_mat


def hnf(rows):
    if not rows:
        return ()
    return tuple(tuple(map(int, row)) for row in fmpz_mat(rows).hnf().tolist() if any(row))


def cut(rows, offset):
    # Zero initial columns in row HNF select the exact integral intersection.
    return tuple(row[offset:] for row in hnf(rows) if not any(row[:offset]))


def contains(basis, row):
    row = list(row)
    for vec in basis:
        j = next(i for i, a in enumerate(vec) if a)
        q, r = divmod(row[j], vec[j])
        if r:
            return False
        row = [a-q*b for a, b in zip(row, vec)]
    return not any(row)


def binary_basis(rows):
    pivots = {}
    for row in rows:
        value = sum((a % 2) << j for j, a in enumerate(row))
        while value:
            j = value.bit_length()-1
            if j not in pivots:
                pivots[j] = value
                break
            value ^= pivots[j]
    return tuple(pivots.values())


class Compiler:
    """Each nonempty subset of at most d tests has one CRT counter."""

    def __init__(self, weights, bound, moduli, degree=1, signed=False):
        if bound < 0 or degree < 0 or not weights:
            raise ValueError("invalid grade, degree or empty physical row")
        if any(m < 2 or gcd(m, prod(moduli[:i])) != 1 for i, m in enumerate(moduli)):
            raise ValueError("tests must be pairwise coprime integers >=2")
        self.weights = tuple(weights)
        self.bound = bound
        self.digits = tuple(range(-isqrt(bound) if signed else 0, isqrt(bound)+1))
        self.pieces = [ms for size in range(1,min(len(moduli),degree)+1)
                       for ms in combinations(moduli, size)]+[()]
        self.periods = [prod(ms) for ms in self.pieces]
        self.width = sum(self.periods)
        initial = tuple(int(r == 0) for period in self.periods for r in range(period))
        self.stats = {"max_rank": 1, "max_entry_bits": 1, "half_hnfs": 0,
                      "products": 0, "max_counter": max(self.periods)}
        split = len(weights)//2
        self.left, lo = self.block(weights[:split], initial)
        self.right, hi = self.block(weights[split:], initial)
        self.extrema = {}
        for g, (left_min, left_max) in lo.items():
            for h, (right_min, right_max) in hi.items():
                if g+h <= bound:
                    a, b = left_min+right_min, left_max+right_max
                    if g+h in self.extrema:
                        a, b = min(a, self.extrema[g+h][0]), max(b, self.extrema[g+h][1])
                    self.extrema[g+h] = a, b

    def block(self, weights, initial):
        states = {0: (initial,)}
        extrema = {0: (0, 0)}
        for i, w in enumerate(weights):
            groups, new_bounds = {}, {}
            for e, basis in states.items():
                lo, hi = extrema[e]
                for a in self.digits:
                    g = e+a*a
                    if g > self.bound:
                        continue
                    groups.setdefault(g, []).extend(self.extend(row, i, a, w) for row in basis)
                    low, high = lo+a*w, hi+a*w
                    if g in new_bounds:
                        low, high = min(low, new_bounds[g][0]), max(high, new_bounds[g][1])
                    new_bounds[g] = low, high
            extrema = new_bounds
            states = {e: hnf(rows) for e, rows in groups.items()}
            for basis in states.values():
                self.stats["half_hnfs"] += 1
                self.stats["max_rank"] = max(self.stats["max_rank"], len(basis))
                self.stats["max_entry_bits"] = max(self.stats["max_entry_bits"],
                    max(abs(a).bit_length() for row in basis for a in row))
        # One matrix per physical coordinate in every modulus block.
        width = len(weights)+1
        def matrices(basis):
            pos, out = 0, []
            for m in self.periods:
                out.append([fmpz_mat([[r[pos+j+width*t] for t in range(m)] for r in basis])
                            for j in range(width)])
                pos += m*width
            return out
        return {e: matrices(basis) for e, basis in states.items()}, extrema

    def extend(self, row, i, a, w):
        width = i+1
        pos, out = 0, []
        for period in self.periods:
            for r in range(period):
                start = pos+((r-w*a) % period)*width
                block = row[start:start+width]
                out.extend(block)
                out.append(a*block[0])
            pos += width*period
        return tuple(out)

    def section(self, energy, target):
        stencils = [fmpz_mat([[int(all((i+j-target) % q for q in ms)) for j in range(m)]
                              for i in range(m)]) for m, ms in zip(self.periods, self.pieces)]
        dim = (len(self.weights)+1)*len(self.pieces)
        rows = []
        for g, left in self.left.items():
            if energy-g not in self.right:
                continue
            cols = []
            for a, b, mask in zip(left, self.right[energy-g], stencils):
                # (1,x_left,x_right) is bilinear in the two augmented features.
                l0, r0 = a[0]*mask, b[0].transpose()
                products = [l0*r0]+[x*mask*r0 for x in a[1:]]+[l0*y.transpose() for y in b[1:]]
                cols.extend(mat.entries() for mat in products)
            self.stats["products"] += len(cols[0])
            for joined in zip(*cols):
                rows.append(joined)
                if len(rows) >= 2*dim+80:
                    rows = list(hnf(rows))
        return cut(rows, dim-len(self.weights)-1)

    def carries(self, energy, p):
        if energy not in self.extrema:
            return ()
        lo, hi = self.extrema[energy]
        return range(lo+(-lo) % p, hi+1, p)


def raw_grade_cut(basis, weights, energy, target):
    # h.x=T*x0 and sum(x)-energy*x0=0 mod 2 hold in the exact grade.
    extra = (0, 2)+(0,)*(len(weights)+1)
    return cut([(sum(a*b for a, b in zip(row[1:], weights))-target*row[0],
                 sum(row[1:])-energy*row[0])+row for row in basis]+[extra], 2)


@dataclass(frozen=True)
class LiftCost:
    parity_rank: int = 0
    masks: int = 0
    prefixes: int = 0
    candidates: int = 0


def physical_lifts(basis, energy, weights, target, p, signed=False, rank_cap=8):
    """Enumerate the parity slice then grade-pruned digit lifts. No empty claim on a cap."""
    if not basis or basis[0][0] != 1:
        return set(), LiftCost()
    directions = binary_basis(r[1:] for r in basis[1:])
    if len(directions) > rank_cap:
        return None, LiftCost(len(directions))
    origin = sum((a % 2) << j for j, a in enumerate(basis[0][1:]))
    answers = set()
    checked = 0
    visited = 0

    def visit(x, e, bits, score):
        nonlocal checked, visited
        visited += 1
        if bits.bit_count() > e:
            return
        if len(x) == len(weights):
            if e == 0:
                checked += 1
                if contains(basis, (1, *x)) and score == target and score % p == 0:
                    answers.add(x)
            return
        for a in range(-isqrt(e) if signed else 0, isqrt(e)+1):
            if a % 2 == bits % 2:
                visit(x+(a,), e-a*a, bits >> 1, score+a*weights[len(x)])

    masks = [origin]
    for u in directions:
        masks += [v^u for v in masks]
    for bits in masks:
        visit((), energy, bits, 0)
    return answers, LiftCost(len(directions), len(masks), visited, checked)


def brute(weights, energy, signed):
    """Independent physical control, used only after compiling the test arms."""
    def go(i, e, row, score):
        if i == len(weights):
            if e == 0:
                yield row, score
            return
        for a in range(-isqrt(e) if signed else 0, isqrt(e)+1):
            yield from go(i+1, e-a*a, row+(a,), score+weights[i]*a)
    return tuple(go(0, energy, (), 0))


def brute_section(words, target, pieces):
    rows = []
    for x, s in words:
        row = []
        for ms in pieces:
            passed = all((s-target) % m != 0 for m in ms)
            row.extend(int(passed)*u for u in (1, *x))
        rows.append(row)
    return cut(rows, (1+len(words[0][0]))*(len(pieces)-1)) if rows else ()


def intersect(left, right):
    if not left or not right:
        return ()
    z = (0,)*len(left[0])
    return cut([r+r for r in left]+[r+z for r in right], len(z))


def controls():
    weights = (-7, 4, 12, -13)
    moduli = (2, 3, 5)
    for degree in [0, 1, 2, 3]:
        compiler = Compiler(weights, 3, moduli, degree, signed=True)
        for e, t in product(range(4), [-10, 0, 3]):
            assert compiler.section(e, t) == brute_section(brute(weights, e, True), t, compiler.pieces)
    print("signed HNF controls: 48 sections agree at degrees 0 through 3")


def native():
    n, p, omega, cap = 8, 113, 40, 5
    weights = [(pow(omega, i, p)+p//2) % p-p//2 for i in range(n)]
    moduli = (11, 13, 23)
    compiled = Compiler(weights, cap, moduli)
    words = {}
    carries, candidates, prefixes, masks = 0, 0, 0, 0
    for e in range(1, cap+1):
        words[e] = set()
        for t in compiled.carries(e, p):
            carries += 1
            lo, hi = compiled.extrema[e]
            assert prod(moduli) > max(hi-t, t-lo)
            basis = raw_grade_cut(compiled.section(e, t), weights, e, t)
            found, cost = physical_lifts(basis, e, weights, t, p)
            assert found is not None
            words[e].update(found)
            candidates += cost.candidates
            prefixes += cost.prefixes
            masks += cost.masks
    positive_cost = dict(compiled.stats)
    target = 0  # Audit of one branch after all carries were processed.
    joint = compiled.section(cap, target)
    marginals = [Compiler(weights, cap, (m,)).section(cap, target) for m in moduli]
    marginal = marginals[0]
    for arm in marginals[1:]:
        marginal = intersect(marginal, arm)
    assert joint == brute_section(brute(weights, cap, False), target, compiled.pieces)
    marginal = raw_grade_cut(marginal, weights, cap, target)
    joint = raw_grade_cut(joint, weights, cap, target)
    separate, both = [physical_lifts(b, cap, weights, target, p)[1] for b in (marginal, joint)]
    assert all(contains(marginal, row) for row in joint)
    assert (separate.parity_rank, both.parity_rank) == (1, 0)
    assert (separate.candidates, both.candidates) == (8, 1)  # Strict over exact integral single-modulus intersections.
    for e in range(1, cap+1):
        assert words[e] == {x for x, s in brute(weights, e, False) if s % p == 0}
    signed_compiler = Compiler(weights, cap, moduli, signed=True)
    counts, signed_arms, signed_checked, signed_prefixes, signed_masks = [], 0, 0, 0, 0
    for e in range(1, cap+1):
        collected = set()
        for t in signed_compiler.carries(e, p):
            signed_arms += 1
            basis = raw_grade_cut(signed_compiler.section(e, t), weights, e, t)
            found, cost = physical_lifts(basis, e, weights, t, p, signed=True)
            assert found is not None
            collected.update(found)
            signed_checked += cost.candidates
            signed_prefixes += cost.prefixes
            signed_masks += cost.masks
        assert collected == {x for x, s in brute(weights, e, True) if s % p == 0}
        counts.append(len(collected))
    assert counts == [0, 0, 0, 0, 32] and words[cap]
    print("native n,p,root", n, p, omega, "weights", weights, "moduli", moduli)
    print("degree-one positive chart, all grade/carry arms", carries, "grade/parity lifts checked",
          candidates, "masks/prefixes", masks, prefixes, "positive shell counts", [len(ws) for ws in words.values()])
    print("raw T=0: marginal ranks", [len(b) for b in marginals], "intersection vs joint",
          len(marginal), len(joint), "marginal / joint reads", separate, both)
    print("joint rows", joint, "all positive ground words", sorted(words[cap]))
    print("unrestricted signed counts", counts, "arms", signed_arms, "grade/parity lifts checked",
          signed_checked, "masks/prefixes", signed_masks, signed_prefixes, "independently verified")
    print("positive / signed compiler costs", positive_cost, signed_compiler.stats)


if __name__ == "__main__":
    controls()
    native()
