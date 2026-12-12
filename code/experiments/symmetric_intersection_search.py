"""Exact shared-dyadic-tag search for R intersect bR = one split-prime ideal.

The two charts are scaled orthogonal coefficient cubes. Each tag minimum is
computed by the existing repeated-root min-sum DP, with the nonzero flag and
without scanning the prime residue group or the chart's numerical scale.
The total cost counts every node visited in the tag tree.
"""
from fractions import Fraction as Q
from math import lcm
import json
import time

from ramified_block_transfer import LocalOption, solve as transfer_solve
from row_comparison_search import integer_ball, mul, row_matrix


def conjugate(x):
    return (x[0],) + tuple(-z for z in reversed(x[1:]))


def energy(x):
    return sum(z * z for z in x)


def pi_member(x, j):
    """Exact membership in pi^j R, allowing j greater than the degree."""
    n = len(x)
    k, e = divmod(j, n)
    scale = 1 << k
    if any(z % scale for z in x):
        return False
    word = sum(((z // scale) & 1) << i for i, z in enumerate(x))
    factor = sum(1 << i for i in range(e + 1) if i & e == i)
    while word and word.bit_length() > e:
        word ^= factor << (word.bit_length() - e - 1)
    return word == 0


class IntersectionSearch:
    def __init__(self, n, p, omega, node_cap=100_000):
        # As in the mathematical input, p is supplied as a prime. No trial
        # division or enumeration up to p is part of this algorithm.
        if n < 2 or n & (n - 1) or p < 3 or p % 2 == 0:
            raise ValueError("dyadic degree >=2 and an odd split prime required")
        omega %= p
        if pow(omega, n, p) != p - 1 or pow(omega, 2 * n, p) != 1:
            raise ValueError("the root must have order 2n")
        if type(node_cap) is not int or node_cap < 1:
            raise ValueError("positive integer node cap required")
        self.n, self.p, self.omega, self.cap = n, p, omega, node_cap
        self.powers = tuple(pow(omega, j, p) for j in range(n))
        self.one = (Q(1),) + (Q(0),) * (n - 1)
        self.pi = (1, -1) + (0,) * (n - 2)
        t = omega if omega % 2 == 0 else omega + p
        for _ in range(2):
            total = t ** n + 1
            assert total % p == 0
            a = total // p
            if a % p:
                break
            t += 2 * p
        else:
            raise ValueError("the supplied prime/root preconditions failed")
        assert total % p == 0 and a % 2 and a % p
        g = (-t, 1) + (0,) * (n - 2)
        ginv = tuple(Q(-t ** (n - 1 - j), total) for j in range(n))
        assert mul(g, ginv) == self.one
        b = tuple(z / a for z in mul(g, conjugate(ginv)))
        binv = tuple(a * z for z in mul(conjugate(g), ginv))
        assert mul(b, binv) == self.one
        assert mul(b, conjugate(b)) == (Q(1, a * a),) + (Q(0),) * (n - 1)
        assert all(z.denominator % 2 for z in b + binv)
        # p*b^{-1} is integral; its coefficient rows modulo p are scalar
        # multiples of native evaluation, with at least one nonzero row.
        numerator = tuple(p * z for z in binv)
        assert all(z.denominator == 1 for z in numerator)
        numerator = tuple(map(int, numerator))
        matrix = row_matrix((numerator,), n)
        assert any(row[0] % p for row in matrix)
        assert all((row[j] - row[0] * self.powers[j]) % p == 0
                   for row in matrix for j in range(n))
        # Thus x in R lies in bR iff its ORIGINAL syndrome is zero.
        self.t, self.a, self.b, self.binv = t, a, b, binv
        self.charts = ((self.one, self.one, Q(1)), (b, binv, Q(1, a * a)))

    def syndrome(self, x):
        return sum(a * b for a, b in zip(x, self.powers)) % self.p

    def tag_minimum(self, tag, j, chart):
        """Exact nonzero minimum, including a possible nonzero even lift."""
        c, cinv, scale = self.charts[chart]
        k, e = divmod(j, self.n)
        step, modulus = 1 << k, 1 << (k + 1)
        local = mul(cinv, tag)
        # Odd denominators invert modulo this power of two, never modulo p.
        lift = tuple((z.numerator * pow(z.denominator, -1, modulus)) % modulus
                     for z in local)
        tables = []
        for z in lift:
            options = []
            for bit in (0, 1):
                residue = (z + step * bit) % modulus
                value = residue if 2 * residue <= modulus else residue - modulus
                options.append(LocalOption(bit, (), value != 0, scale * value * value, (value,)))
                if value == 0:
                    # The global zero may be forbidden while this parity is
                    # forced, so its cheapest NONZERO representative is kept.
                    options.append(LocalOption(bit, (), True, scale * modulus * modulus, (modulus,)))
            tables.append(options)
        result = transfer_solve(tables, (e,), require_nonzero=True)
        assert result is not None
        coordinates = tuple(opt.payload[0] for opt in result.witness)
        physical = mul(c, coordinates)
        assert any(coordinates) and energy(physical) == result.cost
        assert all((coordinates[i] - lift[i]) % step == 0 for i in range(self.n))
        parity = tuple((coordinates[i] - lift[i]) // step for i in range(self.n))
        assert pi_member(parity, e)
        difference = tuple(x - z for x, z in zip(physical, tag))
        denominator = lcm(*(z.denominator for z in difference))
        assert denominator % 2 and pi_member(tuple(int(z * denominator) for z in difference), j)
        # All parity-zero representatives have coefficients bounded by step;
        # the exceptional nonzero even representative costs at most 4*step^2.
        assert result.cost <= scale * max(self.n, 4) * step * step
        return result.cost, tuple(physical), result.stats["pair_checks"]

    def native_candidate(self, x):
        if any(z.denominator != 1 for z in x):
            return None
        x = tuple(map(int, x))
        if not any(x) or self.syndrome(x):
            return None
        assert all(z.denominator == 1 for z in mul(self.binv, x))
        return x

    def decision(self, bound):
        if type(bound) is not int or bound < 0:
            raise ValueError("a nonnegative integer threshold is required")
        k = 0
        while (1 << k) ** 2 <= 4 * bound:
            k += 1
        terminal_depth = self.n * k
        powers = [(1,) + (0,) * (self.n - 1)]
        for _ in range(terminal_depth):
            powers.append(mul(powers[-1], self.pi))
        frontier = [(0,) * self.n]
        stats = {"visited": 0, "live": 0, "pair_checks": 0,
                 "rejected_by_first": 0, "rejected_by_second": 0,
                 "terminal_unique_rejections": 0, "live_by_depth": []}
        for depth in range(terminal_depth + 1):
            following, live = [], 0
            for tag in frontier:
                stats["visited"] += 1
                if stats["visited"] > self.cap:
                    return {"status": "RESOURCE_LIMIT", "stats": stats}
                first, x, checks = self.tag_minimum(tag, depth, 0)
                stats["pair_checks"] += checks
                if first > bound:
                    stats["rejected_by_first"] += 1
                    continue
                second, y, checks = self.tag_minimum(tag, depth, 1)
                stats["pair_checks"] += checks
                if second > bound:  # EITHER rejected cube excludes the intersection.
                    stats["rejected_by_second"] += 1
                    continue
                live += 1
                stats["live"] += 1
                for point in (x, y):
                    witness = self.native_candidate(point)
                    if witness is not None:
                        assert energy(witness) <= bound
                        stats["live_by_depth"].append(live)
                        return {"status": "YES", "witness": witness,
                                "energy": int(energy(witness)), "depth": depth, "stats": stats}
                if x == y:
                    raise AssertionError("equal cube minimizers must pass native verification")
                if depth == terminal_depth:
                    # Here a tag has at most one R point in the radius ball.
                    assert (1 << (depth // self.n)) ** 2 > 4 * bound
                    stats["terminal_unique_rejections"] += 1
                    continue
                following.extend((tag, tuple(z + h for z, h in zip(tag, powers[depth]))))
            stats["live_by_depth"].append(live)
            frontier = following
            if not frontier:
                return {"status": "NO", "stats": stats}
        return {"status": "NO", "stats": stats}


def fixture(n, p, omega, known):
    solver = IntersectionSearch(n, p, omega)
    assert any(known) and solver.syndrome(known) == 0
    upper = energy(known)
    words = [x for x in integer_ball(n, upper) if any(x) and solver.syndrome(x) == 0]
    expected = min(map(energy, words))
    no_calls, yes = [], None
    for bound in range(1, upper + 1):
        answer = solver.decision(bound)
        assert answer["status"] != "RESOURCE_LIMIT"
        assert (answer["status"] == "YES") == (bound >= expected)
        if answer["status"] == "YES":
            assert answer["energy"] == expected
            yes = answer
            break
        # Independent enumeration certifies that every retained tag here is
        # genuinely a false positive, not a discarded feasible native word.
        assert all(energy(x) > bound for x in words)
        no_calls.append({"bound": bound, "visited": answer["stats"]["visited"],
                         "false_positive_live_nodes": answer["stats"]["live"],
                         "live_by_depth": answer["stats"]["live_by_depth"],
                         "rejected_by_second": answer["stats"]["rejected_by_second"],
                         "terminal_unique_rejections": answer["stats"]["terminal_unique_rejections"]})
    assert yes is not None
    no_pruning_certificate = solver.a * solver.a >= 16 * max(n, 4)
    if no_pruning_certificate:
        assert all(call["rejected_by_second"] == 0 for call in no_calls)
        assert yes["stats"]["rejected_by_second"] == 0
    capped = IntersectionSearch(n, p, omega, node_cap=1).decision(expected - 1)
    assert capped["status"] == "RESOURCE_LIMIT"
    return {"degree": n, "prime": p, "root": omega, "even_lift_t": solver.t,
            "odd_scale_a": solver.a, "intersection_identity_verified": True,
            "cube_squared_scale": str(Q(1, solver.a * solver.a)),
            "second_chart_cannot_prune_before_uniqueness": no_pruning_certificate,
            "exact_minimum": expected, "minimum_vectors_in_brute_ball":
                sum(energy(x) == expected for x in words),
            "first_feasible": yes, "completed_NO_calls": no_calls,
            "node_cap_guard": capped["status"]}


def replay():
    started = time.monotonic()
    cases = [fixture(4, 17, 2, (-2, 1, 0, 0)),
             fixture(4, 41, 3, (-1, -1, -1, 2))]
    return {"status": "PASS", "cases": cases,
            "runtime_seconds": round(time.monotonic() - started, 3),
            "scope": "Exact finite shared-tag tree; no all-input quasipolynomial tree-size bound."}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
