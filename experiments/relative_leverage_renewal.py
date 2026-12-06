"""Refit a lower-field residual after deleting certified empty physical prefixes.

The selector uses exact grades, separate raw residues and one integer target.
The exhaustive check runs only after the selector has stopped.
"""

from collections import deque
from fractions import Fraction
from functools import cache
from math import gcd, isqrt

from relative_residual_readout import GradeMoments, Residual


def extends(word, prefix):
    return word[: len(prefix)] == prefix


class RemainingRecords:
    """A GradeMoments view excluding a disjoint family of physical prefixes."""

    def __init__(self, base, query, removed=()):
        self.base = base
        self.query = query
        self.removed = removed
        self.moments = cache(self._moments)

    def __getattr__(self, name):
        return getattr(self.base, name)

    def _moments(self, prefix, *query):
        if query != self.query:
            raise ValueError("This prefix partition belongs to another target")
        if any(extends(prefix, cut) for cut in self.removed):
            return None
        rows = self.base.moments(prefix, *query)
        if rows is None:
            return None
        for cut in self.removed:
            if extends(cut, prefix):
                excluded = self.base.moments(cut, *query)
                rows = [a - b for a, b in zip(rows, excluded)]
        return rows if rows[0][0, 0] else None

    def without(self, prefix):
        assert self.moments(prefix, *self.query) is not None
        old = tuple(cut for cut in self.removed if not extends(cut, prefix))
        return RemainingRecords(self.base, self.query, old + (prefix,))

    def children(self, prefix):
        e, f, r, _ = self.query
        left, right, _ = self.base.remaining(prefix, e, f, r)
        bound = isqrt(right if len(prefix) % 2 else left)
        return (prefix + (v,) for v in range(-bound, bound + 1))


class RawHulls:
    """Interval and gcd of all attainable suffix scores, without score tables."""

    def __init__(self, base):
        self.base = base
        self.suffix = cache(self._suffix)

    def _suffix(self, i, e, f, r, s):
        if i == self.base.n:
            return (0, 0, 0) if (e, f, r, s) == (0, 0, 0, 0) else None
        left = i % 2 == 0
        limit = isqrt(e if left else f)
        hull = None
        for v in range(-limit, limit + 1):
            delta = v * self.base.h[i]
            period = self.base.period
            tail = self.suffix(
                i + 1,
                e - v * v if left else e,
                f if left else f - v * v,
                (r - delta if left else r) % period,
                (s if left else s - delta) % period,
            )
            if tail is None:
                continue
            low, high, stride = tail
            low += delta
            high += delta
            if hull is None:
                hull = low, high, stride
            else:
                lo, hi, step = hull
                hull = min(low, lo), max(high, hi), gcd(step, stride, low - lo)
        return hull

    def interval(self, prefix, query):
        e, f, r, target = query
        left, right, rleft = self.base.remaining(prefix, e, f, r)
        used = [x * h for x, h in zip(prefix, self.base.h)]
        rright = (target - r - sum(used[1::2])) % self.base.period
        tail = self.suffix(len(prefix), left, right, rleft, rright)
        if tail is None:
            return None
        low, high, stride = tail
        return low + sum(used), high + sum(used), stride

    def excludes(self, prefix, query):
        interval = self.interval(prefix, query)
        if interval is None:
            return True
        low, high, stride = interval
        target = query[-1]
        return target < low or high < target or (stride != 0 and (target - low) % stride != 0)


def first_profitable_prefix(view, price, hulls, K):
    """Breadth first and lexicographic within depth; test only internal nodes."""
    todo = deque([()])
    probes = 0
    while todo:
        prefix = todo.popleft()
        probes += 1
        weight = price(prefix)
        if K * weight < 1:
            continue
        if hulls.excludes(prefix, view.query):
            return prefix, weight, probes
        if len(prefix) + 1 < view.n:
            todo.extend(view.children(prefix))
    return None, Fraction(0), probes


def exposed_leaves(view, price, K):
    stack = [()]
    words = set()
    queries = 0
    while stack:
        prefix = stack.pop()
        queries += 1
        if K * price(prefix) < 1:
            continue
        if len(prefix) == view.n:
            words.add(prefix)
        else:
            stack.extend(view.children(prefix))
    return words, queries


def demo(K=3):
    base = GradeMoments(16, 97, 19, 7, 3)
    if not isinstance(K, int) or K < 1:
        raise ValueError("The threshold denominator must be a positive integer")
    query = (1, 2, 2, -97)
    view = RemainingRecords(base, query)
    hulls = RawHulls(base)
    rows = []
    total_probes = 0
    previous = None
    for _ in range(base.n * 4):
        fit = Residual(view, *query)
        det = Fraction(str(fit.reduced.det()))
        if previous is not None:
            olddet, weight, oldcount = previous
            # The fitted rational Gram has m copies of each F-coordinate.
            assert det <= olddet * (1 - weight / 2) ** base.n
            assert fit.trials < oldcount
        gate = det < base.p**2 * K**base.n
        price = fit.leverage_price()
        if gate:
            break
        prefix, weight, probes = first_profitable_prefix(view, price, hulls, K)
        total_probes += probes
        if prefix is None:
            return "unresolved", rows, total_probes
        cut_count = int(view.moments(prefix, *query)[0][0, 0])
        rows.append(
            (fit.trials, cut_count, prefix, hulls.interval(prefix, query), weight, probes, det)
        )
        previous = det, weight, fit.trials
        view = view.without(prefix)
    else:
        return "cut cap", rows, total_probes

    # An actual dual form verifies the line in this finite run. For integral
    # field values its ideal norm is at least one, so omitting it is safe.
    if det:
        _, norm_cost = fit.normalized_weights()
        has_form = norm_cost < K ** (base.n // 2)
    else:
        has_form = fit.cost == 0
    exposed, leaf_probes = exposed_leaves(view, price, K)
    target = query[-1]
    found = {x for x in exposed if sum(h * v for h, v in zip(base.h, x)) == target}
    exposed_targets = len(found)
    if has_form:
        found.update(fit.lines())

    # Audit both the initial branch and the final partition independently.
    from joint_raw_target import brute_words

    e, f, r, target = query
    physical = [
        x
        for x in brute_words(base.n, e + f)
        if sum(v * v for v in x[::2]) == e
        and sum(v * v for v in x[1::2]) == f
        and sum(h * v for h, v in zip(base.h[::2], x[::2])) % base.period == r
        and sum(h * v for h, v in zip(base.h[1::2], x[1::2])) % base.period
        == (target - r) % base.period
    ]
    true = {x for x in physical if sum(h * v for h, v in zip(base.h, x)) == target}
    remaining = [x for x in physical if not any(extends(x, cut) for cut in view.removed)]
    assert len(remaining) == fit.trials and true <= set(remaining)
    if rows:
        assert rows[0][-1] >= base.p**2 * K**base.n
    assert found <= true
    if has_form:
        assert found == true
    baseline = RemainingRecords(base, query)
    original_fit = Residual(baseline, *query)
    initial_exposed, initial_readout_probes = exposed_leaves(
        baseline, original_fit.leverage_price(), K
    )
    return (
        "gate",
        rows,
        {
            "remaining": fit.trials,
            "initial": len(physical),
            "targets": len(true),
            "integer_certificate": has_form,
            "exposed": len(exposed),
            "initial_exposed": len(initial_exposed),
            "initial_exposed_targets": len(initial_exposed & true),
            "initial_readout_probes": initial_readout_probes,
            "exposed_targets": exposed_targets,
            "found": len(found),
            "final_scale": float(det / base.p**2) ** (1 / base.n),
            "renewal_probes": total_probes,
            "readout_probes": leaf_probes,
            "hull_states": hulls.suffix.cache_info().currsize,
        },
    )


if __name__ == "__main__":
    status, steps, work = demo()
    assert status == "gate" and [step[1] for step in steps] == [2, 1]
    assert work["integer_certificate"] and work["found"] == work["targets"] == 3
    assert work["remaining"] == 48 and work["initial"] == 51
    assert work["initial_exposed_targets"] == 0 and work["exposed_targets"] == 3
    print("Result", status, work)
    for count, removed, prefix, hull, weight, probes, determinant in steps:
        print(
            "Records, removed, prefix, raw hull, leverage, gate scale, prefix queries",
            count,
            removed,
            prefix,
            hull,
            round(float(weight), 6),
            round(float(determinant / 97**2) ** (1 / 16), 6),
            probes,
        )
