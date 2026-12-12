"""Select native coefficient prefixes using counts on the remaining ball.

The optional dyadic sensor commutes with signed rotation. A prefix proven
empty at the original prime can be forbidden at every cyclic position.
For each starting automaton state the transfer ends at its negative, and
the previous physical digit at the start is the negative of the last digit.
After n emissions the terminal automaton state is independent of the starting
one because no proper pattern prefix has length n. Each admitted word is
therefore counted once, including occurrences crossing the signed seam.

Run with standard Python. The first case performs blind selection at
consecutive positive caps and audits its counts by separate enumeration.
The second checks the explicit work-limit and fallback paths.
"""

import itertools
import json
from collections import defaultdict
from functools import lru_cache
from math import isqrt


def negated(word, modulus):
    return tuple((-value) % modulus for value in word)


def norm(word):
    return sum(value * value for value in word)


def evaluate(word, omega, prime):
    return sum(value * pow(omega, i, prime) for i, value in enumerate(word)) % prime


def ball(dimension, cap):
    if dimension == 0:
        yield ()
        return
    for digit in range(-isqrt(cap), isqrt(cap) + 1):
        for suffix in ball(dimension - 1, cap - digit * digit):
            yield (digit,) + suffix


@lru_cache(None)
def ball_size(dimension, cap):
    if dimension == 0:
        return 1
    return sum(
        ball_size(dimension - 1, cap - digit * digit)
        for digit in range(-isqrt(cap), isqrt(cap) + 1)
    )


class Sensor:
    def __init__(self, n, p, omega, modulus, enabled):
        self.n, self.p, self.omega, self.modulus = n, p, omega, modulus
        assert modulus >= 4 and modulus & (modulus - 1) == 0
        assert n & (n - 1) == 0 and pow(omega, n, p) == p - 1
        residue = (omega + (p - 1) // (2 * n)) % (modulus // 2)
        self.weight = 2 * (residue or 1) if enabled else 0

    def encode(self, word):
        previous = -word[-1]
        out = []
        for value in word:
            out.append((value + self.weight * previous) % self.modulus)
            previous = value
        return tuple(out)

    def digit(self, emitted, previous):
        residue = (emitted - self.weight * previous) % self.modulus
        return (residue + self.modulus // 2) % self.modulus - self.modulus // 2


class SurvivorCounter:
    def __init__(self, sensor, cap, cuts):
        self.sensor, self.cap = sensor, cap
        self.patterns = set(cuts) | {negated(w, sensor.modulus) for w in cuts}
        self.states = sorted(
            {()} | {w[:j] for w in self.patterns for j in range(1, len(w))},
            key=lambda s: (len(s), s),
        )
        index = {s: i for i, s in enumerate(self.states)}
        self.negative = [index[negated(s, sensor.modulus)] for s in self.states]
        self.transitions = {}
        for i, state in enumerate(self.states):
            for digit in range(sensor.modulus):
                word = state + (digit,)
                if any(word[-len(w) :] == w for w in self.patterns):
                    continue
                end = max(
                    (w for w in self.states if not w or word[-len(w) :] == w), key=len
                )
                self.transitions[i, digit] = index[end]
        self.states_evaluated = 0
        self.transition_attempts = 0
        self.prefix_steps = 0
        self.counts = {}
        self.high_parents_expanded = 0
        self.largest_expanded_level = 0
        self.fiber_bound_computations = 0
        self.tail = lru_cache(None)(self._tail)

    def _tail(self, remaining, left, state, prev, terminal, last):
        self.states_evaluated += 1
        if not remaining:
            return int(state == terminal and prev == last and left < self.cap)
        count = 0
        for digit in range(-isqrt(left), isqrt(left) + 1):
            self.transition_attempts += 1
            emitted = (digit + self.sensor.weight * prev) % self.sensor.modulus
            new_state = self.transitions.get((state, emitted))
            if new_state is not None:
                count += self.tail(
                    remaining - 1,
                    left - digit * digit,
                    new_state,
                    digit,
                    terminal,
                    last,
                )
        return count

    def count(self, prefix):
        if prefix in self.counts:
            return self.counts[prefix]
        total = 0
        for start, terminal in enumerate(self.negative):
            for last in range(-isqrt(self.cap), isqrt(self.cap) + 1):
                prev, state, left = -last, start, self.cap
                for emitted in prefix:
                    self.prefix_steps += 1
                    digit = self.sensor.digit(emitted, prev)
                    state = self.transitions.get((state, emitted))
                    left -= digit * digit
                    if left < 0 or state is None:
                        break
                    prev = digit
                else:
                    total += self.tail(
                        self.sensor.n - len(prefix), left, state, prev, terminal, last
                    )
        self.counts[prefix] = total
        return total


def slices(sensor, cap, prefix):
    """Disjoint physical slices, indexed by the actual final coefficient."""
    for last in range(-isqrt(cap), isqrt(cap) + 1):
        prev = -last
        head = []
        for emitted in prefix:
            prev = sensor.digit(emitted, prev)
            head.append(prev)
        if len(prefix) == sensor.n:
            if head[-1] == last and norm(head) <= cap:
                yield tuple(head), (), 0
        else:
            left = cap - norm(head) - last * last
            if left >= 0:
                yield tuple(head), (last,), left


def price(sensor, cap, prefix, execute):
    """The estimated budget counts generated half words, before residue matches."""
    records = 0
    matches = 0
    attempts = 0
    for head, tail, left in slices(sensor, cap, prefix):
        free = sensor.n - len(head) - len(tail)
        a = free // 2
        b = free - a
        if not execute:
            records += ball_size(a, left) + ball_size(b, left)
            continue
        tables = defaultdict(list)
        for half in ball(a, left):
            records += 1
            tables[evaluate(half, sensor.omega, sensor.p)].append(half)
        head_residue = evaluate(head + (0,) * free + tail, sensor.omega, sensor.p)
        shift = pow(sensor.omega, len(head), sensor.p)
        inv = pow(shift, -1, sensor.p)
        for half in ball(b, left):
            records += 1
            need = (
                -head_residue * inv
                - pow(sensor.omega, a, sensor.p)
                * evaluate(half, sensor.omega, sensor.p)
            ) % sensor.p
            for first in tables.get(need, ()):
                matches += 1
                if norm(first) + norm(half) > left:
                    continue
                attempts += 1
                word = head + first + half + tail
                if any(word):
                    assert (
                        norm(word) <= cap
                        and evaluate(word, sensor.omega, sensor.p) == 0
                    )
                    assert sensor.encode(word)[: len(prefix)] == prefix
                    return word, records, matches, attempts
    return None, records, matches, attempts


def choose(counter, denominator, record_cap):
    """Expand prefixes only while their anchored survivor mass is large enough."""
    total = counter.count(())
    level = [()]
    eligible = []
    while level and len(level[0]) < counter.sensor.n:
        next_level = []
        counter.high_parents_expanded += len(level)
        counter.largest_expanded_level = max(counter.largest_expanded_level, len(level))
        assert len(level) <= denominator
        for node in level:
            for digit in range(counter.sensor.modulus):
                prefix = node + (digit,)
                mass = counter.count(prefix)
                if mass == 0 or mass * denominator < total:
                    continue
                counter.fiber_bound_computations += 1
                work = price(counter.sensor, counter.cap, prefix, execute=False)[1]
                if work <= record_cap:
                    eligible.append((-mass, work, prefix))
                else:
                    next_level.append(prefix)
        level = next_level
    return min(eligible) if eligible else None


def solve(sensor, cap, denominator, record_cap, fallback_limit):
    assert 2 * isqrt(cap) < sensor.modulus
    cuts = []
    audits = []
    steps = []
    while True:
        counter = SurvivorCounter(sensor, cap, cuts)
        total = counter.count(())
        candidate = choose(counter, denominator, record_cap) if total else None
        work = {
            "remaining": total,
            "prefix_counts": len(counter.counts),
            "automaton_states": len(counter.states),
            "transfer_subproblems": counter.states_evaluated,
            "high_parents_expanded": counter.high_parents_expanded,
            "largest_expanded_level": counter.largest_expanded_level,
            "fiber_bound_computations": counter.fiber_bound_computations,
            "transfer_transitions": counter.transition_attempts,
            "prefix_digit_steps": counter.prefix_steps,
        }
        if not total:
            status, witness = "empty", None
        elif candidate is not None:
            negative_mass, bound, prefix = candidate
            witness, records, matches, checks = price(sensor, cap, prefix, execute=True)
            assert records <= bound
            work.update(
                prefix=list(prefix),
                anchored_mass=-negative_mass,
                half_record_bound=bound,
                actual_half_records=records,
                residue_matches=matches,
                verified_combinations=checks,
            )
            status = "hit" if witness is not None else "cut"
        elif total > fallback_limit:
            status, witness = "unknown", None
        else:
            # Enumerate only surviving complete words, by the same count oracle.
            frontier = [()]
            witness = None
            words_checked = 0
            while frontier and witness is None:
                node = frontier.pop()
                if len(node) < sensor.n:
                    for digit in range(sensor.modulus):
                        child = node + (digit,)
                        if counter.count(child):
                            frontier.append(child)
                else:
                    for word, _, _ in slices(sensor, cap, node):
                        words_checked += 1
                        if any(word) and not evaluate(word, sensor.omega, sensor.p):
                            witness = word
                            break
            status = "fallback_hit" if witness is not None else "fallback_empty"
            work.update(
                fallback_words=words_checked,
                prefix_counts=len(counter.counts),
                transfer_subproblems=counter.states_evaluated,
                transfer_transitions=counter.transition_attempts,
                prefix_digit_steps=counter.prefix_steps,
            )
        audits.append((tuple(cuts), dict(counter.counts)))
        work["result"] = status
        steps.append(work)
        counter.tail.cache_clear()
        if status != "cut":
            return status, witness, steps, audits
        cuts.append(prefix)


def audit(sensor, cap, status, witness, rounds):
    # This exhaustive control starts after selection, including all failed queries.
    pool = [(word, sensor.encode(word)) for word in ball(sensor.n, cap) if any(word)]
    native = [word for word, _ in pool if not evaluate(word, sensor.omega, sensor.p)]
    if status == "empty" or status == "fallback_empty":
        assert not native
    elif status == "hit" or status == "fallback_hit":
        assert witness in native
    for cuts, queries in rounds:
        expected = dict.fromkeys(queries, 0)
        for word, code in pool:
            double = code + negated(code, sensor.modulus)
            wrapped = double + code
            if any(
                any(wrapped[i : i + len(cut)] == cut for i in range(2 * sensor.n))
                for cut in cuts
            ):
                assert word not in native
                continue
            for length in range(sensor.n + 1):
                prefix = code[:length]
                if prefix in expected:
                    expected[prefix] += 1
        assert queries == expected
    return len(pool), len(native)


def replay(n, prime, omega, cap, enabled, denominator, record_cap, fallback_limit=0):
    sensor = Sensor(n, prime, omega, 8, enabled)
    results = []
    for threshold in range(1, cap + 1):
        status, witness, steps, audits = solve(
            sensor, threshold, denominator, record_cap, fallback_limit
        )
        size, native = audit(sensor, threshold, status, witness, audits)
        results.append(
            {
                "cap": threshold,
                "status": status,
                "witness": witness,
                "terminal_exhaustion": status.startswith("fallback_"),
                "brute_ball_size": size,
                "brute_native_count": native,
                "steps": steps,
            }
        )
        if status not in ("empty", "fallback_empty"):
            break
    return {
        "degree": n,
        "prime": prime,
        "root": omega,
        "modulus": sensor.modulus,
        "weight": sensor.weight,
        "frequency_denominator": denominator,
        "half_record_cap": record_cap,
        "exhaustive_fallback_limit": fallback_limit,
        "results": results,
    }


if __name__ == "__main__":
    main = replay(8, 97, 8, 4, True, 64, 24)
    assert [t["status"] for t in main["results"]] == ["empty", "empty", "empty", "hit"]
    winning = main["results"][-1]
    assert len(winning["steps"]) >= 3 and norm(winning["witness"]) == winning["cap"]
    sizes = [step["remaining"] for step in winning["steps"]]
    assert all(left > right for left, right in itertools.pairwise(sizes))
    unknown = replay(4, 17, 2, 1, False, 1, 0, fallback_limit=3)
    fallback = replay(4, 17, 2, 1, False, 1, 0, fallback_limit=8)
    assert unknown["results"][0]["status"] == "unknown"
    assert fallback["results"][0]["status"] == "fallback_empty"
    assert fallback["results"][0]["steps"][0]["fallback_words"] == 8
    print(
        json.dumps(
            {
                "selector": main,
                "work_limit_control": unknown,
                "exhaustive_fallback_control": fallback,
            },
            indent=2,
        )
    )
