"""Exact finite replay of signed endpoint exchanges; standard library only.

Run: python3 experiments/endpoint_unit_exchange.py
The selector uses bounded endpoint DPs and unit-block exchanges.  Exhaustive
word enumeration is confined to the independent checks below.  This is a
finite correctness replay, not a uniform endpoint-coverage theorem.
"""
from dataclasses import dataclass
from collections import Counter
from itertools import combinations
from math import isqrt
from time import perf_counter


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def norm(x):
    return dot(x, x)


def ball(n, bound):
    """Independent reference enumerator."""
    def rec(prefix, remaining):
        if len(prefix) == n:
            yield prefix
            return
        radius = isqrt(remaining)
        for digit in range(-radius, radius + 1):
            yield from rec(prefix + (digit,), remaining - digit * digit)
    yield from rec((), bound)


def slots(x, bound):
    """Canonical signed unary levels, padded to exact cost bound."""
    result = {
        ("physical", i, 1 if digit > 0 else -1, level):
        (2 * level - 1, i, 1 if digit > 0 else -1)
        for i, digit in enumerate(x)
        for level in range(1, abs(digit) + 1)
    }
    result.update({("slack", j): (1, None, 0)
                   for j in range(bound - norm(x))})
    assert sum(t[0] for t in result.values()) == bound
    return result


@dataclass(frozen=True)
class Token:
    reference: tuple
    direction: int
    cost: int
    score: int
    residue: int
    coordinate: object
    step: int
    ghost: bool = False


def unit_tokens(x, y, bound, weights, mask, ell):
    left, right = slots(x, bound), slots(y, bound)
    tokens = []
    for reference in sorted(left.keys() ^ right.keys()):
        direction = 1 if reference in right else -1
        cost, coordinate, step = (right if direction == 1 else left)[reference]
        step *= direction
        tokens.append(Token(
            reference, direction, direction * cost,
            0 if coordinate is None else weights[coordinate] * step,
            0 if coordinate is None else mask[coordinate] * step % ell,
            coordinate, step))
    residue = sum(t.residue for t in tokens) % ell
    if residue:
        tokens.append(Token(("ghost",), 0, 0, 0, -residue % ell,
                            None, 0, True))
    assert len(tokens) <= 2 * bound + 1
    assert sum(t.cost for t in tokens) == sum(t.score for t in tokens) == 0
    assert sum(t.residue for t in tokens) % ell == 0
    assert tuple(sum(t.step for t in tokens if t.coordinate == i)
                 for i in range(len(x))) == tuple(b - a for a, b in zip(x, y))
    return left, right, tokens


def shortest_block(indices, tokens, ell):
    """0/1 DP, keeping original references and a separate nonempty flag."""
    table = {(0, 0, 0, False): ()}
    for index in indices:
        token = tokens[index]
        for (cost, score, residue, _), chosen in list(table.items()):
            key = (cost + token.cost, score + token.score,
                   (residue + token.residue) % ell, True)
            candidate = chosen + (index,)
            if key not in table or (len(candidate), candidate) < (
                    len(table[key]), table[key]):
                table[key] = candidate
    return table[(0, 0, 0, True)]


def audit_shortest(indices, chosen, tokens, ell):
    """Independent subset search checks the constructive DP on tiny inputs."""
    for size in range(1, len(chosen) + 1):
        for subset in combinations(indices, size):
            if (sum(tokens[i].cost for i in subset) == 0
                    and sum(tokens[i].score for i in subset) == 0
                    and sum(tokens[i].residue for i in subset) % ell == 0):
                assert size == len(chosen)
                return
    raise AssertionError("missing zero block")


def exchange(x, y, bound, weights, mask, ell, h, p):
    """Return all native candidates and the exact exceptional ledger."""
    left, right, tokens = unit_tokens(x, y, bound, weights, mask, ell)
    remaining = list(range(len(tokens)))
    blocks, candidates, large = [], [], 0
    # Integer upper bound for ceil(2 sqrt(bound)).
    twice_root = isqrt(4 * bound)
    twice_root += twice_root * twice_root < 4 * bound
    K = ell * (4 * twice_root + 1) * (4 * max(map(abs, weights)) + 1)
    difference = tuple(b - a for a, b in zip(x, y))
    assert all(t.step * difference[t.coordinate] > 0 for t in tokens
               if t.coordinate is not None)
    while remaining:
        block = shortest_block(remaining, tokens, ell)
        audit_shortest(remaining, block, tokens, ell)
        assert len(block) <= K
        remaining = [i for i in remaining if i not in block]
        g = tuple(sum(tokens[j].step for j in block
                      if tokens[j].coordinate == i) for i in range(len(x)))
        ghost = any(tokens[j].ghost for j in block)
        blocks.append((block, g, ghost))
        if ghost:
            continue
        assert any(g)
        changed_left, changed_right = dict(left), dict(right)
        for j in block:
            token = tokens[j]
            if token.direction == 1:
                changed_left[token.reference] = right[token.reference]
                del changed_right[token.reference]
            else:
                del changed_left[token.reference]
                changed_right[token.reference] = left[token.reference]
        assert sum(t[0] for t in changed_left.values()) == bound
        assert sum(t[0] for t in changed_right.values()) == bound
        u = tuple(a + b for a, b in zip(x, g))
        v = tuple(a - b for a, b in zip(y, g))
        for updated, original in ((u, x), (v, y)):
            assert norm(updated) <= bound
            assert dot(weights, updated) == dot(weights, original)
            assert dot(mask, updated) % ell == dot(mask, original) % ell != 0
        hg = dot(h, g)
        if hg:
            witness = u if hg > 0 else v
            assert dot(h, witness) > dot(h, x)
            assert any(witness) and dot(h, witness) % p == 0
            candidates.append((witness, "improving endpoint"))
        else:
            assert dot(h, g) % p == 0
            candidates.append((g, "zero-lift block"))
            large += norm(g) > bound
    assert sum(norm(g) for _, g, _ in blocks) <= norm(difference) <= 4 * bound
    affordable = [item for item in candidates if norm(item[0]) <= bound]
    if not affordable:
        assert large <= 3
        assert len(blocks) <= 4
        assert sum(abs(a) for a in difference) <= 4 * K
    return affordable, candidates, blocks, K, tokens


def retain(table, value, word, limit, witnesses=4):
    words = table.setdefault(value, [])
    if word not in words:
        words.append(word)
        words.sort()
        del words[witnesses:]
    if len(table) > limit:
        del table[min(table)]


def endpoints(n, p, root, bound, weights, mask, ell, sign):
    """Top distinct signed lifts, omitting native values only at output."""
    h = tuple(sign * ((pow(root, i, p) + p // 2) % p - p // 2)
              for i in range(n))
    limit = 2 * (bound * max(map(abs, h)) // p) + 3
    table = {(0, 0, 0): {0: [()]}}
    for i in range(n):
        following = {}
        for (energy, score, residue), values in table.items():
            radius = isqrt(bound - energy)
            for digit in range(-radius, radius + 1):
                key = (energy + digit * digit, score + weights[i] * digit,
                       (residue + mask[i] * digit) % ell)
                destination = following.setdefault(key, {})
                for value, prefixes in values.items():
                    for prefix in prefixes:
                        retain(destination, value + h[i] * digit,
                               prefix + (digit,), limit)
        table = following
    result = {}
    for (_, score, residue), values in table.items():
        if not score or not residue:
            continue
        for value, points in values.items():
            if value % p:
                best, saved = result.get(score, (None, []))
                if best is None or value > best:
                    result[score] = (value, points[:])
                elif value == best:
                    result[score] = (best, sorted(set(saved + points))[:4])
    return h, result


def audit_endpoint(result, h, reference, bound, weights, mask, ell, p):
    expected = {}
    for x in reference:
        score, residue, value = dot(weights, x), dot(mask, x) % ell, dot(h, x)
        if norm(x) <= bound and score and residue and value % p:
            if score not in expected or value > expected[score][0]:
                expected[score] = (value, {x})
            elif value == expected[score][0]:
                expected[score][1].add(x)
    assert result.keys() == expected.keys()
    for score, (value, points) in result.items():
        assert value == expected[score][0]
        assert set(points) <= expected[score][1]
        assert len(points) == min(4, len(expected[score][1]))


def run_fixture(n, p, root, cap, ell, weights_menu, masks):
    assert pow(root, n, p) == p - 1
    audits, pairs, ghost_pairs, exceptional = [], 0, 0, 0
    found = None
    branches = Counter()
    for bound in range(1, cap + 1):
        for weights in weights_menu:
            for mask in masks:
                for sign in (1, -1):
                    h, result = endpoints(n, p, root, bound, weights, mask, ell, sign)
                    audits.append((result, h, bound, weights, mask))
                    for score, (_, points) in sorted(result.items()):
                        for x, y in combinations(points, 2):
                            good, all_candidates, blocks, K, tokens = exchange(
                                x, y, bound, weights, mask, ell, h, p)
                            pairs += 1
                            branches.update(reason for _, reason in all_candidates)
                            ghost_pairs += any(t.ghost for t in tokens)
                            exceptional += not good
                            strict = norm(tuple(b-a for a, b in zip(x, y))) > bound
                            if good and (found is None or (strict and not found[-1])):
                                witness, reason = min(good, key=lambda item: norm(item[0]))
                                found = (bound, score, x, y, witness, reason,
                                         weights, mask, sign, len(blocks), K, strict)
    # Validation begins here.  No reference word or minimum enters selection.
    reference = list(ball(n, cap))
    for result, h, bound, weights, mask in audits:
        audit_endpoint(result, h, reference, bound, weights, mask, ell, p)
    minimum = min(norm(x) for x in reference if any(x) and
                  sum(pow(root, i, p) * a for i, a in enumerate(x)) % p == 0)
    print(f"PASS n={n}, p={p}: {len(audits)} endpoint DP audits; {pairs} tied pairs; "
          f"{ghost_pairs} with ghost; {exceptional} exceptional ledgers")
    print(f"  candidate branches: {dict(branches)}")
    if found:
        B, score, x, y, witness, reason, weights, mask, sign, count, K, _ = found
        assert norm(witness) == minimum
        print(f"  native minimum {minimum} from B={B}, score={score}, {reason}")
        print(f"  x={x}; y={y}; pair energy={norm(tuple(b-a for a,b in zip(x,y)))}")
        print(f"  witness={witness}; weights={weights}; mask={mask}; sign={sign}")
        _, _, tokens = unit_tokens(x, y, B, weights, mask, ell)
        print(f"  {count} blocks; K={K}; slack={(B-norm(x), B-norm(y))}; "
              f"ghost={any(t.ghost for t in tokens)}")
    else:
        print(f"  no affordable exchange in this finite menu; independent minimum={minimum}")
    return found


def main():
    started = perf_counter()
    found = run_fixture(4, 17, 2, 5, 5,
                        [(1, 1, 1, 1), (1, 2, 3, 4), (1, 2, 4, 8)],
                        [(1, 0, 0, 0), (1, 2, 0, 0)])
    assert found and found[-1], "the fixture must exercise a nontrivial subexchange"
    B, _, x, y, _, _, weights, mask, _, _, _, _ = found
    assert B > min(norm(x), norm(y))
    assert any(t.ghost for t in unit_tokens(x, y, B, weights, mask, 5)[2])
    # An independent small control exercises the improving-endpoint branch.
    weights, mask = (4, 5, 3, 3), (1, 0, 0, 0)
    h, faces = endpoints(4, 17, 2, 6, weights, mask, 5, 1)
    improvements = []
    for x, y in combinations(faces[7][1], 2):
        good, _, _, _, _ = exchange(x, y, 6, weights, mask, 5, h, 17)
        improvements.extend(z for z, reason in good if reason == "improving endpoint")
    audit_endpoint(faces, h, list(ball(4, 6)), 6, weights, mask, 5, 17)
    assert improvements and all(norm(z) == 6 for z in improvements)
    print(f"PASS improving-endpoint control: {improvements[0]}, energy 6 (cap 6)")
    n = 8
    run_fixture(n, 337, 191, 6, 3,
                [(1,) * n, tuple(range(1, n + 1)), (5, 4, 5, 4, 3, 2, 2, 5)],
                [tuple(int(i == j) for i in range(n)) for j in range(2)] + [(1,) * n])
    print(f"  runtime {perf_counter()-started:.3f}s")


if __name__ == "__main__":
    main()
