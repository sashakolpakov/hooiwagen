"""Try complete integer intervals from actual native arc-overflow paths.

Run python3 experiments/overflow_word_exchange.py. The learner supplies the
paths, and grade-preserving unit-slot exchanges supply binary choices. An
interval miss leaves the shell unresolved. Small-ball enumeration runs last.
"""

from collections import Counter
from itertools import combinations

if __package__:
    from .endpoint_unit_exchange import ball, dot, norm, shortest_block, unit_tokens
    from .native_arc_certificate import learn_arcs, native_shell_dag, verify_result
else:
    from endpoint_unit_exchange import ball, dot, norm, shortest_block, unit_tokens
    from native_arc_certificate import learn_arcs, native_shell_dag, verify_result


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def negative(x):
    return tuple(-a for a in x)


def blocks(x, y, bound):
    zeros = (0,) * len(x)
    _, _, tokens = unit_tokens(x, y, bound, zeros, zeros, 2)
    remaining = list(range(len(tokens)))
    moves = []
    while remaining:
        block = shortest_block(remaining, tokens, 2)
        move = [0] * len(x)
        for j in block:
            token = tokens[j]
            if token.coordinate is not None:
                move[token.coordinate] += token.step
        assert sum(tokens[j].cost for j in block) == 0
        if any(move):
            moves.append(tuple(move))
        used = set(block)
        remaining = [j for j in remaining if j not in used]
    assert tuple(sum(m[i] for m in moves) for i in range(len(x))) == add(y, negative(x))
    return moves


def decode(base, chain, target, take_early):
    """Backtrack the interval [0,total] using the preceding lengths."""
    word = base
    for value, move, previous in reversed(chain):
        if target > previous or (take_early and value <= target):
            target -= value
            word = add(word, move)
        assert 0 <= target <= previous
    assert target == 0
    return word


def correct_pair(x, y, bound, h, p, work):
    moves = blocks(x, y, bound)
    residues = [dot(h, m) % p for m in moves]
    for scale in sorted({pow(d, -1, p) for d in residues if d}):
        work["scales"] += 1
        base, available, neutral = x, [], []
        for move, d in zip(moves, residues):
            value = scale * d % p
            if value > p // 2:
                base = add(base, move)
                move, value = negative(move), p - value
            if value:
                available.append((value, move))
            else:
                neutral.append(move)

        chain, tail, length = [], [], 0
        for value, move in sorted(available):
            if value <= length + 1:
                chain.append((value, move, length))
                length += value
            else:
                tail.append(move)
        assert chain and chain[0][0] == 1
        # Also test each single unused move as a translation of the interval.
        for offset, start in enumerate([base] + [add(base, m) for m in tail]):
            work["intervals"] += 1
            first = -scale * dot(h, start) % p
            for target in range(first, length + 1, p):
                for early in (False, True):
                    word = decode(start, chain, target, early)
                    if not any(word) and neutral:
                        word = add(word, neutral[0])
                    assert norm(word) <= bound and dot(h, word) % p == 0
                    if any(word):
                        return word, (scale, tuple(b for b, _, _ in chain),
                                      length, target, bool(offset))
    return None


def overflow_words(graph, result):
    pairs = result.alternation.pairs
    all_words, neighbors = set(), set()
    for i, (_, prefix) in enumerate(pairs):
        for j, (suffix, _) in enumerate(pairs):
            word = tuple(graph.edges[k].digit for k in prefix + suffix)
            all_words.add(word)
            if j in (i, (i + 1) % len(pairs)):
                neighbors.add(word)
    return sorted(all_words), neighbors


def search(n, p, root, cap, through, scales=(1,)):
    weights = tuple(pow(root, i, p) for i in range(n))
    assert pow(root, n, p) == p - 1
    work, unknown = Counter(), []
    for e in range(1, through + 1):
        graph = native_shell_dag(n, p, root, e)
        for scale in scales:
            result = learn_arcs(graph, p, scale, cap)
            assert verify_result(graph, p, scale, cap, result)
            work[result.status] += 1
            if result.status == "hit":
                word = tuple(graph.edges[j].digit for j in result.walk)
                return "arc", word, e, None, work, unknown
            if result.status == "no":
                break
            words, neighbors = overflow_words(graph, result)
            for word in words:
                assert len(word) == n and norm(word) == e
                if dot(weights, word) % p == 0:
                    return "splice", word, e, None, work, unknown
            ordered = sorted(words, key=lambda w: (w not in neighbors, w))
            for x, y in combinations(ordered, 2):
                work["pairs"] += 1
                found = correct_pair(x, y, e, weights, p, work)
                if found:
                    word, report = found
                    assert word not in words and 0 < norm(word) <= e
                    return "exchange", word, e, (scale, x, y, report), work, unknown
        else:
            unknown.append(e)
    return "unresolved", None, through, None, work, unknown


def main():
    fixtures = [(4, 17, 2, 1, 5, (1,)), (4, 73, 10, 1, 9, (1,)),
                (8, 17, 3, 1, 4, (1,)), (8, 337, 191, 2, 6, (1,)),
                (8, 97, 8, 3, 8, (1, 2, 3))]
    for n, p, root, cap, through, scales in fixtures:
        status, word, e, details, work, unknown = search(n, p, root, cap, through, scales)
        # Independent small reference, never used to select a path or scale.
        h = tuple(pow(root, i, p) for i in range(n))
        minimum = min(norm(x) for x in ball(n, through) if any(x) and dot(h, x) % p == 0)
        if word is not None:
            assert minimum <= norm(word) <= e and dot(h, word) % p == 0
            if not unknown:
                assert norm(word) == minimum
        print(f"n={n} p={p} cap={cap} through={through}: {status}, "
              f"word={word}, arc shell={e}, reference minimum={minimum}, "
              f"unresolved={unknown}, work={dict(work)}")
        if details:
            arc_scale, x, y, (scale, values, length, target, shifted) = details
            print(f"  arc scale={arc_scale}, x={x}, y={y}; correction scale={scale}, "
                  f"steps={values}, interval=0..{length}, target={target}, "
                  f"one tail shift={shifted}")
        if (n, p) == (8, 97):
            assert 2**n > p and through == n  # Binary pigeonhole cutoff.
            assert status == "exchange" and work["hit"] == 0 and norm(word) == minimum
            assert len(details[-1][1]) >= 2
    print("PASS")


if __name__ == "__main__":
    main()
