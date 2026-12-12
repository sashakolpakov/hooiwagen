"""Rank-decreasing fallback on additive binary features of native shell words.

Run from the repository with python3 experiments/native_rank_cuts.py.
An EMPTY subcall excludes words with feature in its particular subspace.
A FOUND subcall may return any physically verified word of the original shell.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt
from random import Random

from native_blind_windows import BinarySpan, blind_search, coordinate_readings, feature_spaces
from native_coarse_interval import brute_words, digit_steps, live_pass, successors


def canonical(rows):
    span = BinarySpan()
    for row in rows:
        span.add(row)
    result = []
    for index, row in sorted(span.pivots.items()):
        for old in reversed(result):
            if row & (1 << (old.bit_length()-1)):
                row ^= old
        result.append(row)
    return tuple(result)


def reduce_in(value, basis):
    for row in reversed(basis):
        if value & (1 << (row.bit_length()-1)):
            value ^= row
    return value


@cache
def intersection(h, v):
    # Eliminate the images of H modulo V, carrying their original lifts in H.
    pivots = {}
    common = []
    for lift in h:
        residual = reduce_in(lift, v)
        while residual:
            j = residual.bit_length()-1
            if j not in pivots:
                pivots[j] = residual, lift
                break
            row, original = pivots[j]
            residual ^= row
            lift ^= original
        else:
            common.append(lift)
    return canonical(common)


def normalized(space):
    return any(row & 1 for row in space)


def feature(word, readings):
    value = 1
    for i, a in enumerate(word):
        value ^= readings[i][a] << 1
    return value


def search(weights, p, target, budget, readings, k, recurse=True, initial=None):
    if k < 1 or budget < 0 or p < 2:
        raise ValueError("invalid search parameters")
    n = len(weights)
    target %= p
    dim = 1 + max((x.bit_length() for row in readings for x in row.values()), default=0)
    h0 = canonical(initial) if initial is not None else tuple(1 << i for i in range(dim))
    info = Counter()
    memo = {}
    # Keep the intersection cache local in cost to this search.
    intersection.cache_clear()

    def scan(h):
        scale, old, saturated = 1, None, False
        children = set()
        while True:
            info['scale_passes'] += 1
            steps = digit_steps(weights, p, budget, scale)
            live, generated = live_pass(steps, p, target, 1, budget, scale, old, True)
            info['peak_generated'] = max(info['peak_generated'], generated)
            if not live[0]:
                break
            if scale >= 4*min(n, budget)*p:
                state = (0, 0)
                word = []
                for i, row in enumerate(steps):
                    digit, state = next((a, dest) for a, _, dest in
                                        successors(state, row, budget, scale)
                                        if dest in live[i+1])
                    word.append(digit)
                word = tuple(word)
                assert sum(a*a for a in word) == budget
                assert sum(a*b for a, b in zip(weights, word)) % p == target
                if reduce_in(feature(word, readings), h):
                    info['found_outside_h'] += 1
                return word, children, saturated
            spaces = feature_spaces(steps, live, budget, scale, readings)
            old = []
            for layer_index, layer in enumerate(spaces):
                keep = set()
                for key in sorted(layer):
                    hprime = intersection(h, canonical(layer[key].rows()))
                    if not normalized(hprime):
                        info['discard_unnormalized'] += 1
                    elif hprime != h:
                        assert len(hprime) < len(h)
                        children.add(hprime)
                    elif len(keep) < k:
                        keep.add(key)
                    else:
                        saturated = True
                        info['omitted_full_groups'] += 1
                        if 'first_saturation' not in info:
                            keys = tuple(sorted((*keep, key)))
                            info['first_saturation'] = dict(
                                h=h, scale=scale, layer=layer_index, k=k, keys=keys,
                                spaces=tuple(canonical(layer[z].rows()) for z in keys))
                old.append(keep)
            if any(not layer for layer in old):
                break
            scale *= 2
        return None, children, saturated

    def visit(h):
        if h in memo:
            info['memo_hits'] += 1
            return memo[h]
        info['calls'] += 1
        if not normalized(h):
            return 'empty', None
        word, children, saturated = scan(h)
        info['proper_edges'] += len(children)
        if h == h0:
            info['root_proper'] = len(children)
            info['root_scan_found'] = int(word is not None)
            info['root_saturated'] = int(saturated)
        if word is not None:
            answer = 'found', word
        else:
            undecided = saturated or (bool(children) and not recurse)
            for child in sorted(children, key=lambda s: (len(s), s)) if recurse else ():
                status, word = visit(child)
                if status == 'found':
                    answer = status, word
                    break
                undecided |= status == 'unknown'
            else:
                answer = ('unknown' if undecided else 'empty'), None
        memo[h] = answer
        return answer

    status, w = visit(h0)
    return status, w, dict(info)


def expand(space):
    result = {0}
    for v in space:
        result |= {x ^ v for x in result}
    return result


def exhaustive():
    rng = Random(99069)
    for dim in range(1, 8):
        for _ in range(30):
            raw = [rng.randrange(1 << dim) for _ in range(rng.randrange(dim+2))]
            h = canonical(raw)
            v = canonical([rng.randrange(1 << dim) for _ in range(rng.randrange(dim+2))])
            assert h == canonical(reversed(raw))
            assert expand(intersection(h, v)) == (expand(h) & expand(v))
    statuses = Counter()
    example = None
    for n, p, weights in [(3, 17, [1, 4, 7]), (4, 17, [1, 2, 4, 8])]:
        for budget in range(5):
            readings = coordinate_readings(n, budget)
            complete = {}
            for word in brute_words(n, budget, True):
                target = sum(a*b for a,b in zip(word, weights)) % p
                complete.setdefault(target, set()).add(word)
            for target, k in product(range(p), (1, 64)):
                status, word, info = search(weights, p, target, budget, readings, k)
                hits = complete.get(target, set())
                if status == 'found':
                    assert word in hits
                elif status == 'empty':
                    assert not hits
                else:
                    assert status == 'unknown' and info['omitted_full_groups'] > 0
                    event = info['first_saturation']
                    assert len(set(event['keys'])) == k+1
                    assert all(intersection(event['h'], v) == event['h']
                               for v in event['spaces'])
                    if example is None:
                        example = (n, p, weights, budget, target, k, len(hits), event)
                if k == 64:
                    assert (status == 'found') if hits else (status == 'empty')
                statuses[status] += 1
    print("210 binary intersection checks, 340 exhaustive status checks", dict(statuses), flush=True)
    assert example is not None
    print("unresolved saturation control (n,p,weights,B,target,K,#hits,event)", example, flush=True)


def native_example():
    n, p, omega, k = 8, 97, 8, 1
    weights = [pow(omega, i, p) for i in range(n)]
    assert pow(omega, n, p) == p-1
    # This fixed five-bit reading was selected in a small fixture search.
    tags = [pow(w, 3, p) & 31 for w in weights]
    for budget in range(1, 5):
        readings = [{a: (a % 2)*v for a in range(-isqrt(budget), isqrt(budget)+1)}
                    for v in tags]
        true = {w for w in brute_words(n, budget, True)
                if sum(x*y for x,y in zip(w, weights)) % p == 0}
        status, word, info = search(weights, p, 0, budget, readings, k)
        full_status, full_word, _ = search(weights, p, 0, budget, readings, 4)
        assert (full_status == 'found' and full_word in true) if true else (full_status == 'empty')
        if budget < 4:
            assert not true and status != 'found'
            print("native n8 p97 budget", budget, "K1", status, "K4", full_status,
                  "exhaustive words", len(true), flush=True)
        else:
            one = search(weights, p, 0, budget, readings, k, recurse=False)[0]
            legacy = blind_search(weights, p, 0, budget, readings, k)[0]
            assert one == legacy == 'unknown'
            assert status == 'found' and word in true and not info['root_scan_found']
            print("native n8 p97 budget 4, one scan", one, "peel", legacy,
                  "recursive", status, "K4", full_status, "word", word, "stats", info, flush=True)


if __name__ == "__main__":
    exhaustive()
    native_example()
