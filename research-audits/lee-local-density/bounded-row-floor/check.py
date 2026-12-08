"""Exhaustive bounded-row syndrome injectivity in degree eight."""
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import monotonic
import json
import sys

HERE = Path(__file__).resolve().parent
N, Q, H = 8, 7, 3


def words(n, budget):
    if not n:
        yield ()
        return
    for first in range(-budget, budget + 1):
        for tail in words(n - 1, budget - abs(first)):
            yield (first,) + tail


def rotates(x):
    out = []
    for _ in range(N):
        out.append(x)
        x = (-x[-1],) + x[:-1]
    return out


def syndrome(a, rotations, q):
    return tuple(sum(ai * xi for ai, xi in zip(a, x)) % q
                 for x in rotations)


def manifest():
    return {name: sha256((HERE / name).read_bytes()).hexdigest()
            for name in ('PROTOCOL.md', 'check.py')}


def audit():
    start = monotonic()
    xs = list(words(N, H))
    assert len(xs) == len(set(xs)) == 833
    rotated = [rotates(x) for x in xs]
    checked, readings = 0, 0
    streams = sha256()
    for a in product((-1, 1), repeat=N):
        images = set()
        for rx in rotated:
            value = syndrome(a, rx, Q)
            assert value not in images, (a, value)
            images.add(value)
            streams.update(bytes(value))
            checked += 1
            readings += N
        assert len(images) == len(xs)
    x = (3,) + (0,) * (N - 1)
    xp = (0, -3) + (0,) * (N - 2)
    assert x != xp and sum(map(abs, x)) == sum(map(abs, xp)) == H
    first = syndrome((1,) * N, rotates(x), 2 * H)
    second = syndrome((1,) * N, rotates(xp), 2 * H)
    assert first == second
    return dict(dimension=N, modulus=Q, lee_cap=H, rows=2**N,
                lee_words=len(xs), row_word_pairs=checked,
                scalar_readings=readings, collisions=0,
                all_syndromes_sha256=streams.hexdigest(),
                boundary_modulus=2*H, boundary_words=[x, xp],
                boundary_common_syndrome=first,
                frozen_sources=manifest(), seconds=monotonic()-start)


if __name__ == '__main__':
    if sys.argv[1:] == ['freeze']:
        with (HERE / 'manifest.json').open('x') as out:
            json.dump(manifest(), out, indent=2)
    elif sys.argv[1:] == ['run']:
        assert json.loads((HERE / 'manifest.json').read_text()) == manifest()
        result = audit()
        with (HERE / 'results.json').open('x') as out:
            json.dump(result, out, indent=2)
        print(json.dumps(result, indent=2))
    else:
        sys.exit('Usage: check.py freeze | run')
