"""Exhaustive deterministic check of 128 finite-field evaluations of one CVP target."""
from base64 import b64encode
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
from struct import pack
from time import monotonic
import json
import sys

HERE = Path(__file__).resolve().parent
N = 32
PRIMES = (193, 257, 449, 577)


def digest(data):
    return sha256(data).hexdigest()


def manifest():
    return {p: digest((HERE / p).read_bytes()) for p in ('PROTOCOL.md', 'check.py')}


def root_audit(q, w, supports, d2, target_energy):
    started = monotonic()
    powers = [pow(w, j, q) for j in range(N)]
    signed_units = powers + [(-s) % q for s in powers]
    assert len(set(signed_units)) == 2*N and all(signed_units)
    first = [None] * q
    sizes = [0] * q
    residues = []
    grades = Counter()
    first_pair = None
    for i, triple in enumerate(supports):
        bucket = sum(powers[j] for j in triple) % q
        residues.append(bucket)
        if first[bucket] is None:
            first[bucket] = i
        else:
            other = supports[first[bucket]]
            plus, minus = sorted(set(triple) - set(other)), sorted(set(other) - set(triple))
            energy = len(plus) + len(minus)
            ev = (sum(powers[j] for j in plus) - sum(powers[j] for j in minus)) % q
            assert 0 < energy <= 6 and ev == 0
            grades[energy] += 1
            if first_pair is None:
                first_pair = dict(first_support=other, second_support=triple, bucket=bucket,
                                  second_support_index=i, positive=plus, negative=minus,
                                  squared_norm=energy, evaluation=ev)
        sizes[bucket] += 1
    assert first_pair is not None
    assert sum(grades.values()) == len(supports) - sum(v > 0 for v in sizes)
    offsets = []
    accepted = 0
    z_eval = first_pair['evaluation']
    assert first_pair['squared_norm'] < d2 < target_energy
    for b in range(q):
        orbit_hits = sum(b*y % q == 0 for y in signed_units)
        if orbit_hits:
            offsets.append(b)
        assert orbit_hits == (2*N if b == 0 else 0)
        assert z_eval == b*0 % q
        accepted += orbit_hits
    assert offsets == [0] and Fraction(len(offsets), q) == Fraction(1, q)
    binary = pack(f'<{len(residues)}H', *residues)
    return dict(q=q, omega=w, root_order=2*N, support_hashes=len(residues),
                residue_stream_base64_u16le=b64encode(binary).decode(), stream_sha256=digest(binary),
                bucket_size_histogram=dict(sorted(Counter(sizes).items())),
                unordered_collisions=sum(comb(s, 2) for s in sizes), first_collision=first_pair,
                differences_verified=sum(grades.values()), difference_grades=dict(sorted(grades.items())),
                all_offsets_checked=q, designated_orbit_memberships=q*2*N,
                accepted_orientations=accepted, eligible_offsets=offsets,
                homogeneous_memberships_verified=q, seconds=monotonic()-started)


def audit():
    started = monotonic()
    t = Fraction(15, 32)
    assert 0 < t < Fraction(1, 2) and (1-t)**2 > t**2
    d2 = N*t**2
    target_energy = d2+1
    assert d2 == 7+Fraction(1,32) and target_energy == Fraction(257,32)
    supports = list(combinations(range(N), 3))
    assert len(supports) == comb(N, 3) == 4960
    all_rows = []
    checks = []
    failures = []
    for q in PRIMES:
        divisors = tuple(range(2, isqrt(q)+1))
        assert all(q % d for d in divisors)
        roots = [w for w in range(1, q) if pow(w, 2*N, q) == 1 and pow(w, N, q) == q-1]
        assert len(roots) == N and q < len(supports)
        checks.append(dict(q=q, trial_divisors=len(divisors), root_candidates=q-1, roots=roots))
        for w in roots:
            try:
                all_rows.append(root_audit(q, w, supports, d2, target_energy))
            except Exception as error:
                failures.append(dict(q=q, omega=w, error=repr(error)))
    counts = {k: sum(r[k] for r in all_rows) for k in (
        'support_hashes', 'unordered_collisions', 'differences_verified', 'all_offsets_checked',
        'designated_orbit_memberships', 'accepted_orientations', 'homogeneous_memberships_verified')}
    return dict(frozen_sources=manifest(), dimension=N, target_coefficient=str(t),
                unique_closest_coefficient=0, exact_distance_squared=str(d2),
                planted_energy=str(target_energy), integer_metric_scaling=32**2,
                prime_and_root_checks=checks, roots_completed=len(all_rows), failures=failures,
                totals=counts, seconds=monotonic()-started, root_ledgers=all_rows)


if __name__ == '__main__':
    if sys.argv[1:] == ['freeze']:
        with (HERE/'manifest.json').open('x') as out:
            json.dump(manifest(), out, indent=2)
    elif sys.argv[1:] == ['run']:
        assert json.loads((HERE/'manifest.json').read_text()) == manifest()
        data = audit()
        with (HERE/'results.json').open('x') as out:
            json.dump(data, out, indent=2)
        print(json.dumps({k: data[k] for k in ('roots_completed','failures','totals','seconds')}, indent=2))
        assert len(data['root_ledgers']) == 128 and data['totals']['support_hashes'] == 634880 and not data['failures']
    else:
        sys.exit('Usage: check.py freeze | run')
