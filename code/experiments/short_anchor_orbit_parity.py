"""Exact replay of a light Gaussian anchor close to the source minimum.

L = N Z[i]^2, with the hash evaluating its first (physical) component.
The anchor squared cost is a = B/16.  The homogeneous direct sum is
Lambda_b perpendicular H_0.  The enumerator counts its actual triples
(x,u,y), including mixed contributions, and independently counts the
affine source bucket at every nonzero residue.
"""

from itertools import product
from math import isqrt


SCALE = 10**12 + 1
MU = SCALE**2
DENOMINATOR = 16


def ball(dimension, cutoff):
    radius = isqrt(cutoff)
    for v in product(range(-radius, radius + 1), repeat=dimension):
        q = sum(c * c for c in v)
        if q <= cutoff:
            yield v, q


def residue(z, root, prime):
    return (z[0] + root * z[1]) % prime


def root_and_native_minimum(prime):
    root = next(x for x in range(1, prime) if x * x % prime == prime - 1)
    native = [q for z, q in ball(2, prime) if q and not residue(z, root, prime)]
    return root, min(native)


def check(prime, cutoff, expected_identity, expected_gap):
    root, native_minimum = root_and_native_minimum(prime)
    assert SCALE % prime and native_minimum == prime
    # Multiply every physical squared cost and the cutoff B+a by 16.
    target = (DENOMINATOR + 1) * cutoff
    good_anchor = cutoff * native_minimum > target
    near = DENOMINATOR * MU + 2 * cutoff > target
    assert (good_anchor, near) == expected_gap

    source = []
    for x, norm in ball(4, target // (DENOMINATOR * MU)):
        hx = SCALE * residue(x, root, prime) % prime
        source.append((DENOMINATOR * MU * norm, hx))
    anchors = [(cutoff * q, residue(z, root, prime))
               for z, q in ball(2, target // cutoff)]
    h0 = [cost for cost, hx in source if hx == 0]
    assert h0.count(0) == 1
    affine = [0] * prime
    for x, norm in ball(4, cutoff // MU):
        if norm:
            affine[SCALE * residue(x, root, prime) % prime] += 1

    orbit_bits = []
    mismatches = []
    singletons = []
    classes_with_background = 0
    for b in range(1, prime):
        count = 0
        homogeneous_background = 0
        for xcost, hx in source:
            for ucost, hu in anchors:
                if (hx - b * hu) % prime:
                    continue
                for ycost in h0:
                    if xcost + ucost + ycost <= target:
                        count += 1
                        if ucost == 0 and xcost + ycost > 0:
                            homogeneous_background += 1
        assert (count - 1) % 4 == 0
        bit = ((count - 1) // 4) % 2
        orbit_bits.append(bit)
        if bit != affine[b] % 2:
            mismatches.append(b)
        if affine[b] == 1:
            singletons.append(b)
        if homogeneous_background:
            classes_with_background += 1
    if expected_identity:
        assert not mismatches
    else:
        assert mismatches
    if near and not good_anchor:
        # At this prime exactly four native anchors, one full orbit, fit.
        assert sum(hu == 0 and cost > 0 for cost, hu in anchors) == 4
        assert len(mismatches) == prime - 1
    if cutoff >= MU:
        # The explicitly planted word (N,0) is the only member of its bucket.
        assert SCALE % prime in singletons and len(singletons) == 4
    else:
        assert not singletons
    print(f"p={prime} root={root} B={cutoff} near={near} native_gap={good_anchor} "
          f"singletons={len(singletons)} one_bits={sum(orbit_bits)} "
          f"mismatches={len(mismatches)}/{prime-1} "
          f"nonzero_background={classes_with_background}")


def main():
    print(f"N={SCALE} source_minimum={MU} anchor_cost=B/{DENOMINATOR}")
    for prime in (29, 13):
        for a, b in [(31, 32), (1, 1), (33, 32), (21, 20)]:
            check(prime, a * MU // b, prime == 29, (prime == 29, True))
    # At a good prime, letting the slack exceed the anchor cost really can fail.
    check(29, 9 * MU // 8, False, (True, False))


if __name__ == "__main__":
    main()
