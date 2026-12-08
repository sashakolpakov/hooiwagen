"""Check the exact pooled affine ground grade before compiler rounding.

The degree-16 binary graph is the fixture in PHYSICAL_SHELL_FOURIER_PROBES.
This standard-library replay counts the degree-32 ground lifts by the exact
two-row residual formula. It does not evaluate a Gaussian partition.
"""

from collections import Counter


N = 16
H = 0x9B52
MASK = (1 << N) - 1


def rotate(bits, j, degree):
    j %= degree
    return ((bits << j) | (bits >> (degree - j))) & ((1 << degree) - 1)


def product_mod_two(x):
    value = 0
    while x:
        lowest = x & -x
        value ^= rotate(H, lowest.bit_length()-1, N)
        x ^= lowest
    return value


def spread(word):
    return sum(((word >> j) & 1) << (2*j) for j in range(N))


def main():
    weights = Counter(x.bit_count() + product_mod_two(x).bit_count()
                      for x in range(1, MASK+1))
    assert min(weights) == 6
    print(f"binary inputs tested={MASK}, distance=6, attaining={weights[6]}")

    # Through physical grade four both tracks are even. A nonzero word
    # therefore has exactly one signed coefficient of magnitude two.
    base_parameters = []
    for j in range(N):
        for _sign in (-1, 1):
            # Free parity parameters of (2 X^j,0), then (0,2 X^j).
            base_parameters.extend(((0, rotate(H,j,N)), (0, 1 << j)))
    active = 0
    for u1, u2 in base_parameters:
        assert u1 == 0
        for block in (0, 1):
            au = rotate(spread(u1), block, 2*N) ^ rotate(spread(u2), block+1, 2*N)
            active += au & 1
    assert len(base_parameters) == 64 and active == 18
    print(f"base shell={len(base_parameters)}, extended shell=128, "
          f"interleaved odd readings={active}; all first free lanes even")

    # For a fixed common parity, price both residual coordinates by
    # actual integer enumeration, including their minimizing multiplicity.
    def local(parity, targets):
        costs = Counter(sum((v-t)**2 for v,t in zip((v1,v2), targets))
                        for v1 in range(-3, 5) for v2 in range(-3, 5)
                        if v1 % 2 == v2 % 2 == parity)
        return min(costs), costs[min(costs)]

    assert [local(i, (1,0)) for i in (0,1)] == [(1,2), (1,2)]
    assert [local(i, (1,1)) for i in (0,1)] == [(2,4), (0,1)]
    for cap in (3,4):
        sentinel = 2*cap + 1
        weight = sentinel + 1
        floor = weight*(2*N-1)
        # The even reading at y=u=0 pays 2*weight. The other possible
        # cheapest grades are 2*mu for an odd source and sentinel for y=±1.
        choices = [(2*weight, 4, 0), (8, active, 0), (sentinel, 2, 1)]
        cheapest = min(row[0] for row in choices)
        winners = [(number, bit) for grade, number, bit in choices if grade == cheapest]
        assert len(winners) == 1
        multiplicity, bit = winners[0]
        multiplicity *= 2**(2*N-1)
        print(f"B={cap}: ground grade={floor+cheapest}, physical bit={bit}, "
              f"unrounded ground lifts={multiplicity}")


if __name__ == "__main__":
    main()
