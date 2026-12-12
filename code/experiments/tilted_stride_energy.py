"""Find and normalize a two-child minimum at binary-encoded physical energy.

The fixture has labels from 0 to 65536. Each child has a single congruence
and a quadratic energy. Cost splitting uses the same rounded price with
opposite signs. Compile the resulting exact convex sublevels to progressions
and join their signed shell differences with Euclidean floor sums.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt

from cold_window_state import Work
from joint_stride_window_state import Window, pair_count


PRIME = 65537
CENTER = 12345
AMPLITUDE = 2**200


def physical(r, side):
    return (AMPLITUDE + side*(r-CENTER))**2


def rounded_price(r):
    return -2*AMPLITUDE*r + r//2


def tilted(r, side):
    return physical(r, side) + side*rounded_price(r)


def ceil_div(a, b):
    return -((-a)//b)


@dataclass(frozen=True)
class Child:
    side: int
    step: int
    residue: int

    def minimum(self):
        # Before rounding, the label vertex is CENTER - side/4.
        # floor on the left and ceil on the right preserve its minimizers.
        numerator = 4*(CENTER-self.residue)-self.side
        index = numerator//(4*self.step)
        last = (PRIME-1-self.residue)//self.step
        candidates = [self.residue+self.step*min(last, max(0, i))
                      for i in (index, index+1)]
        return min(tilted(r, self.side) for r in candidates)

    def sublevel(self, cost, prefix):
        """Exact AP where the true integer tilted price is at most cost."""
        base = AMPLITUDE**2 - self.side*2*AMPLITUDE*CENTER
        # On the left the floor inequality admits one extra half unit.
        # On the right, subtracting the same floor gives a ceiling.
        rhs = 16*(cost-base) - self.side*8*CENTER + (9 if self.side == 1 else 1)
        if rhs < 0:
            return None
        radius = isqrt(rhs)
        low = max(0, CENTER + ceil_div(-radius-self.side, 4))
        high = min(prefix, PRIME-1, CENTER + (radius-self.side)//4)
        first = low + (self.residue-low) % self.step
        if first > high:
            return None
        return Window(first, self.step, (high-first)//self.step, {(1,0): 1})


class JoinedWindow:
    def __init__(self):
        self.left = Child(1, 3, 0)
        self.right = Child(-1, 5, 1)
        self.left_min = self.left.minimum()
        self.right_min = self.right.minimum()
        self.lower = self.left_min + self.right_min
        self.work = Counter()
        self.floor_work = Work()
        self.tables = {}

    def table(self, child, price, prefix):
        key = child, price, prefix
        if key not in self.tables:
            self.tables[key] = child.sublevel(price, prefix)
            self.work["sublevel_AP_queries"] += 1
        return self.tables[key]

    def count(self, excess, prefix=PRIME-1):
        if excess < 0 or prefix < 0:
            return 0
        self.work["joint_counts"] += 1
        total = 0
        for k in range(excess+1):
            self.work["split_trials"] += 1
            left = self.table(self.left, self.left_min+k, prefix)
            prior = self.table(self.left, self.left_min+k-1, prefix)
            if left == prior:
                continue
            right = self.table(self.right, self.right_min+excess-k, PRIME-1)
            if right is None:
                continue
            for sign, window in ((1, left), (-1, prior)):
                if window is not None:
                    self.work["positive_joins" if sign == 1 else "negative_joins"] += 1
                    total += sign*pair_count(window, right, PRIME, window.last, right.last,
                                             self.floor_work, self.work)
        assert total >= 0
        return total

    def find_minimum(self):
        probes = []

        def check(excess):
            probes.append(excess)
            return self.count(excess) > 0

        if check(0):
            return 0, probes
        low, high = 0, 1
        while not check(high):
            low, high = high, 2*high
        while high-low > 1:
            mid = (low+high)//2
            if check(mid):
                high = mid
            else:
                low = mid
        return high, probes

    def unrank(self, excess, rank):
        if not 0 <= rank < self.count(excess):
            raise ValueError("rank outside the joint count")
        low, high = 0, PRIME-1
        while low < high:
            mid = (low+high)//2
            if self.count(excess, mid) > rank:
                high = mid
            else:
                low = mid+1
        assert self.count(excess, low-1) == rank
        return low

    def ledger(self):
        return dict(self.work, floor_sums=self.floor_work.floor_sums,
                    euclidean_steps=self.floor_work.euclidean_steps)


def main():
    # This source is fully specified without a winning label, its energy or
    # any decision queries at the minimum. Prepare the rank table first.
    preset = JoinedWindow()
    preset_size = preset.count(200)
    preset_labels = [preset.unrank(200, i) for i in range(preset_size)]
    joint = JoinedWindow()
    excess, probes = joint.find_minimum()
    energy = joint.lower + excess
    search_ledger = joint.ledger()
    # Compare the initial and exact-optimum sources before the full-label audit.
    states = []
    for slack in (excess, 200):
        if slack == 200:
            size, labels = preset_size, preset_labels
        else:
            size = joint.count(slack)
            labels = [joint.unrank(slack, i) for i in range(size)]
        assert all(r % 3 == 0 and r % 5 == 1 for r in labels)
        assert len(set(labels)) == size
        ground_mass = Fraction(sum(physical(r,1)+physical(r,-1) == energy
                                   for r in labels), size)
        states.append((slack, labels, ground_mass))
    total_ledger = dict(Counter(joint.ledger()) + Counter(preset.ledger()))

    joined = []
    for r in range(PRIME):
        q = physical(r,1) + physical(r,-1)
        assert tilted(r,1) + tilted(r,-1) == q
        # Flooring independently on both sides would lose one exactly on odd labels.
        independently_floored_right = physical(r,-1) + 2*AMPLITUDE*r + (-r)//2
        assert tilted(r,1) + independently_floored_right == q - (r % 2)
        if r % 3 == 0 and r % 5 == 1:
            joined.append((q,r))
    assert min(joined) == (energy, 12351)
    assert energy == 2*AMPLITUDE**2 + 72 and excess == 72
    assert states == [(72, [12351], Fraction(1)), (200, [12336,12351], Fraction(1,2))]
    for slack, labels, _ in states:
        assert labels == [r for q,r in joined if q <= joint.lower+slack]
    raw_lower = min(physical(r,1) for r in range(0,PRIME,3))
    raw_lower += min(physical(r,-1) for r in range(1,PRIME,5))
    print(f"physical energy bit length {energy.bit_length()}, "
          f"untilted excess bit length {(energy-raw_lower).bit_length()}")
    print(f"tilted lower = 2*A^2 + {joint.lower-2*AMPLITUDE**2}, excess probes {probes}")
    print(f"minimum label 12351, global energy 2*A^2+{excess}")
    for slack, labels, mass in states:
        print(f"excess {slack}: count {len(labels)}, labels {labels}, minimum mass {mass}")
    print(f"minimum search: {search_ledger}")
    print(f"pre-minimum preparation at preset excess 200: {preset.ledger()}")
    print(f"search plus normalization and all rank checks: {total_ledger}")
    print(f"independent label audit: {PRIME} labels, {len(joined)} compatible")


if __name__ == "__main__":
    main()
