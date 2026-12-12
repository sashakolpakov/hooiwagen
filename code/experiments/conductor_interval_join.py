"""Exact native SVP search by interval joins down the dyadic conductor tower.

Run with optional positional arguments n p omega and --gauge g. The default
instance is (8, 337, 191). Use --orders 1,3,5 to bisect in a different order
at each conductor level, cycling through the supplied multipliers.
Add --audit for an independent minimum check or
--audit-intervals E to check every cyclic interval through energy E at each node.
Both audits run after the search.
"""

import argparse
from collections import Counter
from dataclasses import dataclass
from math import isqrt

if __package__:
    from .fourier_shell_selection import validate_native
    from .lifted_moment_selection import reference
    from .modular_box_join import ModularBox
else:
    from fourier_shell_selection import validate_native
    from lifted_moment_selection import reference
    from modular_box_join import ModularBox


@dataclass(frozen=True)
class Witness:
    digits: tuple[int, ...]
    residue: int


def collision_bound(n, p):
    """A nonzero difference of equal-residue box words attains this energy cap."""
    if n >= p.bit_length():
        return p.bit_length()  # Use 0/1 words on just these coordinates.
    low = 0
    side = 1 << ((p.bit_length() + n - 1) // n)
    while low + 1 < side:
        middle = (low + side) // 2
        if (middle + 1) ** n > p:
            side = middle
        else:
            low = middle
    return n * side * side


class ConductorIntervals:
    """Query physical residue intervals at exact energy, caching on demand."""

    def __init__(self, n, p, omega, gauge=1):
        validate_native(n, p, omega)
        if gauge % p == 0:
            raise ValueError("the gauge must be nonzero modulo p")
        self.n = n
        self.p = p
        self.omega = omega % p
        self.gauge = gauge % p
        self.weights = tuple(self.gauge * pow(omega, i, p) % p for i in range(n))
        self.nodes = {1: tuple(range(n))}
        for node in range(1, n):
            indices = self.nodes[node]
            self.nodes[2 * node] = indices[::2]
            self.nodes[2 * node + 1] = indices[1::2]
        self.cache = {}
        self.levels = [Counter() for _ in range(n.bit_length())]

    def cyclic(self, node, energy, start, width):
        """Find a witness in start,...,start+width modulo p (both ends included)."""
        if energy < 0 or not 0 <= width < self.p:
            raise ValueError("expected nonnegative energy and a width from 0 to p-1")
        start %= self.p
        end = start + width
        if end < self.p:
            return self.interval(node, energy, start, end)
        witness = self.interval(node, energy, start, self.p - 1)
        if witness is not None:
            return witness
        return self.interval(node, energy, 0, end - self.p)

    def interval(self, node, energy, low, high):
        """Find an actual word with physical residue in the ordinary interval."""
        if energy < 0 or not 0 <= low <= high < self.p:
            raise ValueError("expected nonnegative energy and 0 <= low <= high < p")
        stats = self.levels[node.bit_length() - 1]
        stats["calls"] += 1
        key = (node, energy, low, high)
        if key in self.cache:
            stats["cached"] += 1
            return self.cache[key]

        stats["decisions"] += 1
        result = None
        indices = self.nodes[node]
        if len(indices) == 1:
            magnitude = isqrt(energy)
            if magnitude * magnitude == energy:
                digits = (-magnitude, magnitude) if magnitude else (0,)
                for digit in digits:
                    residue = digit * self.weights[indices[0]] % self.p
                    if low <= residue <= high:
                        result = Witness((digit,), residue)
                        break
        else:
            for even_energy in range(energy + 1):
                result = self._join(node, even_energy, energy - even_energy, low, high)
                if result is not None:
                    break
        if result is None:
            stats["empty_decisions"] += 1
        self.cache[key] = result
        return result

    def _transformed(self, node, energy, sign, shift, low, high):
        # Preimage of [low, high] under r -> (shift + sign*r) mod p.
        start = low - shift if sign == 1 else shift - high
        return self.cyclic(node, energy, start, high - low)

    def _successor(self, node, energy, sign, shift, low, high):
        """Least transformed residue in [low, high], together with its word."""
        stats = self.levels[node.bit_length() - 2]  # Charge the calling parent level.
        stats["successors"] += 1
        witness = self._transformed(node, energy, sign, shift, low, high)
        if witness is None:
            stats["empty_successors"] += 1
            return None
        best = (shift + sign * witness.residue) % self.p
        while low < best:
            middle = (low + best) // 2
            stats["binary_probes"] += 1
            improved = self._transformed(node, energy, sign, shift, low, middle)
            if improved is None:
                low = middle + 1
            else:
                witness = improved
                best = (shift + sign * witness.residue) % self.p
        return best, witness

    def _even_successor(self, node, energy, start, width):
        candidate = self._successor(node, energy, 1, 0, start, self.p - 1)
        if candidate is not None or width == 0:
            return candidate
        # A point beyond p-1 can only be needed up through p-1+width.
        wrapped = self._successor(node, energy, 1, 0, 0, width - 1)
        if wrapped is None:
            return None
        value, word = wrapped
        return self.p + value, word

    def _join(self, node, even_energy, odd_energy, low, high):
        """Seek c <= a <= c+width for c=(low-b) mod p and a in A or A+p."""
        stats = self.levels[node.bit_length() - 1]
        stats["splits"] += 1
        width = high - low
        even_node, odd_node = 2 * node, 2 * node + 1
        reflected = self._successor(odd_node, odd_energy, -1, low, 0, self.p - 1)
        rounds = 0
        result = None
        while reflected is not None:
            rounds += 1
            c, odd_word = reflected
            even = self._even_successor(even_node, even_energy, c, width)
            if even is None:
                break
            a, even_word = even
            if a > c + width:
                reflected = self._successor(odd_node, odd_energy, -1, low, a - width, self.p - 1)
                if reflected is None:
                    break
                next_c, odd_word = reflected
                if next_c > a:
                    # Each continuing miss moves c forward by at least width+2.
                    continue
            digits = tuple(x for pair in zip(even_word.digits, odd_word.digits) for x in pair)
            residue = (even_word.residue + odd_word.residue) % self.p
            if not low <= residue <= high:
                raise AssertionError("join produced a residue outside the parent interval")
            result = Witness(digits, residue)
            break

        assert rounds <= 1 + (self.p - 1) // (width + 2)
        stats["rounds"] += rounds
        stats["H"] = max(stats["H"], rounds)
        if result is None:
            stats["failed_splits"] += 1
            stats["failed_rounds"] += rounds
            stats["failed_H"] = max(stats["failed_H"], rounds)
        return result

    def shortest(self):
        bound = collision_bound(self.n, self.p)
        # For a single coordinate the kernel is exactly pZ.
        energies = (self.p ** 2,) if self.n == 1 else range(1, bound + 1)
        for energy in energies:
            witness = self.interval(1, energy, 0, 0)
            if witness is not None:
                self.verify(1, energy, 0, 0, witness)
                return energy, witness
        raise AssertionError("no word found at the box-collision bound")

    def verify(self, node, energy, start, width, witness):
        indices = self.nodes[node]
        if len(witness.digits) != len(indices) or sum(x*x for x in witness.digits) != energy:
            raise AssertionError("incorrect witness size or squared energy")
        # Rebuild the original evaluation independently of the split and its cached residues.
        original = sum(x * pow(self.omega, i, self.p) for x, i in zip(witness.digits, indices))
        residue = self.gauge * original % self.p
        if residue != witness.residue or (residue - start) % self.p > width:
            raise AssertionError("witness fails the cyclic interval")


class BoxConductorIntervals(ConductorIntervals):
    """Bisect the left child's residue order and carry exact boxes to the right."""

    def __init__(self, n, p, omega, gauge=1, orders=(1,)):
        super().__init__(n, p, omega, gauge)
        self.orders = tuple(value % p for value in orders)
        if not self.orders or 0 in self.orders:
            raise ValueError("specify at least one order, each nonzero modulo p")
        self.inverse_orders = tuple(pow(value, -1, p) for value in self.orders)
        self.leaf_cache = {}

    def interval(self, node, energy, low, high):
        if not 0 <= low <= high < self.p:
            raise ValueError("expected 0 <= low <= high < p")
        return self.cyclic(node, energy, low, high - low)

    def cyclic(self, node, energy, start, width):
        if not 0 <= width < self.p:
            raise ValueError("expected a width from 0 to p-1")
        return self.box_query(node, energy, ModularBox.make(self.p, start, ((1, width),)))

    def box_query(self, node, energy, target):
        if energy < 0:
            raise ValueError("expected a nonnegative energy")
        depth = node.bit_length() - 1
        stats = self.levels[depth]
        stats["calls"] += 1
        key = (node, energy, target)
        if key in self.cache:
            stats["cached"] += 1
            return self.cache[key]

        stats["decisions"] += 1
        stats["max_box_rank"] = max(stats["max_box_rank"], len(target.axes))
        result = None
        indices = self.nodes[node]
        if len(indices) == 1:
            magnitude = isqrt(energy)
            if magnitude * magnitude == energy:
                for digit in ((-magnitude, magnitude) if magnitude else (0,)):
                    residue = digit * self.weights[indices[0]] % self.p
                    leaf_key = (target, residue)
                    if leaf_key not in self.leaf_cache:
                        stats[f"membership_rank_{len(target.axes)}"] += 1
                        self.leaf_cache[leaf_key] = target.representation(self.p, residue)
                    if self.leaf_cache[leaf_key] is not None:
                        result = Witness((digit,), residue)
                        break
        else:
            for even_energy in range(energy + 1):
                result = self._box_join(node, depth, even_energy, energy - even_energy, target)
                if result is not None:
                    break
        if result is None:
            stats["empty_decisions"] += 1
        self.cache[key] = result
        return result

    def _box_join(self, node, depth, even_energy, odd_energy, target):
        stats = self.levels[depth]
        stats["splits"] += 1
        inverse_order = self.inverse_orders[depth % len(self.orders)]
        cells = [(0, self.p - 1)]
        visited = 0
        result = None
        while cells:
            low, high = cells.pop()
            visited += 1
            start = low * inverse_order % self.p
            width = high - low
            cell = ModularBox.make(self.p, start, ((inverse_order, width),))
            even = self.box_query(2 * node, even_energy, cell)
            if even is None:
                continue
            exact = target.shifted(self.p, -even.residue)
            odd = self.box_query(2 * node + 1, odd_energy, exact)
            if odd is not None:
                digits = tuple(x for pair in zip(even.digits, odd.digits) for x in pair)
                result = Witness(digits, (even.residue + odd.residue) % self.p)
                break
            if width == 0:
                continue
            relaxed = target.minus_progression(self.p, start, inverse_order, width)
            if self.box_query(2 * node + 1, odd_energy, relaxed) is None:
                continue
            middle = (low + high) // 2
            cells.extend(((middle + 1, high), (low, middle)))
        stats["cells"] += visited
        stats["max_cells_per_split"] = max(stats["max_cells_per_split"], visited)
        if result is None:
            stats["failed_splits"] += 1
            stats["failed_cells"] += visited
            stats["max_failed_cells"] = max(stats["max_failed_cells"], visited)
        return result


def audit_minimum(search, minimum, chosen):
    native_count = 0
    for energy in range(1, minimum + 1):
        for word in reference(search.n, energy):
            if sum(x * h for x, h in zip(word, search.weights)) % search.p == 0:
                if energy < minimum:
                    raise AssertionError("reference enumeration found a shorter native word")
                native_count += 1
    search.verify(1, minimum, 0, 0, chosen)
    print("minimum audit passed, native words at this energy", native_count)


def audit_intervals(search, bound):
    queries = 0
    witnesses = 0
    for node, indices in search.nodes.items():
        weights = [search.weights[i] for i in indices]
        for energy in range(bound + 1):
            residues = {sum(x * h for x, h in zip(word, weights)) % search.p
                        for word in reference(len(indices), energy)}
            for start in range(search.p):
                present = False
                for width in range(search.p):
                    present |= (start + width) % search.p in residues
                    found = search.cyclic(node, energy, start, width)
                    if (found is not None) != present:
                        raise AssertionError((node, energy, start, width, present))
                    if found is not None:
                        search.verify(node, energy, start, width, found)
                        witnesses += 1
                    queries += 1
    print("cyclic interval audit passed, queries", queries, "verified witnesses", witnesses)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=int, nargs="*", metavar="N_P_OMEGA",
                        help="dyadic degree, odd prime, and root of order twice the degree")
    parser.add_argument("--gauge", type=int, default=1, help="one common nonzero residue multiplier")
    parser.add_argument("--orders", metavar="G1,G2,...",
                        help="use modular-box bisection in these successive residue orders, cyclically")
    parser.add_argument("--audit", action="store_true", help="enumerate the shells through the minimum")
    parser.add_argument("--audit-intervals", type=int, metavar="E",
                        help="enumerate all cyclic queries at every node through energy E")
    args = parser.parse_args()
    if len(args.native) not in (0, 3):
        parser.error("supply all three native parameters together")
    if args.audit_intervals is not None and args.audit_intervals < 0:
        parser.error("the audit energy must be nonnegative")
    n, p, omega = args.native or (8, 337, 191)
    try:
        if args.orders is None:
            search = ConductorIntervals(n, p, omega, args.gauge)
        else:
            orders = tuple(int(piece) for piece in args.orders.split(","))
            search = BoxConductorIntervals(n, p, omega, args.gauge, orders)
    except ValueError as error:
        parser.error(str(error))
    energy, chosen = search.shortest()
    print("input", (n, p, omega), "gauge", search.gauge, "minimum", energy, "witness", chosen.digits)
    if isinstance(search, BoxConductorIntervals):
        print("per-level residue orders", search.orders)
    for depth, stats in enumerate(search.levels):
        print("level", depth, dict(stats))
    if args.audit:
        audit_minimum(search, energy, chosen)
    if args.audit_intervals is not None:
        audit_intervals(search, args.audit_intervals)


if __name__ == "__main__":
    main()
