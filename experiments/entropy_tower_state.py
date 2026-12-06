"""Train and test normalized physical-bit sources from one unmasked root table."""

from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import log, prod

from root_orbit_moments import gaussian_fixture, remove_binary_digit


def run():
    cap, prime, _, weights, _, _, root = gaussian_fixture()
    energy = next(value for value in range(1, cap + 1) if root.get(value))
    count = root[energy]
    physical = tuple(range(10))

    @cache
    def removed(indices):
        if not indices:
            return root
        return remove_binary_digit(removed(indices[:-1]), weights[indices[-1]], prime)

    @cache
    def table(indices):
        reduced = removed(indices)
        result = {}
        for values in product(range(2), repeat=len(indices)):
            key = (energy - sum(weights[i] * v for i, v in zip(indices, values))) % prime
            result[values] = reduced.get(key, 0)
        assert sum(result.values()) == count
        return result

    @cache
    def entropy(indices):
        return -sum(n / count * log(n / count) for n in table(indices).values() if n)

    def mark_indices(node, parents):
        return tuple(sorted(parents + (node,)))

    def ordered_parents(k):
        result = {}
        for i in physical:
            candidates = (p for size in range(min(k, i) + 1)
                          for p in combinations(physical[:i], size))
            result[i] = min(
                candidates,
                key=lambda p: (round(entropy(mark_indices(i, p)) - entropy(p), 12), len(p), p),
            )
        return result

    def chow_liu_parents():
        edges = []
        for i, j in combinations(physical, 2):
            gain = entropy((i,)) + entropy((j,)) - entropy((i, j))
            edges.append((-round(gain, 12), i, j))
        owners = list(physical)
        neighbors = [[] for _ in physical]
        for _, i, j in sorted(edges):
            if owners[i] == owners[j]:
                continue
            source, dest = owners[j], owners[i]
            owners[:] = [dest if label == source else label for label in owners]
            neighbors[i].append(j)
            neighbors[j].append(i)
        result = {0: ()}
        order = [0]
        for i in order:
            for j in neighbors[i]:
                if j not in result:
                    result[j] = (i,)
                    order.append(j)
        return result

    def is_ground(bits):
        if sum(bits[:5]) != 1 or sum(bits[5:]) != 1:
            return False
        x = bits[:5].index(1) - 2
        y = bits[5:].index(1) - 2
        return (x + 2*y) % 5 == 0 and x*x + y*y == energy

    def audit(parents):
        # The exponent count lets us check the relative-entropy lower bound exactly.
        bound_power = Fraction(count**count)
        for i, pred in parents.items():
            joint = table(mark_indices(i, pred))
            previous = table(pred)
            bound_power *= Fraction(
                prod(n**n for n in joint.values()), prod(n**n for n in previous.values())
            )
        total = Fraction(0)
        success = Fraction(0)
        for bits in product(range(2), repeat=len(physical)):
            probability = Fraction(1)
            for i, pred in parents.items():
                prefix = tuple(bits[j] for j in pred)
                nprev = table(pred)[prefix]
                if not nprev:
                    probability *= int(bits[i] == 0)
                    continue
                indices = mark_indices(i, pred)
                njoint = table(indices)[tuple(bits[j] for j in indices)]
                probability *= Fraction(njoint, nprev)
            total += probability
            if is_ground(bits):
                success += probability
        assert total == 1 and success**count >= bound_power
        return success, bound_power

    for name, parents in [
        ("independent", ordered_parents(0)), ("Chow-Liu", chow_liu_parents()),
        ("three earlier parents", ordered_parents(3)),
    ]:
        success, bound_power = audit(parents)
        lower = float(bound_power)**(1 / count)
        print(f"{name}: certified lower bound {lower:.10f}; exact ground mass {success}")
        if name == "three earlier parents":
            assert success == bound_power == 1
    print(f"first occupied energy {energy}, multiplicity {count}, "
          f"{table.cache_info().currsize} distinct local tables")


if __name__ == "__main__":
    run()
