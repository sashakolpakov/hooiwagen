"""Enumerate blind Gaussian two-generator cuts in the degree-eight native ideal."""

from collections import Counter
from itertools import combinations, product
from math import isqrt

N = 8
HALF = N // 2
ZERO = (0,) * N


def energy(word):
    return sum(value * value for value in word)


def residue(word, powers, prime):
    return sum(value * power for value, power in zip(word, powers)) % prime


def gaussian_ball(cap):
    radius = isqrt(cap)
    for real in range(-radius, radius + 1):
        imag_radius = isqrt(cap - real * real)
        for imag in range(-imag_radius, imag_radius + 1):
            yield real, imag


def exceptional_words(slot, cap):
    """All nonzero integral words on at most two sites outside the slot."""
    sites = [site for site in range(N) if site % HALF != slot]
    digits = [digit for digit in range(-isqrt(cap), isqrt(cap) + 1) if digit]
    for size in (1, 2):
        for support in combinations(sites, size):
            for values in product(digits, repeat=size):
                if energy(values) <= cap:
                    word = list(ZERO)
                    for site, value in zip(support, values):
                        word[site] = value
                    yield tuple(word)


def one_unit_per_omitted_slot(slot, _cap):
    """The same fixed 64 signed three-site exceptions at every cap."""
    other_slots = [site for site in range(HALF) if site != slot]
    for choices in product(range(4), repeat=len(other_slots)):
        word = list(ZERO)
        for site, choice in zip(other_slots, choices):
            position = site + HALF * (choice // 2)
            word[position] = 1 if choice % 2 else -1
        yield tuple(word)


def module_ball(slot, exceptional, cap):
    """Enumerate X^slot (a+bi) + (c+di)e, where i=X^4."""
    rotated = tuple(-value for value in exceptional[HALF:]) + exceptional[:HALF]
    exceptional_energy = energy(exceptional)
    for c, d in gaussian_ball(cap // exceptional_energy):
        used = (c * c + d * d) * exceptional_energy
        outside = [c * x + d * y for x, y in zip(exceptional, rotated)]
        assert energy(outside) == used
        for a, b in gaussian_ball(cap - used):
            word = outside.copy()
            word[slot] += a
            word[slot + HALF] += b
            yield (a, b), (c, d), tuple(word)


def blind_search(cap, prime, root, menu):
    powers = tuple(pow(root, j, prime) for j in range(N))
    stats = Counter()
    seen = set()
    first = None
    for slot in range(HALF):
        axis_hits = []
        for a, b in gaussian_ball(cap):
            if a or b:
                word = list(ZERO)
                word[slot], word[slot + HALF] = a, b
                if residue(word, powers, prime) == 0:
                    axis_hits.append(tuple(word))
        assert not axis_hits
        for exceptional in menu(slot, cap):
            stats["modules"] += 1
            assert residue(exceptional, powers, prime) != 0
            for inside, outside, word in module_ball(slot, exceptional, cap):
                if word == ZERO:
                    continue
                stats["records"] += 1
                assert 0 < energy(word) <= cap
                if outside == (1, 0):
                    stats["affine_records"] += 1
                if residue(word, powers, prime):
                    continue
                assert any(inside) and any(outside)
                stats["hits"] += 1
                stats["affine_hits"] += outside == (1, 0)
                stats["multiplier_norm", energy(outside)] += 1
                seen.add(word)
                if first is None:
                    first = slot, exceptional, inside, outside, word
    return stats, seen, first


def reference_ball(cap, prime, root):
    """Independent recursion in the original eight integer coefficients."""
    native = set()
    tested = 0

    def visit(prefix, remaining):
        nonlocal tested
        if len(prefix) == N:
            tested += 1
            if any(prefix):
                value = 0
                for coeff in reversed(prefix):
                    value = (root * value + coeff) % prime
                if value == 0:
                    native.add(prefix)
            return
        radius = isqrt(remaining)
        for coeff in range(-radius, radius + 1):
            visit(prefix + (coeff,), remaining - coeff * coeff)

    visit((), cap)
    return tested, native


def small_exception_replay():
    prime, root = 97, 8
    assert pow(root, N, prime) == prime - 1
    by_cap = {}
    expected = {
        1: (48, 384, 0, 0),
        2: (288, 4416, 0, 0),
        3: (288, 9792, 0, 0),
        4: (336, 17472, 64, 16),
    }
    for cap in range(1, 5):
        stats, hits, witness = blind_search(cap, prime, root, exceptional_words)
        by_cap[cap] = hits
        assert (
            stats["modules"],
            stats["records"],
            stats["hits"],
            len(hits),
        ) == expected[cap]
        assert stats["multiplier_norm", 1] == stats["hits"]
        print(
            f"B={cap}: {stats['modules']} modules, {stats['records']} nonzero module records, "
            f"{stats['hits']} native records, {len(hits)} distinct words"
        )
        if witness is not None:
            slot, exceptional, inside, outside, word = witness
            print(
                f"  slot {slot}, e={exceptional}, "
                f"Gaussian coefficients {inside} and {outside}, word={word}"
            )

    tested, original = reference_ball(4, prime, root)
    assert tested == 1713 and len(original) == 16 and min(map(energy, original)) == 4
    assert all(
        hits <= {word for word in original if energy(word) <= cap}
        for cap, hits in by_cap.items()
    )
    assert by_cap[4] == original
    print(
        f"Physical reference: {tested} coefficient words including zero, "
        f"{len(original)} shortest words, {len(by_cap[4])} acquired."
    )


def nonunit_replay():
    prime, root = 881, 767
    assert pow(root, N, prime) == prime - 1
    expected_records = [1024, 2048, 3072, 8192, 14336, 15360, 23552]
    expected_affine = [0, 0, 256, 1280, 2304, 2304, 3328]
    by_cap = {}
    for cap in range(1, 8):
        stats, hits, witness = blind_search(cap, prime, root, one_unit_per_omitted_slot)
        by_cap[cap] = hits
        assert stats["modules"] == 256 and stats["affine_hits"] == 0
        assert stats["records"] == expected_records[cap - 1]
        assert stats["affine_records"] == expected_affine[cap - 1]
        assert stats["hits"] == (64 if cap == 7 else 0)
        assert stats["multiplier_norm", 2] == stats["hits"]
        print(
            f"B={cap}: {stats['modules']} modules, {stats['records']} nonzero module records, "
            f"{stats['affine_records']} affine records, {stats['hits']} native records, "
            f"{len(hits)} distinct words"
        )
        if witness is not None:
            slot, exceptional, inside, outside, word = witness
            print(
                f"  slot {slot}, e={exceptional}, Gaussian coefficients {inside} and {outside}, "
                f"word={word}"
            )

    tested, original = reference_ball(7, prime, root)
    assert tested == 12369 and len(original) == 16
    assert min(map(energy, original)) == 7 and by_cap[7] == original
    assert all(sum(abs(value) for value in word) == 7 for word in original)
    assert not any(by_cap[cap] for cap in range(1, 7))
    print(
        f"Physical reference: {tested} coefficient words including zero, "
        f"{len(original)} shortest words, {len(by_cap[7])} acquired."
    )


if __name__ == "__main__":
    print("n=8, p=97, root=8, up to two exceptional sites")
    small_exception_replay()
    print("n=8, p=881, root=767, one signed site per omitted Gaussian slot")
    nonunit_replay()
