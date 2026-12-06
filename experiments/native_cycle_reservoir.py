"""Condition native signs at the original split prime using one modular doubling cycle."""

from random import Random


def signed_cycles(weights, p):
    """The fixture has one occurrence per signed class."""
    seen = {}
    for i, w in enumerate(weights):
        key = min(w, p - w)
        assert key not in seen and key
        seen[key] = i
    unused = set(seen)
    cycles = []
    while unused:
        base = min(unused)
        weight = base
        cycle = []
        while min(weight, p - weight) in unused:
            key = min(weight, p - weight)
            unused.remove(key)
            pos = seen[key]
            orient = 1 if weights[pos] == weight else -1
            cycle.append((pos, orient))
            weight = 2 * weight % p
        assert min(weight, p - weight) == base
        cycles.append((base, cycle))
    return cycles


def sign_mask_residues(weights, p):
    counts = [0] * p
    counts[0] = 1
    for w in weights:
        forward = counts[-w:] + counts[:-w]
        backward = counts[w:] + counts[:w]
        counts = [a + b for a, b in zip(forward, backward)]
    return counts


def check_cycle_cases():
    target_count = total_checked = flagged_misses = 0
    for p in (3, 5, 7, 11, 17):
        length = 1
        while pow(2, length, p) not in (1, p - 1):
            length += 1
        base = 2 % p
        cap = (1 << length) - 1
        for exterior in ((), (0,), (0, 0), (1,), (1, -2, 0)):
            bits = [base * (1 << j) for j in range(length)] + list(exterior)
            expected = [set() for _ in range(p)]
            for word in range(1 << len(bits)):
                value = sum(w for j, w in enumerate(bits) if (word >> j) & 1) % p
                expected[value].add(word)
            for target in range(p):
                got = set()
                q = (cap + 1) // p
                trials = (q + 1) * (1 << len(exterior))
                for ext in range(1 << len(exterior)):
                    offset = sum(w for j, w in enumerate(exterior) if (ext >> j) & 1)
                    j0 = (target - offset) * pow(base, -1, p) % p
                    for u in range(q + 1):
                        z = j0 + p * u
                        if z > cap:
                            flagged_misses += 1
                            continue
                        word = (ext << length) | z
                        assert (word % (1 << length)) // p == u
                        assert word not in got
                        got.add(word)
                assert got == expected[target]
                if got:
                    assert 2 * len(got) >= trials
                else:
                    assert cap + 1 == p - 1 and not any(w % p for w in exterior)
                target_count += 1
                total_checked += len(got)
    print(f"small cycle cases: {target_count} fibers, {total_checked} word inversions, "
          f"{flagged_misses} explicit failed reads")


def run():
    n, p, omega = 64, 65537, 13987
    assert pow(omega, n, p) == p - 1
    weights = [pow(omega, j, p) for j in range(n)]
    cycles = signed_cycles(weights, p)
    assert [len(cycle) for _, cycle in cycles] == [16] * 4
    base, reserve = cycles[0]
    cap = (1 << len(reserve)) - 1
    exterior = sorted(set(range(n)) - {i for i, _ in reserve})
    inverse = pow(2 * base, -1, p)

    def fill(external, target):
        ext_sum = sum((2 * ((external >> j) & 1) - 1) * weights[i]
                      for j, i in enumerate(exterior))
        register = ((target - ext_sum + base * cap) * inverse) % p
        if register > cap:
            return None
        signs = [0] * n
        for j, i in enumerate(exterior):
            signs[i] = 2 * ((external >> j) & 1) - 1
        for j, (i, orientation) in enumerate(reserve):
            signs[i] = orientation * (2 * ((register >> j) & 1) - 1)
        assert sum(s * w for s, w in zip(signs, weights)) % p == target
        assert register == sum(((signs[i] * orientation + 1) // 2) << j
                               for j, (i, orientation) in enumerate(reserve))
        return tuple(signs)

    # Each cycle hits every residue once except zero. Check the resulting
    # convolution against the full p-bin DP, used only for the fixture audit.
    counts = sign_mask_residues(weights, p)
    s = len(cycles)
    flat = ((p - 1) ** s - (-1) ** s) // p
    assert counts == [flat + (-1) ** s] + [flat] * (p - 1)
    denominator = 1 << len(exterior)
    print(f"native n={n}, p={p}, omega={omega}, cycle lengths {[len(c) for _, c in cycles]}")
    print(f"  signed target-zero assignments {counts[0]} of 2^{n}")
    print(f"  one-cycle success probability {counts[0]}/{denominator}")

    rng = Random(65537)
    successes = misses = 0
    first = None
    for _ in range(256):
        external = rng.randrange(denominator)
        hit = fill(external, 0)
        if hit is not None:
            successes += 1
            first = hit if first is None else first
        else:
            misses += 1
    # Force the one missing readout at a particular exterior assignment.
    target_missing = sum(-weights[i] for i in exterior) % p
    assert fill(0, target_missing) is None
    assert fill(1, target_missing) is not None
    for external in range(4):
        other = fill(external, 0)
        if other is not None and other != first and other != tuple(-x for x in first):
            shorter = [(x - y) // 2 for x, y in zip(first, other)]
            norm = sum(x * x for x in shorter)
            assert 0 < norm < n and sum(x * w for x, w in zip(shorter, weights)) % p == 0
            break
    else:
        raise AssertionError("failed to exhibit the shorter physical subword")
    print(f"  {successes} sampled successes, {misses} sampled misses; "
          f"one deliberate miss verified; shorter subword energy {norm}")


if __name__ == "__main__":
    check_cycle_cases()
    run()
