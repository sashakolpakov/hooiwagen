"""Complete four signed sites from ordinary LLL rows by a three-site syndrome join.

The degree-128 input uses the original ordering and one LLL reduction. The
incumbent sets the cap. No reference word, support, or target orbit is read.
The default stops at the first verified improvement and runs two support
controls. --tower-rows K also exhausts the first K row menus and audits the
projective tower on their independently discovered signed rotation orbits.
"""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, islice

from cm_reflection_targets import rotations
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


@dataclass
class Work:
    templates: int = 0
    probes: int = 0
    bucket_entries: int = 0
    verified: int = 0


def signed_support(row):
    return tuple(j if value > 0 else -j for j, value in enumerate(row, 1) if value)


def pair_index(n, prime, root):
    values = {sign * (i + 1): sign * pow(root, i, prime) % prime
              for i in range(n) for sign in (1, -1)}
    pairs = defaultdict(list)
    for a, b in combinations(values, 2):
        if abs(a) != abs(b):
            pairs[(values[a] + values[b]) % prime].append((a, b))
    return values, pairs


def completions(templates, values, pairs, n, prime, root, cap, work):
    for template in templates:
        work.templates += 1
        used = {abs(d) for d in template}
        target = -sum(values[d] for d in template)
        for c, value in values.items():
            if abs(c) in used:
                continue
            work.probes += 1
            for a, b in pairs.get((target - value) % prime, ()):
                work.bucket_entries += 1
                digits = (*template, a, b, c)
                if len({abs(d) for d in digits}) != 7:
                    continue
                word = [0] * n
                for d in digits:
                    word[abs(d) - 1] = 1 if d > 0 else -1
                assert 0 < energy(word) <= cap and evaluate(word, root, prime) == 0
                work.verified += 1
                yield tuple(word)


def audit_tower(row_count, reduced, systematic, search, n, prime, root, cap):
    from mixed_real_prime_windows import (
        inherited_audit128, price_reference_leaf, two_summand_audit,
    )

    words = {}
    work = Work()
    for row in reduced[:row_count]:
        for word in search(combinations(signed_support(row), 4), work):
            words.setdefault(min(rotations(word)), word)
    print("Exhausted ordinary rows", row_count, "distinct orbits", len(words), work)
    if not words:
        return
    words = list(words.values())
    pairs = [(pow(root, j, prime), pow(root, -j, prime)) for j in range(1, n, 2)]
    threshold = 1
    while prime**threshold <= 2**(n // 2 - 1) * cap**(n // 2):
        threshold += 1
    print("The following tower audit uses only the words just discovered.")
    first = two_summand_audit(reduced, systematic, pairs, words, n, prime, threshold)
    _, _, passes = inherited_audit128(reduced, systematic, words, first, n, prime, root, cap)
    for k in passes[1]:
        priced = price_reference_leaf(words[k], 8, prime, root)
        assert energy(priced["witness"]) <= energy(words[k])
        print("Independently acquired orbit", k, "degree-eight leaf", priced["price"],
              "nodes", priced["nodes"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tower-rows", type=int, default=0, metavar="K")
    args = parser.parse_args()
    n, prime, root = 128, 5_233_184_513, 3_567_123_032
    if not 0 <= args.tower_rows <= n:
        parser.error("K must be between 0 and 128")
    assert pow(root, n, prime) == prime - 1
    systematic = [tuple(r) for r in native_basis(n, prime, root)]
    reduced = [tuple(r) for r in reduce_rows(systematic, .99)]
    assert all(evaluate(r, root, prime) == 0 for r in reduced)
    incumbent = min(map(energy, reduced))
    cap = incumbent - 1
    if cap < 7:
        raise RuntimeError("seven distinct signed sites exceed the improvement cap")
    values, pairs = pair_index(n, prime, root)
    print("Ordinary LLL incumbent", incumbent, "tested cap", cap,
          "pair entries", sum(map(len, pairs.values())), "distinct keys", len(pairs))

    def search(templates, work):
        return completions(templates, values, pairs, n, prime, root, cap, work)

    support = signed_support(reduced[0])
    work = Work()
    first = next(search(combinations(support, 4), work), None)
    assert first is not None
    print("First row energy", energy(reduced[0]), "support size", len(support),
          "word", signed_support(first), "energy", energy(first), work)
    # Use equally many templates and exhaust them unless a control finds a hit.
    for name, sites in (("same sites, positive signs", tuple(map(abs, support))),
                        ("initial sites, positive signs", range(1, len(support) + 1))):
        control = Work()
        templates = islice(combinations(sites, 4), work.templates)
        hit = next(search(templates, control), None)
        print(name, "word", signed_support(hit) if hit else None, control)
    if args.tower_rows:
        audit_tower(args.tower_rows, reduced, systematic, search, n, prime, root, cap)


if __name__ == "__main__":
    main()
