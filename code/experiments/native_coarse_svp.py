"""Run every positive shell to its ceiling under per-layer state caps.

Requires native_coarse_interval.py in the same directory. Each YES includes
a checked physical word in natural coefficient order. A capped shell is
reported as CAP and never counted as empty.
"""
from argparse import ArgumentParser
from time import monotonic
from itertools import product
from math import gcd

from native_coarse_interval import StateCap, interval_basis


CASES = {
    "pow3_32": (32, (3**32+1)//2, 3, 10),
    "pow3_64": (64, (3**64+1)//2, 3, 10),
    "native_67073": (64, 67073, 1266, 4),
}


def audit_rotation_cut():
    checked = 0
    for n, p, root in ((4, 17, 2), (8, 17, 3)):
        weights = [pow(root, i, p) for i in range(n)]
        assert pow(root, n, p) == p - 1
        for word in product((-1, 0, 1), repeat=n):
            energy = sum(a*a for a in word)
            key = sum(a*w for a, w in zip(word, weights)) % p
            rotations = 0
            current = word
            for j in range(n):
                assert sum(a*w for a, w in zip(current, weights)) % p == key * pow(root, j, p) % p
                cost = 0
                passes = True
                for i, a in enumerate(current, 1):
                    cost += a*a
                    if n*cost > i*energy:
                        passes = False
                        break
                rotations += passes
                current = (-current[-1],) + current[:-1]
            assert 1 <= rotations <= gcd(n, energy)
            checked += 1
    print("rotation coverage and tie bounds checked on", checked, "words", flush=True)


def run(case, order, generated_cap, live_cap, cycle_cut):
    n, p, root, maximum = CASES[case]
    assert pow(root, n, p) == p-1
    sites = list(range(n))
    if order == "descending":
        sites.reverse()
    weights = [pow(root, i, p) for i in sites]
    answers = []
    for budget in range(1, maximum+1):
        start = monotonic()
        # A cost-prefix constraint selects a representative of every rotation orbit.
        prefix_ok = None
        if cycle_cut:
            prefix_ok = lambda i, cost: n * cost <= i * budget
        try:
            words, info = interval_basis(weights, p, 0, 1, budget,
                                         lambda word: (1,), 2, exact=True,
                                         generated_cap=generated_cap, live_cap=live_cap,
                                         prefix_ok=prefix_ok)
        except StateCap as exc:
            answer = "CAP"
            details = f"{exc.kind} count={exc.count} Q={exc.scale} layer={exc.layer}"
        else:
            answer = "YES" if words else "NO"
            details = (f"passes={info['passes']} generated={info['max_generated']}"
                       f" live={info['max_live']}")
            if words:
                assert len(words) == 1
                natural = [0]*n
                for site, digit in zip(sites, words[0]):
                    natural[site] = digit
                assert sum(x*x for x in natural) == budget
                assert sum(x*pow(root, i, p) for i, x in enumerate(natural)) % p == 0
                details += f" word={[(i,x) for i,x in enumerate(natural) if x]}"
        print(case, order, f"B={budget} {answer}", details,
              f"seconds={monotonic()-start:.2f}", flush=True)
        answers.append(answer)
    first = next((i for i, v in enumerate(answers, 1) if v == "YES"), None)
    certified = first is not None and all(v == "NO" for v in answers[:first-1])
    print(case, order, f"certified_minimum={first if certified else 'unknown'}", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=[*CASES, "all"], default="all")
    parser.add_argument("--order", choices=["ascending", "descending", "both"], default="both")
    parser.add_argument("--generated-cap", type=int, default=12000)
    parser.add_argument("--live-cap", type=int, default=1600)
    parser.add_argument("--cycle-cut", action="store_true",
                        help="retain rotations with prefix cost at most i*B/n")
    args = parser.parse_args()
    if args.cycle_cut:
        audit_rotation_cut()
    for case in CASES if args.case == "all" else (args.case,):
        for order in ("ascending", "descending") if args.order == "both" else (args.order,):
            run(case, order, args.generated_cap, args.live_cap, args.cycle_cut)
