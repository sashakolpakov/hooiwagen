"""State preparation with correlated wrapped lower bounds for a native junction.

The selector compares all right signed shells from one through its input cap
(at most three) and completes only the chosen labels in the left ball.
The independent final audit checks all native energies through four.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, lcm

from sympy import Matrix, Rational

from learned_tower_prices import centered, is_odd_prime, prepare_word_state
from tower_seed import energy, evaluate, interleave


def signed_shell(weights, e, p):
    """Through energy three, all digits are 0,+1,-1."""
    for indices in combinations(range(len(weights)), e):
        for signs in product((-1, 1), repeat=e):
            label = sum(weights[i] * s for i, s in zip(indices, signs)) % p
            yield label, tuple(zip(indices, signs))


def dense(dimension, sparse):
    word = [0] * dimension
    for i, s in sparse:
        word[i] = s
    return tuple(word)


def carrier_rows(weights, prime):
    m = len(weights)
    basis = Matrix([weights] + [[prime * int(i == j) for i in range(m)] for j in range(1, m)])
    reduced = sorted(basis.lll(delta=Rational(99, 100)).tolist(),
                     key=lambda w: (sum(x*x for x in w), w))
    active = [[int(x) for x in row] for row in reduced if row[0] % prime]
    assert all(all((x-row[0]*s) % prime == 0 for x,s in zip(row,weights)) for row in active)
    return active


def build_price(rows, p, method, costs):
    """Return an integer proportional to the lower price at this fixed rank."""
    if method == 'none':
        return lambda label: 0
    gram = Matrix(rows) * Matrix(rows).T
    dim = len(rows)
    multipliers = [row[0] for row in rows]
    if method == 'diag':
        ds = [sum(abs(int(gram[i,j])) for j in range(dim)) for i in range(dim)]
        denominator = lcm(*ds)
        scaled = [denominator // d for d in ds]

        def diagonal(label):
            return sum(s * centered(h*label,p)**2 for h,s in zip(multipliers,scaled))
        return diagonal

    # Minimize y^T adj(WW^T) y exactly. For every improving y, its i-th
    # coordinate obeys y_i^2 <= (centered upper bound) * (WW^T)_ii.
    denominator = int(gram.det())
    adj = [[int(x) for x in row] for row in gram.adjugate().tolist()]
    diag = [int(gram[i,i]) for i in range(dim)]

    def numerator(y):
        return sum(y[i] * sum(x*z for x,z in zip(row,y)) for i,row in enumerate(adj))

    def wrapped(label):
        residues = [centered(h*label,p) for h in multipliers]
        incumbent = numerator(residues)
        lists = []
        for c, d in zip(residues, diag):
            radius = isqrt(incumbent*d // denominator)
            first = -radius + (c + radius) % p
            lists.append(range(first, radius+1, p))
        for y in product(*lists):
            costs["CVP_tuples"] += 1
            incumbent = min(incumbent, numerator(y))
        return incumbent

    return wrapped


def select(n, p, omega, left_cap, right_cap, ranks, methods):
    half = n // 2
    left_weights = [pow(omega, 2*j, p) for j in range(half)]
    right_weights = [-omega * h % p for h in left_weights]
    rotations = [pow(omega, 2*j, p) for j in range(n)]
    rows = carrier_rows(left_weights, p)
    costs = Counter()
    charts = [(method, k) for method in methods for k in ([0] if method == 'none' else ranks)
              if k <= len(rows)]
    evaluators = {key: build_price(rows[:key[1]], p, key[0], costs) for key in charts}
    floors, winners = {}, {}
    for e in range(1, right_cap+1):
        for label, sparse in signed_shell(right_weights, e, p):
            costs["right_words"] += 1
            if not label or label != min(label*t % p for t in rotations):
                continue
            for key in charts:
                method, k = key
                score = evaluators[key](label)
                costs[method+"_calls"] += 1
                slot = method, k, e
                if slot not in floors or score < floors[slot]:
                    floors[slot] = score
                    winners[slot] = {}
                if score == floors[slot]:
                    previous = winners[slot].get(label)
                    if previous is None or sparse < previous:
                        winners[slot][label] = sparse
    # Only now complete the acquired labels. All queries share one left pass.
    selected = {r for table in winners.values() for r in table}
    best_left = {}
    for e in range(1, left_cap+1):
        for label, sparse in signed_shell(left_weights, e, p):
            costs["left_words"] += 1
            if label in selected and (label not in best_left or (e, sparse) < best_left[label]):
                best_left[label] = (e, sparse)
    fallback = (p,) + (0,) * (n-1)
    menus = defaultdict(list)
    for method, k in charts:
        for e in range(1, right_cap+1):
            win = winners.get((method,k,e), {})
            labels = sorted(win)
            words = []
            for r in labels:
                if r not in best_left:
                    words.append(fallback)
                    continue
                word = interleave(dense(half,best_left[r][1]), dense(half,win[r]))
                assert any(word) and evaluate(word,omega,p) == 0
                words.append(word)
            menus[method].append(((k,e), labels, words or [fallback]))
    print(f"active_carrier_rows={len(rows)} selected_labels={len(selected)} "
          f"completed_left_labels={len(best_left)} costs={dict(costs)}")
    return menus


def audit_through_four(n, p, omega):
    """Independent exact native audit via signed pairs. Uses no prepared menus."""
    weights = [pow(omega, j, p) for j in range(n)]
    # Single +/-1 or +/-2 is nonzero modulo this odd prime.
    units = {r for r,_ in signed_shell(weights,1,p)}
    if len(units) != 2*n:
        raise ValueError("signed roots not distinct")
    pairs = defaultdict(list)
    for r, terms in signed_shell(weights,2,p):
        pairs[r].append(terms)
    if pairs[0]:
        return 2, set(pairs[0])
    words = set()
    for j, h in enumerate(weights):
        for sign in (-1, 1):
            for pair in pairs.get(-sign*h % p, ()):
                if all(j != i for i,_ in pair):
                    words.add(tuple(sorted(pair+((j,sign),))))
    if words:
        return 3, words
    for r, first in pairs.items():
        for a in first:
            for b in pairs.get(-r % p, ()):
                if len({i for i,_ in a+b}) == 4:
                    words.add(tuple(sorted(a+b)))
    return (4 if words else None), words


def reorient(word, exponent):
    """Substitute X^exponent modulo X^n+1, returning to the input root."""
    n = len(word)
    out = [0] * n
    for i, value in enumerate(word):
        sign_block, site = divmod(i * exponent, n)
        out[site] = -value if sign_block % 2 else value
    return tuple(out)


def all_orientations(n, p, omega, left_cap, right_cap, ranks, methods):
    result = defaultdict(list)
    fallback = (p,) + (0,) * (n - 1)
    for a in range(1, 2*n, 2):
        by_method = select(n, p, pow(omega, a, p), left_cap, right_cap, ranks, methods)
        for method in methods:
            tables = {slot: (labels, words) for slot, labels, words in by_method.get(method, [])}
            for k in ([0] if method == 'none' else ranks):
                for e in range(1, right_cap+1):
                    labels, words = tables.get((k, e), ([], [fallback]))
                    mapped = [reorient(w, a) for w in words]
                    assert all(any(w) and evaluate(w, omega, p) == 0 for w in mapped)
                    result[method].append(((a, k, e), labels, mapped))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", nargs=3, type=int, default=(64,67073,1266),
                        metavar=("N","P","OMEGA"))
    parser.add_argument("--left-cap", type=int, choices=range(1,4), default=3)
    parser.add_argument("--right-cap", type=int, choices=range(1,4), default=3)
    parser.add_argument("--ranks", type=int, nargs="+", default=[1,2,3,4])
    parser.add_argument("--all-orientations", action="store_true",
                        help="mix every odd root reordering uniformly before the audit")
    parser.add_argument("--methods", nargs="+", choices=["none","diag","cvp"],
                        default=["none","diag","cvp"])
    args = parser.parse_args()
    n,p,omega = args.input
    if n < 2 or n & (n-1) or not is_odd_prime(p) or pow(omega,n,p) != p-1:
        parser.error("expected a power of two, split odd prime, and primitive 2n-th root")
    if any(k < 1 for k in args.ranks):
        parser.error("all projection ranks must be positive")
    print(f"input={(n,p,omega)} left_cap={args.left_cap} right_cap={args.right_cap} "
          f"ranks={args.ranks}")
    selector = all_orientations if args.all_orientations else select
    menus = selector(n,p,omega,args.left_cap,args.right_cap,args.ranks,args.methods)
    states = {method: prepare_word_state(source) for method,source in menus.items()}
    mu, minima = audit_through_four(n,p,omega)
    splits = Counter(sum(i % 2 for i,_ in word) for word in minima)
    print(f"independent minimum through 4: {mu}, {len(minima)} ground words, "
          f"ground right-energy counts={dict(sorted(splits.items()))}")
    if mu is not None:
        for method, source in menus.items():
            counts = []
            for slot, labels, words in source:
                hits = sum(energy(w) == mu for w in words)
                counts.append((slot, hits, len(words)))
            weights, gates = states[method]
            mass = sum((v for w,v in weights.items() if energy(w) == mu), Fraction())
            assert mass == sum(Fraction(a,b) for _,a,b in counts) / len(counts)
            if args.all_orientations:
                print(f"{method}: successful_orientations={len({slot[0] for slot,h,_ in counts if h})}/{n}")
            else:
                print(f"{method}: rank/shell/hits/labels={counts}")
            print(f"{method}: ground_mass={mass} "
                  f"distinct_physical_words={len(weights)} rotations={len(gates)}")
    

if __name__ == '__main__':
    main()
