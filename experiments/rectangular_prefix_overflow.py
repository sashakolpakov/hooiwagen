"""First overflow of an orbit-reading flag, followed by an exact signed overlap join."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import lcm

from flint import fmpq_mat, fmpz_mat

from folded_anchor_windows import energy, evaluate, integer_rows, native_basis
from native_failed_response import ball
from native_full_lane_join import kernel_incumbent, matmul, orbit_carrier, transpose
from translated_prefix_shell import Edge, Projection, Record, interval


def rectangular_frame(n, p, omega):
    weights = [pow(omega, i, p) for i in range(n)]
    cap = energy(kernel_incumbent(p, weights))
    carrier = fmpz_mat(orbit_carrier(p, weights))
    basis = fmpz_mat(native_basis(n, p, omega))
    values = basis * carrier.transpose()
    assert all(int(v) % p == 0 for v in values.entries())
    values = fmpz_mat([[int(v) // p for v in row] for row in values.tolist()])
    image, change = values.hnf(transform=True)
    return cap, integer_rows(change*basis), integer_rows(image)


def first_window(basis, image, cap, limit):
    n = len(basis)
    gram = matmul(basis, transpose(basis))
    layers = [{(): Record((), (0,) * n, Fraction(0), 1)}]
    stats = Counter()
    widths = []
    previous = Projection(gram, 0)
    for m in range(1, n+1):
        cur = Projection(gram, m)
        candidates = []
        for parent in layers[-1].values():
            center = -parent.projected[0]
            lo, hi = interval(center, (cap-parent.ell)/previous.diagonal)
            for digit in range(lo, hi+1):
                pref = parent.prefix + (digit,)
                ell = parent.ell + previous.diagonal*(digit-center)**2
                candidates.append(Record(pref, cur.projection(pref), ell, parent.size))
        retained = {}
        for x in sorted(candidates, key=lambda item: (item.ell, item.prefix)):
            verdict = None
            for z in retained.values():
                if any(x.prefix) != any(z.prefix):
                    continue
                for shift in cur.proposals(x, z, False):
                    stats['comparisons'] += 1
                    verdict = cur.outcome(x, z, cap, shift)
                    if verdict:
                        break
                if verdict:
                    break
            if verdict in ('empty','dominated'):
                stats[verdict] += 1
                continue
            if verdict == 'merged':
                stats['ties'] += 1
            else:
                z = Record(x.prefix, x.projected, x.ell)
                retained[z.prefix] = z
                shift = (0,)*n
            z.edges.append(Edge(x.prefix, shift, z.size, x.size))
            z.size += x.size
            stats['edges'] += 1
        layers.append(retained)
        widths.append(len(retained))
        if len(retained) > limit:
            break
        previous = cur
    else:
        raise ValueError('the requested cap never overflowed')

    def undo(i, state, raw):
        if not i:
            yield raw
            return
        for edge in state.edges:
            old = tuple(x-y for x,y in zip(raw, edge.shift))
            assert old[:i] == edge.source
            yield from undo(i-1, layers[i-1][edge.source[:-1]], old)

    def literal(z):
        # image is upper triangular, so later unknown coefficients contribute zero.
        return tuple(sum(z[i]*image[i][j] for i in range(m)) for j in range(m))

    histories = []
    for pref,z in layers[-1].items():
        if z.size > (1+stats['edges'])**4:
            stats['history cap drops'] += 1
            continue
        for raw in undo(m,z,pref+(0,)*(n-m)):
            histories.append(literal(raw))
    stats['histories'] = len(histories)
    windows = set(histories)
    windows |= {tuple(-x for x in v) for v in windows}
    return widths, stats, sorted(windows)


def overlap(windows, n, image):
    m = len(windows[0])
    transitions = defaultdict(list)
    for window in windows:
        transitions[window[:-1]].append((window[0], window[1:]))
    states = sorted(set(transitions) | {w[1:] for w in windows})
    inverse = fmpq_mat(image).inv()
    modulus = lcm(*(int(v.denominator) for v in inverse.entries()))
    # The syndrome rows are exact membership modulo this denominator.
    numerators = [[int(v*modulus) for v in row] for row in inverse.tolist()]
    increments = [tuple(v % modulus for v in row) for row in numerators]
    zero = (0,)*n
    fills = Counter()
    generators = set()
    for origin in states:
        terminal = tuple(-x for x in origin)
        @cache
        def counts(i, state):
            if i == n:
                return {zero:1} if state == terminal else {}
            total = Counter()
            for digit, nxt in transitions[state]:
                inc = increments[i]
                for key, value in counts(i+1, nxt).items():
                    total[tuple((a+digit*b) % modulus for a,b in zip(key,inc))] += value
            fills['peak suffix residues'] = max(fills['peak suffix residues'], len(total))
            return total
        row = counts(0, origin)
        fills['signed walks'] += sum(row.values())
        fills['physical walks'] += row.get(zero,0)
        fills['suffix count calls'] += counts.cache_info().currsize
        # Actual witnesses on each reachable and coaccessible node. Padding with
        # a common suffix makes each discrepancy a difference of complete arrays.
        references = {origin: ()} if row else {}
        for i in range(n):
            following = {}
            for src, pref in references.items():
                for digit, dst in transitions[src]:
                    if not counts(i+1, dst):
                        continue
                    candidate = pref + (digit,)
                    old = following.setdefault(dst, candidate)
                    if old != candidate:
                        generators.add(tuple(x-y for x,y in zip(candidate,old))+(0,)*(n-i-1))
            references = following
        generators.update(references.values())
        yield origin, transitions, increments, modulus, counts, fills, generators


def all_energy(windows, n, image, basis):
    inverse = fmpq_mat(image).inv()
    output = inverse * fmpq_mat(basis)
    spectrum = Counter()
    best = None
    winners = set()
    physical_readings = list(zip(*[[Fraction(str(v)) for v in row] for row in output.inv().tolist()]))
    den = lcm(*(int(v.denominator) for v in output.entries()))
    columns = list(zip(*[[int(v*den) for v in row] for row in output.tolist()]))
    for origin, transitions, increments, modulus, counts, totals, generators in overlap(windows,n,image):
        m = len(windows[0])
        def options(i, state, required):
            for digit,nxt in transitions[state]:
                rem = tuple((a-digit*b) % modulus for a,b in zip(required,increments[i]))
                size = counts(i+1,nxt).get(rem,0)
                if size:
                    yield digit,nxt,rem,size

        def unrank(index):
            state, required, out = origin, (0,)*n, []
            for i in range(n):
                for digit,nxt,rem,size in options(i,state,required):
                    if index < size:
                        out.append(digit)
                        state, required = nxt, rem
                        break
                    index -= size
                else:
                    raise ValueError('rank outside attainable physical population')
            assert index == 0
            return tuple(out)

        def rank(digits):
            extended = digits + tuple(-v for v in digits[:m])
            state, required, answer = origin, (0,)*n, 0
            for i in range(n):
                for digit,nxt,rem,size in options(i,state,required):
                    if digit == extended[i] and nxt == extended[i+1:i+m]:
                        state, required = nxt, rem
                        break
                    answer += size
                else:
                    raise ValueError('array lacks a physical accepting walk')
            return answer

        for index in range(counts(0,origin).get((0,)*n,0)):
            digits = unrank(index)
            assert rank(digits) == index
            if not any(digits):
                continue
            x = [sum(d*v for d,v in zip(digits, col)) for col in columns]
            assert all(v % den == 0 for v in x)
            w = tuple(v // den for v in x)
            assert tuple(sum(a*b for a,b in zip(w,col)) for col in physical_readings) == digits
            val = energy(w)
            spectrum[val] += 1
            if best is None or val < best:
                best, winners = val, set()
            if val == best:
                winners.add(w)
    assert sum(spectrum.values())+1 == totals['physical walks']
    # The image of H modulo E has size [H+E:E].
    rows = list(generators)
    hnf = fmpz_mat(rows).hnf()
    pure = [list(v) for v in hnf.tolist() if any(v)]
    combined = fmpz_mat(image + pure).hnf()
    together = fmpz_mat([v for v in combined.tolist() if any(v)])
    totals['walk lattice rank'] = len(pure)
    totals['distinct HNF generators tested'] = len(rows)
    totals['residual index'] = int(abs(fmpz_mat(image).det()) // abs(together.det()))
    assert totals['peak suffix residues'] <= totals['residual index']
    if len(pure) == n:
        totals['preserving index'] = int(abs(fmpz_mat(pure).det()) // abs(together.det()))
    return totals, best, winners


def run(n, p, omega, limit):
    cap, basis, image = rectangular_frame(n,p,omega)
    widths, stats, windows = first_window(basis,image,cap,limit)
    totals, best, winners = all_energy(windows,n,image,basis)
    print(f'n={n} p={p} omega={omega} incumbent={cap} frontier cap={limit} widths={widths}')
    print('prefix costs', dict(stats), 'signed windows', len(windows), 'image index', abs(fmpz_mat(image).det()))
    print('overlap',dict(totals),'minimum',best,'words',len(winners))
    assert all(evaluate(x,omega,p)==0 for x in winners)
    identity = [[int(i==j) for i in range(n)] for j in range(n)]
    raw,nodes = ball(identity, [0]*n, best)
    oracle = {x for x in raw if any(x) and evaluate(x,omega,p)==0}
    assert winners == oracle
    print('independent check',nodes,'nodes',len(raw),'ambient words')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--degree',type=int,choices=(8,16),default=8)
    parser.add_argument('--limit',type=int,help='default 15 in degree 8 and 50 in degree 16')
    args=parser.parse_args()
    fixture = (8,3217,279) if args.degree == 8 else (16,1153,194)
    run(*fixture, args.limit if args.limit is not None else (15 if args.degree == 8 else 50))
