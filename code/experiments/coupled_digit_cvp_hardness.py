"""Replay fixed-multiplier, target-only exact cover in homogeneous digit graphs.

Standard Python. The full six-element universe uses a shorter, exhaustively
verified Sidon ruler. A smaller six-triple fixture uses the paper's formula.
"""
from dataclasses import dataclass
from functools import cache
from itertools import combinations, product
from math import gcd


def greedy_ruler(v):
    marks, differences = [0], set()
    while len(marks) < v:
        x = marks[-1]+1
        while any(x-a in differences for a in marks):
            x += 1
        differences.update(x-a for a in marks)
        marks.append(x)
    return marks


def subset_sums(weights):
    sums = [0]
    for weight in weights:
        sums += [entry+weight for entry in sums]
    return sums


@dataclass
class Graph:
    base: int
    n: int
    q: int
    A: int
    weights: list
    row_tops: list
    width: int
    cutoff: int


def make_graph(d, triples, marks, base, kind):
    v, F = len(triples), marks[-1]
    assert len({a-b for a in marks for b in marks if a != b}) == v*(v-1)
    rows = [3*F+2+(2*F+1)*i for i in range(d)]
    width = 1
    while base**width <= v:
        width += 1
    tops = [rho*width for rho in rows]
    high = (rows[-1]+F+2)*width
    n = 1 << (max(64,32*high)-1).bit_length()
    cutoff = 7*n//8
    P = base**width
    weights = [P**a for a in marks]
    A = 1+sum(P**(rows[i]-marks[j]) for j,t in enumerate(triples) for i in t)
    if kind == 'power':
        assert base == 2 and A%2 == 1
        q = 1 << n
    else:
        divisor = 2 if base == 3 else 1
        q = (base**n+1)//divisor
        for e in range(n//2,3*n//4):
            candidate = A+base**e
            # For e=n/2+t and c=A+base^e, base^(2t)*(base^n+1)
            # is A²+base^(2t) modulo c. Here c is coprime to base.
            # The ternary quotient discards the unique factor of two.
            common = gcd(candidate,A*A+base**(2*e-n))
            if divisor == 2:
                common //= common & -common
            if common == 1:
                A = candidate
                break
        else:
            raise AssertionError('no unit found')
    assert n&(n-1)==0
    # Every baseline input and output has a unique nonnegative representative.
    assert A*sum(weights)<base**cutoff<q
    return Graph(base,n,q,A,weights,tops,width,cutoff)


def covers(d, triples):
    """Exact covers by plain set unions, independent of both integer encodings."""
    good = set()
    for selected in combinations(range(len(triples)),d//3):
        union = set().union(*(triples[j] for j in selected))
        if len(union)==d:
            good.add(sum(1 << j for j in selected))
    return good


def binary_full(graph):
    """Visit all actual products via meet-in-the-middle integer additions."""
    weights, A = graph.weights, graph.A
    mask = sum(((1 << graph.width)-1) << p for p in graph.row_tops)
    ones = sum(1 << p for p in graph.row_tops)
    cut = len(weights)//2
    lo = subset_sums([A*w for w in weights[:cut]])
    hi = subset_sums([A*w for w in weights[cut:]])
    good = set()
    for i,top in enumerate(hi):
        good.update((i << cut)+j for j,bot in enumerate(lo)
                    if (top+bot)&mask == ones)
    return good


@cache
def power3(k):
    return 3**k


def ternary_bits(value, n):
    """Return all nonzero digit positions; reject a digit 2. n is dyadic."""
    if value == 0:
        return set()
    if n <= 32:
        bits = set()
        for i in range(n):
            value, digit = divmod(value,3)
            if digit == 2:
                return None
            if digit:
                bits.add(i)
        assert value == 0
        return bits
    h = n//2
    high,low = divmod(value,power3(h))
    left = ternary_bits(low,h)
    if left is None:
        return None
    right = ternary_bits(high,h)
    if right is None:
        return None
    return left | {h+i for i in right}


def baseline_solution(graph, selected, allowed, relaxed=False):
    """At the baseline, test the unique possible first-stream integer A*Y mod q.

    Both targets use 1/2 at free digits. X is pinned to 1 at row starts and
    to 0 in their following width-1 digits. Above the cutoff X is fixed to 0.
    Y is free at allowed triple marks only. The graph syndrome is always 0.
    """
    if selected & ~allowed:
        return False
    Y = sum(w for j,w in enumerate(graph.weights) if selected & (1 << j))
    X = graph.A*Y%graph.q
    pinned = set(graph.row_tops)
    zeros = set() if relaxed else {i+k for i in pinned for k in range(1,graph.width)}
    if graph.base == 2:
        ok = X.bit_length() <= graph.cutoff
        ok &= all((X >> i)&1 for i in pinned)
        ok &= all(not ((X >> i)&1) for i in zeros)
        xdigits = X.bit_count()
    else:
        bits = ternary_bits(X,graph.n)
        if bits is None:
            return False
        ok = pinned<=bits and bits.isdisjoint(zeros)
        ok &= not bits or max(bits)<graph.cutoff
        xdigits = len(bits)
    if ok:
        assert (X-graph.A*Y)%graph.q == 0
        # Four times the Euclidean energy, via ||2w-t2||² with t2=2t.
        free_x = graph.cutoff-len(pinned)-len(zeros)
        free_y = allowed.bit_count()
        norm2 = xdigits+selected.bit_count()
        dot = norm2+len(pinned)
        target2 = free_x+free_y+4*len(pinned)
        assert 4*norm2-4*dot+target2 == free_x+free_y
    return ok


def target_suite(graph, d, triples, active):
    """Exhaust both the input selections AND each allowed mask on active triples."""
    masks = subset_sums([1 << j for j in active])
    all_active = masks[-1]
    expected = covers(d,triples)
    feasible = {s for s in masks if baseline_solution(graph,s,all_active)}
    assert feasible == {s for s in expected if s & ~all_active == 0}
    yes = 0
    for allowed in masks:
        actual = {s for s in feasible if s & ~allowed == 0}
        want = {s for s in expected if s & ~allowed == 0}
        assert actual == want
        yes += bool(actual)
    assert 0 < yes < len(masks)
    return len(masks),yes


def micro_ball():
    """Original 16 physical coordinates; exhaust an actual translated ball.

    Compact d=3, one triple, binary row starts 2,3,4, A=1+4+8+16.
    The blanket paper padding is unnecessary since all products are <256.
    """
    n, q, A = 8, 256, 29
    for allowed in (False,True):
        double_target = [1,1,2,2,2,1,1,0]+[int(allowed)]+[0]*7
        baseline4 = double_target.count(1)
        menus = [range(t//2,(t+1)//2+1) for t in double_target]
        best = None
        ties = 0
        # A half-grid coordinate costs an extra >=2 outside its minima.
        # At most one pinned integer coordinate can move by +/-1 at extra 1.
        for point in product(*menus):
            near = [point]
            for i,t in enumerate(double_target):
                if t%2 == 0:
                    for step in (-1,1):
                        near.append(point[:i]+(point[i]+step,)+point[i+1:])
            for w in near:
                X = sum(c << i for i,c in enumerate(w[:n]))
                Y = sum(c << i for i,c in enumerate(w[n:]))
                if (X-A*Y)%q:
                    continue
                energy4 = sum((2*c-t)**2 for c,t in zip(w,double_target))
                if best is None or energy4<best:
                    best,ties = energy4,0
                if energy4==best:
                    ties += 1
        assert best==baseline4+(0 if allowed else 4) and ties>0
        print(f'micro physical CVP, allowed={int(allowed)}: '
              f'4B={baseline4}, 4dist²={best}, ties={ties}')


def main():
    d = 6
    triples = list(combinations(range(d),3))
    expected = covers(d,triples)
    marks = greedy_ruler(len(triples))
    binary = make_graph(d,triples,marks,2,'power')
    actual = binary_full(binary)
    assert len(expected)==10 and actual==expected
    # Each complementary pair can be present in four ways, three of which
    # do not supply the pair. This also checks the distribution over targets.
    assert all(sum(bool(s & (1 << j)) for s in actual)==1 for j in range(20))
    targets = 1 << len(triples)
    no = 3**len(actual)
    print(f'full binary q=2^n: d=6, v=20, n={binary.n}, {targets} products, '
          f'{len(actual)} covers; {targets-no} yes / {no} no target masks')
    # Omitting the high pinned bits accepts three covers taken together.
    merged = sum(sorted(expected)[:3])
    assert merged not in actual and baseline_solution(binary,merged,merged,True)
    assert not baseline_solution(binary,merged,merged)

    # Three complementary pairs give six triples with overlapping choices.
    active = [j for j in range(20) if merged & (1 << j)]
    small = [triples[j] for j in active]
    v = len(small)
    formula = [j+(2*v+1)*j*j for j in range(v)]
    for base,kind in ((2,'power'),(2,'fermat'),(3,'half')):
        graph = make_graph(d,small,formula,base,kind)
        count,yes = target_suite(graph,d,small,range(v))
        print(f'formula fixture, base {base} {kind}: v={v}, n={graph.n}, '
              f'{count} products / {count} masks, {yes} yes / {count-yes} no')
    # Full universal ternary graph. Four disjoint exact-cover pairs give
    # row counts 4=11 in base 3 and pass if only the low row digits are pinned.
    ternary = make_graph(d,triples,marks,3,'half')
    four = sum(sorted(expected)[:4])
    check = min(expected)
    assert baseline_solution(ternary,check,check)
    assert not baseline_solution(ternary,four,four)
    assert baseline_solution(ternary,four,four,relaxed=True)
    print(f'full ternary template: v=20, n={ternary.n}, cover accepted; '
          'relaxing row pins admits a four-cover union')
    micro_ball()


if __name__ == '__main__':
    main()
