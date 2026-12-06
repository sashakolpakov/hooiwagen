"""Recover binary fibers using successive quotients of the original rows."""
from itertools import combinations, product
from random import Random
from sympy import Matrix, zeros
from sympy.matrices.normalforms import hermite_normal_form


def add(a, b, sign=1):
    return tuple(x+sign*y for x, y in zip(a, b))


def span(columns, dim):
    return hermite_normal_form(Matrix(columns).T) if columns else zeros(dim, 0)


def contains(basis, target):
    if not any(target):
        return True
    if not basis.cols:
        return False
    try:
        coords, free = basis.gauss_jordan_solve(Matrix(target))
    except ValueError:
        return False
    assert not free.rows
    return all(t.is_Integer for t in coords)


def schedule(columns, width=1, cap=0):
    m, dim = len(columns), len(columns[0])
    zero = (0,)*dim
    indices = tuple(range(m))
    for k in range(cap+1):
        for free in combinations(indices, k):
            active = tuple(i for i in indices if i not in free)
            plan = []
            while active:
                chosen = None
                for w in range(1, min(width, len(active))+1):
                    for block in combinations(active, w):
                        basis = span([columns[i] for i in active if i not in block], dim)
                        patterns = [((), zero)]
                        for i in block:
                            patterns = [(bits+(b,), key if b == 0 else add(key, columns[i]))
                                        for bits, key in patterns for b in (0, 1)]
                        if all(not contains(basis, add(x, y, -1))
                               for (_,x),(_,y) in combinations(patterns, 2)):
                            chosen = block, basis, patterns
                            break
                    if chosen is not None:
                        break
                if chosen is None:
                    break
                plan.append(chosen)
                active = tuple(i for i in active if i not in chosen[0])
            if not active:
                return free, plan
    return None


def read(columns, plan, target):
    free, steps = plan
    output = []
    for values in product((0,1), repeat=len(free)):
        rem = target
        bits = [0]*len(columns)
        for i, bit in zip(free, values):
            bits[i] = bit
            if bit:
                rem = add(rem, columns[i], -1)
        for block, basis, patterns in steps:
            matches = [(pattern, add(rem, delta, -1)) for pattern, delta in patterns
                       if contains(basis, add(rem, delta, -1))]
            assert len(matches) <= 1
            if not matches:
                break
            found, rem = matches[0]
            for i, bit in zip(block, found):
                bits[i] = bit
        else:
            if not any(rem):
                output.append(tuple(bits))
    return sorted(output)


def value(columns, bits):
    return tuple(sum(b*c for b, c in zip(bits, row)) for row in zip(*columns))


def run():
    types = ((1,0),(0,1),(1,1))
    pairs = ((0,1),(1,2),(0,2))
    levels = 60
    columns = [tuple((1 << j)*x for x in types[i])
               for j in range(levels) for i in pairs[j % 3]]
    plan = schedule(columns)
    assert plan is not None and not plan[0]
    rng = Random(904)
    for _ in range(3):
        word = tuple(rng.randrange(2) for _ in columns)
        assert read(columns, plan, value(columns, word)) == [word]
    assert read(columns, plan, (-1,-1)) == []
    print(f"{len(columns)} bits, {len(plan[1])} singleton steps, three recovered words and one empty target")
    print(f"Every nonzero scalar row has at least {levels//3} repeated valuation levels")

    small = [(1,0),(0,1),(1,1),(2,0),(2,2),(4,4),(4,4),(0,0)]
    plan = schedule(small, width=2, cap=4)
    assert plan is not None
    expected = {}
    for word in product((0,1), repeat=len(small)):
        expected.setdefault(value(small, word), []).append(word)
    for t, words in expected.items():
        assert read(small, plan, t) == sorted(words)
    assert read(small, plan, (1,-1)) == []
    print(f"{len(expected)} occupied small fibers and one empty; {len(plan[0])} free bits, largest fiber {max(map(len,expected.values()))}")


if __name__ == '__main__':
    run()
