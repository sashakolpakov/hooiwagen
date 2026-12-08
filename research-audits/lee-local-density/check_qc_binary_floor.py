"""Exact finite replay for binary quasi-cyclic completions at an affine floor.

The basis rows generate a binary QC code after simultaneous cyclic shifts.
Only a row basis reaches the verifier; the offset and target need not be QC.
Run with Python 3. No nonstandard packages are required.
"""
from collections import Counter
from fractions import Fraction


def rotate(word, n, r):
    mask = (1 << n) - 1
    out = 0
    for j in range(r):
        a = (word >> (j*n)) & mask
        a = ((a << 1) & mask) | (a >> (n-1))
        out |= a << (j*n)
    return out


def independent(words):
    pivots = {}
    kept = []
    for word in words:
        v = word
        while v:
            j = v.bit_length()-1
            if j not in pivots:
                pivots[j] = v
                kept.append(word)
                break
            v ^= pivots[j]
    return kept


def make_code(n, seeds):
    r = len(seeds[0])
    rows = []
    for seed in seeds:
        v = sum(x << (j*n) for j, x in enumerate(seed))
        for _ in range(n):
            rows.append(v)
            v = rotate(v, n, r)
    basis = independent(rows)
    # A deterministic, nonsystematic change of message basis.
    for j in range(len(basis)-1):
        basis[j] ^= basis[j+1]
    return list(reversed(basis))


def all_words(basis):
    words = [0]
    for v in basis:
        words += [x ^ v for x in words]
    return words


def binary_solution(equations):
    """Solve row-mask dot unknown = bit, returning None when inconsistent."""
    piv = {}
    for mask, bit in equations:
        while mask:
            j = mask.bit_length()-1
            if j not in piv:
                piv[j] = mask, bit
                break
            a, b = piv[j]
            mask ^= a
            bit ^= b
        else:
            if bit:
                return None
    solution = 0
    for j, (mask, bit) in sorted(piv.items()):
        if ((mask & solution).bit_count() % 2) != bit:
            solution |= 1 << j
    return solution


def dot(a, b):
    return (a & b).bit_count() % 2


def independent_halves(columns, n, r):
    parts = []
    used = set()
    periods = []
    for lane in range(r):
        track = columns[n*lane:n*(lane+1)]
        period = next(d for d in range(1,n+1)
                      if n % d == 0 and all(x==track[j%d] for j,x in enumerate(track)))
        periods.append(period)
        segment = track[:period]
        assert len(set(segment)) == period
        if segment == [0]:
            continue
        assert 0 not in segment
        split = (period+1)//2
        for half in (segment[:split], segment[split:]):
            assert len(independent(half)) == len(half)
            fresh = [g for g in half if g not in used]
            if fresh:
                parts.append(fresh)
                used.update(fresh)
    assert used == set(columns)-{0} and len(parts) <= 2*r
    return parts, periods


def separating_rows(g, parts):
    tests = set()
    for block in parts:
        if g in block:
            tests.add(binary_solution([(b,int(b==g)) for b in block]))
            continue
        row = binary_solution([(b,0) for b in block]+[(g,1)])
        if row is not None:
            tests.add(row)
            continue
        # Two distinct coordinates of the representation of g in this
        # independent block must occur. Their dual readings isolate g jointly.
        found = []
        for column in block:
            row = binary_solution([(b,int(b==column)) for b in block]+[(g,1)])
            if row is not None:
                found.append(row)
            if len(found)==2:
                break
        assert len(found)==2
        tests.update(found)
    assert None not in tests and all(dot(g,m) for m in tests)
    return sorted(tests)


def energy(v):
    # A positive diagonal plus a positive semidefinite rank-one term.
    # The varying diagonal and cross coefficient exercise a non-QC metric.
    return sum((1+j%5)*x*x for j,x in enumerate(v)) + sum(
        (1 if j%3 else -2)*x for j,x in enumerate(v))**2


def inspect(name, n, seeds, require_non_qc=True):
    r = len(seeds[0])
    N = n*r
    basis = make_code(n,seeds)
    k = len(basis)
    words = all_words(basis)
    code = set(words)
    assert len(code)==len(words) and {rotate(x,n,r) for x in code}==code
    preferred = sum(1 << j for j in range(N) if (7*j+3)%11<5)
    offset = preferred
    if require_non_qc:
        offset = next(z for z in [preferred]+[preferred^(1<<j) for j in range(N)]
                      if (rotate(z,n,r)^z) not in code)
    affine = [w ^ offset for w in words]
    non_qc = (rotate(offset,n,r)^offset) not in code
    assert not require_non_qc or non_qc

    columns = [sum(((b>>j)&1)<<i for i,b in enumerate(basis)) for j in range(N)]
    parts, periods = independent_halves(columns,n,r)
    labels = sorted(set(columns)-{0})
    assert len(independent(labels))==k
    incidence = {g:[(1-2*((offset>>j)&1)) if column==g else 0
                    for j,column in enumerate(columns)] for g in labels}
    depths = {}
    witness_terms = 0
    for g in labels:
        rows = separating_rows(g,parts)
        depth = len(rows)
        assert 1<=depth<=2*len(parts)-1<=4*r-1
        assert [c for c in [0]+labels if all(dot(c,m) for m in rows)]==[g]
        depths[g] = depth
        # Expand product_l (Id - translation_m_l). Store the literal
        # integer coefficients of f(sum m_l)-f(0), including cancellations.
        sums = Counter({0:1})
        for m in rows:
            for x,a in list(sums.items()):
                sums[x^m] -= a
        assert sum(sums.values())==0
        z = [0]*N
        for x,a in sums.items():
            if not a or not x:
                continue
            witness_terms += 1
            for j in range(N):
                diff = ((affine[x]>>j)&1)-((affine[0]>>j)&1)
                z[j] -= a*diff
        assert z == [(1<<(depth-1))*b for b in incidence[g]]
    # Independently form the complete centered covariance, entry by entry.
    def bit(word,j):
        return (word>>j)&1
    size = len(affine)
    mean2 = [2*sum(bit(w,j) for w in affine)//size for j in range(N)]
    assert all(mean2[j]*size==2*sum(bit(w,j) for w in affine) for j in range(N))
    centered = [[2*bit(w,j)-mean2[j] for j in range(N)] for w in affine]
    for i in range(N):
        for j in range(i+1):
            lhs = sum(v[i]*v[j] for v in centered)
            rhs = size*sum(v[i]*v[j] for v in incidence.values())
            assert lhs==rhs
    # Arbitrary rational center, given with denominator 5.
    center = [(7*j+3)%17-8 for j in range(N)]
    distances = [energy([5*bit(w,j)-center[j] for j in range(N)]) for w in affine]
    rhs = energy([5*m-2*t for m,t in zip(mean2,center)])
    rhs += 25*sum(energy(v) for v in incidence.values())
    assert 4*sum(distances)==size*rhs
    # Each certified integer difference combination gives a nonzero lattice
    # word. Their cheapest energy is a valid upper bound for its minimum.
    upper = min(4**(depths[g]-1)*energy(v) for g,v in incidence.items())
    floor = sum(Fraction(upper,4**depths[g]) for g in labels)
    assert Fraction(sum(distances),25*size) >= floor
    print(f"{name:16} n={n} r={r} dim={k} labels={len(labels)} "
          f"periods={','.join(map(str,periods))} zero-cols={columns.count(0)} "
          f"groups={len(parts)} depth={max(depths.values())} "
          f"terms={witness_terms} non-QC-offset={non_qc}")
    return max(depths.values())


def main():
    # Inputs are literal coefficient bitmasks; the span of their shifts is used.
    cases = [
        ("repeated/zero",8,[(0x55,0x55,0,0x11)]),
        ("unit graph",8,[(1,0b1011)]),
        ("nonunit graph",8,[(1,0b10001)]),
        ("two-message graph",4,[(1,0,0b1011),(0,1,0b111)]),
        ("three lanes",8,[(1,0b1011,0b1101)]),
    ]
    depths = [inspect(*case) for case in cases]
    assert max(depths)>=3
    print("All integer membership identities, covariance matrices and rational radii verified.")


if __name__ == "__main__":
    main()
