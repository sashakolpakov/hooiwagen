"""Check the two input lattices and prepare a minimum from a singleton histogram.

Production uses occupied native residue and first-place bins of two physical
halves. The independent original-shell audit runs after both branches are priced.
Python standard library only.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, isqrt


def shell(n, energy):
    if n == 0:
        if energy == 0:
            yield ()
        return
    radius = isqrt(energy)
    for digit in range(-radius, radius + 1):
        for suffix in shell(n - 1, energy - digit * digit):
            yield (digit,) + suffix


def rotation(word, shift):
    n = len(word)
    return tuple((-1 if j < shift else 1) * word[(j - shift) % n]
                 for j in range(n))


def divide_cut(word):
    # (1-t)(1+t+t²+t³)=2, where t is a primitive eighth root.
    parts = [rotation(word, k * (len(word) // 4)) for k in range(4)]
    numerator = tuple(map(sum, zip(*parts)))
    if any(x % 2 for x in numerator):
        return None
    return tuple(x // 2 for x in numerator)


@cache
def basis_readings(n, modulus):
    # pi=1+t+t³. At the chosen place s=t+t³=-1 (mod 3).
    # Lift the root of c²=-2, c=1 (mod 3), and impose s=-c.
    c = next(v for v in range(1, modulus, 3) if (v*v + 2) % modulus == 0)
    m = n // 2
    vectors = [(1,) + (0,) * (m - 1)]
    for _ in range(n - 1):
        last = vectors[-1][-1]
        column = [last] + list(vectors[-1][:-1])
        column[m // 2] -= c * last
        vectors.append(tuple(v % modulus for v in column))
    return vectors


def reading(word, modulus):
    return tuple(sum(v * c for v, c in zip(word, column)) % modulus
                 for column in zip(*basis_readings(len(word), modulus)))


def signed_key(key):
    return min(key, tuple(-x for x in key))


def blind_local_source(n, p, omega, grade):
    """Price every eligible first label without an occupied label or a true word."""
    blocks = n // 4
    zero = (0, 0)
    nonzero = [z for z in product(range(3), repeat=2) if z != zero]
    output = []
    for branch in (0, 1):
        cells = defaultdict(list)
        for e in range(grade + 1):
            for row in shell(4, e):
                reduced = divide_cut(row) if branch else row
                if reduced is not None:
                    cells[reading(reduced, 3), e].append(row)
        for e in range(grade + 1):
            assert len({len(cells[key,e]) for key in nonzero}) == 1

        def count_and_price(h):
            series = [1] + [0] * grade
            for j in range(blocks):
                key = nonzero[0] if j < h else zero
                series = [sum(series[k] * len(cells[key,e-k]) for k in range(e+1))
                          for e in range(grade + 1)]
            if h == 1 and grade**2 < p:
                # Every affine-zero quartet has only 0 within the budget
                # left by an active quartet. A one-quartet native word would
                # have p dividing a nonzero quartic norm of size <=grade².
                occupied = min(e for e in range(grade+1) if cells[nonzero[0],e])
                if all(not cells[zero,e] for e in range(1,grade-occupied+1)):
                    return 0
            return series[grade]

        # A global minimum is primitive at pi. Support, all nonzero labels and
        # all weight prices are chosen without checking any native endpoint.
        weights = {h:count_and_price(h) for h in range(1, min(blocks, grade//(1+branch))+1)}
        weights = {h:price for h,price in weights.items() if price}
        label_count = sum(comb(blocks,h)*8**h for h in weights)
        calls = 0
        emitted = set()
        nodes = 0
        for h, expected_price in weights.items():
            for support in combinations(range(blocks),h):
                for values in product(nonzero,repeat=h):
                    labels = [zero] * blocks
                    for j,key in zip(support,values):
                        labels[j] = key
                    records = []
                    before = calls
                    physical = [0]*n

                    def complete(j, remaining):
                        nonlocal calls, nodes
                        nodes += 1
                        if j == blocks:
                            if remaining == 0:
                                calls += 1
                                if sum(v*pow(omega,k,p) for k,v in enumerate(physical)) % p == 0:
                                    records.append(tuple(physical))
                            return
                        for cost in range(remaining+1):
                            for digits in cells[labels[j],cost]:
                                physical[j::blocks] = digits
                                complete(j+1, remaining-cost)

                    complete(0,grade)
                    assert calls - before == expected_price
                    if len(records)==1:
                        emitted.update(records)
        mass = Fraction(len(emitted),label_count) if label_count else Fraction(0)
        output.append((weights, label_count, nodes, calls, emitted, mass))
    return output


def check_general_inequality(n, p, omega, mu, extra):
    # Padding is only for this independent all-energy identity test. The
    # 2-step branch gives a deterministic upper bound 2mu for mu(delta L).
    records = defaultdict(list)
    cut_minimum = 2 * mu
    for energy in range(1, max(mu+extra,2*mu)+1):
        # Small independent meet of native half lists prices all records in
        # the control cap, allowing the strict branch minimum to be measured.
        for left_cost in range(energy+1):
            right = defaultdict(list)
            for v in shell(n//2,energy-left_cost):
                syndrome = sum(a*pow(omega,2*j+1,p) for j,a in enumerate(v)) % p
                right[syndrome].append(v)
            for u in shell(n//2,left_cost):
                target = -sum(a*pow(omega,2*j,p) for j,a in enumerate(u)) % p
                for v in right[target]:
                    word = tuple(item for pair in zip(u,v) for item in pair)
                    if divide_cut(word) is not None:
                        cut_minimum = min(cut_minimum,energy)
                    if energy <= mu+extra:
                        records[reading(word,3)].append((energy,word))
    count = pairs_above_first = 0
    sums = []
    for same in records.values():
        for (qx,x),(qy,y) in combinations(same,2):
            diff = tuple(b-a for a,b in zip(x,y))
            qz3 = sum(v*v for v in diff)
            qv3 = sum((a+2*b)**2 for a,b in zip(x,y))
            assert 6*(qx+qy) == 2*qz3+3*qx+qv3
            assert qx+qy >= mu + cut_minimum
            sums.append(qx+qy)
            count += 1
            pairs_above_first += int(max(qx,qy)>mu)
    print('all-energy audit', 'cut minimum',cut_minimum,'pair cap',mu+extra,
          'pairs',count,'off first shell',pairs_above_first,'smallest pair sum',min(sums, default=None))


def blind_band_masks():
    """Exact distribution at a preset cap above three times the optimum."""
    n, p, omega, bound = 4, 17, 2, 17
    rows = list(product(range(3), repeat=n//2))
    max_band = bound.bit_length()-1
    number_of_depths = 2*max_band+2
    widths = range(n//2 + 2)
    bins = defaultdict(lambda: defaultdict(list))
    original_count = native_count = 0
    original_points = []
    for e in range(1, bound + 1):
        for word in shell(n,e):
            original_count += 1
            if sum(a*pow(omega,k,p) for k,a in enumerate(word)) % p:
                continue
            native_count += 1
            original_points.append(word)
            intrinsic = word
            band = (bound+1-e).bit_length()-1
            for j in range(number_of_depths):
                if intrinsic is None:
                    break
                bins[j,band][reading(intrinsic,3)].append(word)
                intrinsic = divide_cut(intrinsic)

    # Compute every named bucket with count and physical first moments.
    total = Fraction(0)
    named_queries = singleton_buckets = 0
    word_masses = Counter()
    for j in range(number_of_depths):
        for band in range(max_band+1):
            h = bins[j,band]
            for b in widths:
                table_size = 3**b
                named_queries += len(rows)**b * table_size
                if not h:
                    continue    # every affine bucket at this depth/band is empty
                per_matrix = Fraction(1, number_of_depths*(max_band+1)*len(widths)
                                          * len(rows)**b * table_size)
                for matrix in product(rows, repeat=b):
                    physical = defaultdict(lambda: [0, [0]*n])
                    for key, words in h.items():
                        rhs = tuple(sum(a*v for a,v in zip(row,key))%3 for row in matrix)
                        record = physical[rhs]
                        record[0] += len(words)
                        for k in range(n):
                            record[1][k] += sum(x[k] for x in words)
                    for count, moments in physical.values():
                        if count == 1:
                            word = tuple(moments)
                            assert sum(v*v for v in word) in range(1,bound+1)
                            assert sum(v*pow(omega,k,p) for k,v in enumerate(word))%p == 0
                            total += per_matrix
                            word_masses[word] += per_matrix
                            singleton_buckets += 1
    # Inspect the last occupied lattice and deepest band only after measuring
    # the complete unconditioned distribution on the declared source.
    j = max(depth for (depth,band),h in bins.items() if h)
    band = max(band for (depth,band),h in bins.items() if depth == j and h)
    assert all(len(words)==1 for words in bins[j,band].values())
    lower = Fraction(3,16*number_of_depths*(max_band+1)*len(widths))
    assert total >= lower and sum(word_masses.values()) == total
    print('blind all-cap masks', (n,p,omega,bound), 'reference records',original_count,
          'native words',native_count,'named buckets',named_queries,
          'singleton buckets',singleton_buckets,'unconditional output mass',total,
          'guaranteed bound',lower,'separated depth/band',(j,band))

    # Test the affine closure on the input class p e_0 + 2L. The displayed
    # origin has energy 289, above the cap. Only the reference enumerator
    # supplies physical membership checks in this small closure audit.
    origin = (p, 0, 0, 0)
    centers = {(0,0): origin}
    for j in range(number_of_depths-1):
        for k in range(j+1):
            word = centers[j,k]
            t, t2 = rotation(word,1), rotation(word,2)
            children = (tuple(-a-b for a,b in zip(t,t2)),
                        tuple(a-b for a,b in zip(word,t)))
            for step,center in enumerate(children):
                slot = j+1, k+step
                assert slot not in centers or centers[slot] == center
                centers[slot] = center

    def local_quotient(word, center, depth):
        diff = tuple(a-b for a,b in zip(word,center))
        for _ in range(depth):
            diff = divide_cut(diff)
            if diff is None:
                return None
        if any(a%2 for a in diff):
            return None
        result = tuple(a//2 for a in diff)
        assert sum(a*pow(omega,k,p) for k,a in enumerate(result))%p == 0
        return reading(result,3)

    candidates = list(centers.items()) + [((depth,-1),(0,)*n) for depth in range(number_of_depths)]
    occupied = {}
    for (depth,channel),center in candidates:
        h = defaultdict(list)
        for word in original_points:
            key = local_quotient(word,center,depth)
            if key is not None:
                h[key].append(word)
        if h:
            occupied[depth,channel] = h
    assert (0,0) in occupied
    last = max(depth for depth,channel in occupied)
    if (last,-1) in occupied:
        h = occupied[last,-1]
        def band_of(word):
            return (bound+1-sum(a*a for a in word)).bit_length()-1
        furthest = max(band_of(word) for words in h.values() for word in words)
        assert all(sum(band_of(word) == furthest for word in words)<=1 for words in h.values())
    else:
        assert all(len(words)==1 for (depth,channel),h in occupied.items() if depth==last
                   for words in h.values())
    last_sizes = {channel:sum(map(len,h.values())) for (depth,channel),h in occupied.items()
                  if depth == last}
    print('affine closure test', 'named charts',len(candidates),'physical membership checks',
          len(candidates)*native_count,'occupied first chart',
          sum(map(len,occupied[0,0].values())),'last depth and chart sizes', last,last_sizes)


def replay(n, p, omega):
    assert n >= 8 and pow(omega, n, p) == p - 1
    branches = (0, 1)
    work = Counter()

    def half_into_full(word, side):
        result = [0] * n
        result[side::2] = word
        return tuple(result)

    @cache
    def half_table(side, e, branch):
        # Group by native syndrome first, then by the first ternary place in
        # the intrinsic coordinates of the chosen sublattice.
        table = defaultdict(dict)
        for lane in shell(n//2, e):
            work['half records across priced tables'] += 1
            reduced = divide_cut(lane) if branch else lane
            if reduced is None:
                continue
            original = half_into_full(lane, side)
            intrinsic = half_into_full(reduced, side)
            key = reading(intrinsic, 3)
            syndrome = sum(c * pow(omega, j, p) for j, c in enumerate(original)) % p
            bin_ = table[syndrome].setdefault(key, [0, [0] * n])
            bin_[0] += 1
            for j, c in enumerate(original):
                bin_[1][j] += c
        work['occupied half bins'] += sum(map(len, table.values()))
        return table

    def price(e, branch):
        histogram = {}
        for left_e in range(e + 1):
            left = half_table(0, left_e, branch)
            right = half_table(1, e - left_e, branch)
            for syndrome, left_bins in left.items():
                work['opposite syndrome lookups'] += 1
                right_bins = right.get((-syndrome) % p, {})
                for u, (left_count, left_sum) in left_bins.items():
                    for v, (right_count, right_sum) in right_bins.items():
                        work['compatible half-bin products'] += 1
                        key = tuple((i+j) % 3 for i, j in zip(u, v))
                        bin_ = histogram.setdefault(key, [0, [0] * n])
                        bin_[0] += left_count * right_count
                        for j in range(n):
                            bin_[1][j] += right_count * left_sum[j] + left_count * right_sum[j]
        return histogram

    history = []
    local_work = Counter()
    for e in range(1, p*p + 1):   # p e_0 is an input incumbent
        bins = [price(e, branch) for branch in branches]
        local = blind_local_source(n, p, omega, e)
        for _, labels, nodes, calls, _, _ in local:
            local_work.update(labels=labels, nodes=nodes, native_checks=calls)
        history.append([sum(record[0] for record in h.values()) for h in bins])
        # Both independently constructed sources find the same first occupied
        # grade. Prior grades have no physical output from either branch.
        assert bool(any(bins)) == any(result[4] for result in local)
        if any(bins):
            break

    # For each occupied branch use its sorted first residues, with exact
    # rank/unrank. On a singleton the physical coordinate sums give the word.
    emitted = []
    branch_masses = []
    for branch, histogram in zip(branches, bins):
        indices = sorted(histogram)
        inverse = {key: i for i, key in enumerate(indices)}
        words = {}
        for i, key in enumerate(indices):
            assert inverse[key] == i
            count, sums = histogram[key]
            if count == 1:
                point = tuple(sums)
                reduced = divide_cut(point) if branch else point
                assert reduced is not None and reading(reduced, 3) == key
                assert sum(x*x for x in point) == e
                assert sum(x * pow(omega, j, p) for j, x in enumerate(point)) % p == 0
                words[key] = point
        branch_masses.append(Fraction(len(words), len(indices)) if indices else Fraction(0))
        emitted.append(words)

    # Independent complete physical check after the input-based preparation.
    audit_size = 0
    original = []
    for lower in range(1, e + 1):
        for point in shell(n, lower):
            audit_size += 1
            if sum(x * pow(omega, j, p) for j, x in enumerate(point)) % p == 0:
                assert lower == e
                original.append(point)
    classes = defaultdict(list)
    for point in original:
        classes[reading(point, 3)].append(point)

    def actual(branch):
        hist = defaultdict(list)
        for point in original:
            intrinsic = point
            for _ in range(branch):
                intrinsic = divide_cut(intrinsic)
                if intrinsic is None:
                    break
            if intrinsic is not None:
                hist[reading(intrinsic, 3)].append(point)
        return hist

    for branch, h in zip(branches, bins):
        truth = actual(branch)
        assert truth.keys() == h.keys()
        for key, points in truth.items():
            assert len(points) == h[key][0] and list(map(sum, zip(*points))) == h[key][1]
            if len(points) == 1:
                assert emitted[branch][key] == points[0]
        assert local[branch][4] == set(emitted[branch].values())
    assert not actual(2)
    triples = [points for points in classes.values() if len(points) == 3]
    assert all(len(points) in (1, 3) for points in classes.values())
    assert bool(triples) == bool(actual(1))
    binary = {tuple(x % 2 for x in point): signed_key(point) for point in original}
    assert len(binary) * 2 == len(original)
    for point in original:
        pi_image = tuple(sum(t) % 2 for t in zip(point, rotation(point,n//4),
                                                 rotation(point,3*n//4)))
        assert (pi_image in binary) == (len(classes[reading(point,3)]) == 3)

    planes = set()
    for first, others in classes.items():
        if len(others) != 3:
            continue
        diff = tuple(y - x for x, y in zip(others[0], others[1]))
        shifted = rotation(diff, n//4), rotation(diff, 3*n//4)
        numerator = [d-u-v for d, u, v in zip(diff, *shifted)]
        assert all(c % 3 == 0 for c in numerator)
        second = reading(tuple(c//3 for c in numerator), 3)
        plane = frozenset(tuple((a*x + b*y) % 3 for x,y in zip(first, second))
                          for a,b in product(range(3), repeat=2) if a or b)
        assert len(plane) == 8 and all(len(classes[c]) == 3 for c in plane)
        projective = set()
        for key in plane:
            for point in classes[key]:
                r = reading(point, 9)
                projective.add(min(tuple(v*x % 9 for x in r) for v in (1,2,4,5,7,8)))
        assert len(projective) == 12
        planes.add(plane)
    assert sum(map(len,planes)) == len(triples)
    print(f'n={n} p={p} omega={omega} grade={e} counts={history}')
    print('first-place multiplicities',
          [dict(sorted(Counter(r[0] for r in h.values()).items())) for h in bins],
          'distinct D4 blocks', len(planes))
    print('uniform-branch singleton output mass', sum(branch_masses)/len(branches),
          'per branch', [str(v) for v in branch_masses])
    print('production', dict(sorted(work.items())), 'independent original records', audit_size)
    for branch, (weights, labels, nodes, calls, words, mass) in enumerate(local):
        print('blind local first symbols', branch, 'weight:exact lifts', weights,
              'labels', labels, 'nodes', nodes, 'native checks', calls,
              'singleton outputs',len(words),'mass',mass)
    print('uniform-branch local prior mass', sum(result[-1] for result in local)/2,
          'all-grade work',dict(local_work))
    check_general_inequality(n,p,omega,e,2 if n == 16 else 4)


if __name__ == '__main__':
    replay(16, 577, 400)
    replay(8, 881, 767)
    blind_band_masks()
