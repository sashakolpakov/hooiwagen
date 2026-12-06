"""Balanced-cut implication search and a strict mixed-prime linear check."""

from functools import lru_cache
from itertools import combinations, product
from random import Random

from flint import fmpz_mat, nmod_mat


def rank(rows, p):
    if not rows or not rows[0]:
        return 0
    return (nmod_mat(rows, p) if p else fmpz_mat(rows)).rank()


def cross(matrix, rows, cols):
    return [[matrix[i][j] for j in cols] for i in rows]


def balanced(size, n):
    return n <= 3*size <= 2*n


def closed_balanced_set(n, implications, force_left, force_right):
    reach = [1 << i for i in range(n)]
    for i, j in implications:
        reach[i] |= 1 << j
    for j in range(n):
        for i in range(n):
            if reach[i] >> j & 1:
                reach[i] |= reach[j]
    blocks = []
    remaining = (1 << n) - 1
    while remaining:
        first = (remaining & -remaining).bit_length() - 1
        block = sum(1 << j for j in range(n)
                    if reach[first] >> j & 1 and reach[j] >> first & 1)
        blocks.append(block)
        remaining ^= block
    large = [b for b in blocks if 3*b.bit_count() > n]

    def closure(mask):
        out = mask
        for i in range(n):
            if mask >> i & 1:
                out |= reach[i]
        return out

    for choices in range(1 << len(large)):
        left, right = force_left, force_right
        for i, b in enumerate(large):
            if choices >> i & 1:
                left |= b
            else:
                right |= b
        left = closure(left)
        if left & right or 3*left.bit_count() > 2*n:
            continue
        while 3*left.bit_count() < n:
            following = next((left | b for b in blocks if b & ~left and not b & right
                              and closure(left | b) == left | b), None)
            if following is None:
                break
            left = following
        if balanced(left.bit_count(), n):
            return left
    return None


def separator(matrix, p, width):
    n = len(matrix)
    for k in range(width+1):
        for rows in combinations(range(n), k):
            for cols in combinations((i for i in range(n) if i not in rows), k):
                if rank(cross(matrix, rows, cols), p) != k:
                    continue
                implications = [(i, j) for i in range(n) for j in range(n)
                                if rank(cross(matrix, (*rows, i), (*cols, j)), p) > k]
                mask = closed_balanced_set(n, implications, sum(1 << i for i in rows),
                                           sum(1 << j for j in cols))
                if mask is not None:
                    return mask
    return None


def small_cut_check():
    rng = Random(9)
    checks = 0
    for n in range(4, 8):
        for trial in range(10):
            p = 3 if trial % 2 else 5
            matrix = [[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(i):
                    matrix[i][j] = matrix[j][i] = rng.randrange(p)

            def cutrank(mask):
                rows = [i for i in range(n) if mask >> i & 1]
                cols = [i for i in range(n) if not mask >> i & 1]
                return rank(cross(matrix, rows, cols), p)

            optimum = min(cutrank(mask) for mask in range(1 << n)
                          if balanced(mask.bit_count(), n))
            answer = separator(matrix, p, optimum)
            assert answer is not None and cutrank(answer) == optimum
            if optimum:
                assert separator(matrix, p, optimum-1) is None
            checks += 1
    return checks


def matrix_for(prime):
    m = prime.bit_length()
    mat = [[0]*m for _ in range(m)]
    for i in range(m-1):
        mat[i][i] = -2
        mat[i][i+1] = 1
    mat[-1] = [(prime >> i) & 1 for i in range(m)]
    assert abs(int(fmpz_mat(mat).det())) == prime
    return mat


def signed_columns(mat):
    columns = list(zip(*mat))
    return {(0,)*len(mat)} | {tuple(sign*x for x in c) for c in columns
                               for sign in (-1, 1)}


def matrix_domains(mat):
    size = len(mat)
    eye = [[int(i == j) for j in range(size)] for i in range(size)]
    t_domain = signed_columns(mat)
    i_domain = signed_columns(eye) | t_domain
    return sorted(t_domain), sorted(i_domain)


def mixed_check():
    places = (211, 227)
    root_place = 251
    block_mats = [matrix_for(p) for p in places]
    m = len(block_mats[0])
    assert len(block_mats[1]) == m
    assert all(p % 8 == 3 and p > 12*4**2 for p in (*places, root_place))
    # Four grouped leaves: T_1, I_1, T_2, I_2. Each pair contributes to
    # its own eight coordinates. The first row of both T's is also added
    # to one shared last coordinate.
    nrows = 2*m + 1
    h = [[0]*(4*m) for _ in range(nrows)]
    for b, mat in enumerate(block_mats):
        for i, row in enumerate(mat):
            h[b*m+i][2*b*m : (2*b+1)*m] = row
            h[b*m+i][(2*b+1)*m+i] = 1
        h[-1][2*b*m : (2*b+1)*m] = mat[0]

    def connectivity(q, selected, complement):
        return (rank(cross(h, range(nrows), selected), q)
                + rank(cross(h, range(nrows), complement), q)
                - rank(cross(h, range(nrows), [*selected, *complement]), q))

    slots = [list(range(i*m, (i+1)*m)) for i in range(4)]
    for q in (None, *places, root_place):
        root_width = connectivity(q, slots[0]+slots[1], slots[2]+slots[3])
        internal = [connectivity(q, slots[i], slots[i+1]) for i in (0, 2)]
        full = [connectivity(q, piece, [j for j in range(4*m) if j not in piece])
                for piece in slots]
        print(f"field={q or 'Q'} whole singleton widths={full}, "
              f"internal pair widths={internal}, root width={root_width}")
        assert root_width == 1
        assert internal == [m-1-int(q == p) for p in places]
        assert full == [m-int(q == p) for p in places for _ in (0, 1)]

    domains = [matrix_domains(mat) for mat in block_mats]
    # At the root the only variable syndrome coordinate is the last one.
    # Reconstruct its exact bounded value, then change primes independently.
    bound = 4
    count = attempts = 0
    successful = []
    for raw in range(-bound, bound+1):
        residue = raw % root_place
        root_target = next(a for a in range(-bound, bound+1) if a % root_place == residue)
        numbers = []
        for target, q, (t_domain, i_domain) in zip((root_target, -root_target),
                                                  places, domains):
            incoming = [v % q for v in range(-bound, bound+1)]
            reverse = dict(zip(incoming, range(-bound, bound+1)))
            lookup = {tuple(a % q for a in v) for v in i_domain}
            ways = 0
            for t_value in t_domain:
                attempts += 1
                local = [a % q for a in t_value]
                if local[0] != target % q:
                    continue
                wanted = tuple((-a) % q for a in local)
                if wanted in lookup:
                    assert all(reverse[a] == b for a, b in zip(local, t_value))
                    ways += 1
            numbers.append(ways)
        count += numbers[0]*numbers[1]
        if all(numbers):
            successful.append((root_target, *numbers))
    brute = seen = 0
    (a, b), (c, d) = domains
    for x, y, z, w in product(a, b, c, d):
        seen += 1
        if x[0]+z[0] == 0 and all(i+j == 0 for i, j in zip(x, y)) and all(
                i+j == 0 for i, j in zip(z, w)):
            brute += 1
    assert count == brute and any(row[0] for row in successful)
    print(f"root targets={2*bound+1} leaf proposals={attempts} "
          f"successful target/left/right counts={successful}")
    print(f"complete assignments={count}; independent assignment tests={seen}")


def modular_span(columns, dimension, modulus):
    points = {(0,) * dimension}
    for col in columns:
        points = {tuple((a + t*b) % modulus for a, b in zip(x, col))
                  for x in points for t in range(modulus)}
    return points


def socle_rank(points, p, modulus):
    count = sum(all(p*a % modulus == 0 for a in x) for x in points)
    rank = 0
    while count > 1:
        assert count % p == 0
        count //= p
        rank += 1
    return rank


def prime_power_check():
    rng = Random(102)
    checked = 0
    informative = 0
    for free in (1, 2):
        defect = 3 - free
        columns = [tuple((1 if i < free else 3) * int(i == j) for j in range(3))
                   for i in range(3)]
        columns += [tuple(rng.randrange(9) * (1 if i < free else 3) % 9
                          for i in range(3)) for _ in range(3)]
        for mask in range(1, (1 << len(columns)) - 1):
            left = [x for i, x in enumerate(columns) if mask >> i & 1]
            right = [x for i, x in enumerate(columns) if not mask >> i & 1]
            u = modular_span(left, 3, 9)
            v = modular_span(right, 3, 9)
            overlap = u & v
            h = socle_rank(overlap, 3, 9)
            projected = {x[:free] for x in u} & {x[:free] for x in v}
            delta = abs(h - socle_rank(projected, 3, 9))
            assert delta <= defect
            informative += delta > 0
            socle = {x for x in overlap if all(a % 3 == 0 for a in x)}
            positions = next(rows for rows in combinations(range(3), h)
                             if len({tuple(x[i] for i in rows) for x in socle}) == len(socle))
            assert len({tuple(x[i] for i in positions) for x in overlap}) == len(overlap)
            # The precision-one overlap socle embeds into the precision-two one.
            old = modular_span(left, 3, 3) & modular_span(right, 3, 3)
            assert {tuple(3*a for a in x) for x in old} <= socle
            checked += 1
    pairs = list(product(range(-2, 3), repeat=2))
    images = []
    for ell in (11, 19):
        root = next(t for t in range(ell) if (t*t+2) % ell == 0)
        images.append([(a+b*root) % ell for a, b in pairs])
    counts = [len(set(vals)) for vals in images]
    assert all(c < len(pairs) for c in counts)
    assert len(set(zip(*images))) == len(pairs)
    print(f"prime-power cuts checked={checked}, nonzero Free-projection "
          f"discrepancies={informative}, CRT images={counts} -> {len(pairs)}")


def pinned_submodular_minimum(n, value, bound, left, right, work):
    """Exact bounded-range Lovasz minimization by projected subgradients."""
    assert not left & right
    active = [i for i in range(n) if not (left | right) >> i & 1]
    m = len(active)
    base = best = value(left)
    if not m or bound == 0:
        return best
    grid = 2 * m * bound**2
    x = [0]*n
    cumulative = [0]*n
    for step in range(1, 2*m*grid+1):
        work[0] += 1
        mask = left
        old = base
        gradient = [0]*n
        for i in sorted(active, key=lambda j: (-x[j], j)):
            mask |= 1 << i
            cost = value(mask)
            gradient[i] = cost-old
            best = min(best, cost)
            old = cost
        for i in active:
            cumulative[i] += gradient[i]
        # Any convex average of greedy base vectors is a valid modular
        # lower bound. Round its minimum up because the actual value is integral.
        if sum(min(0, cumulative[i]) for i in active) > step * (best-1-base):
            return best
        for i in active:
            x[i] = min(grid, max(0, x[i] - gradient[i]))
    return best


def seed_separator(n, value, bound, budget):
    work = [0]

    @lru_cache(maxsize=None)
    def minimum(left, right):
        if left & right:
            return bound + 1
        return pinned_submodular_minimum(n, value, bound, left, right, work)

    seeds = [sum(1 << i for i in s) for k in range(min(n, budget)+1)
             for s in combinations(range(n), k)]
    for left in seeds:
        for right in seeds:
            if left & right:
                continue
            best = minimum(left, right)
            if best > budget:
                continue
            must_left = left
            must_right = right
            for i in range(n):
                if minimum(left, right | 1 << i) != best:
                    must_left |= 1 << i
                if minimum(left | 1 << i, right) != best:
                    must_right |= 1 << i
            arcs = []
            for i in range(n):
                for j in range(n):
                    if i != j and minimum(left | 1 << i, right | 1 << j) != best:
                        arcs.append((i, j))
            cut = closed_balanced_set(n, arcs, must_left, must_right)
            if cut is not None:
                assert value(cut) == best
                return cut, minimum.cache_info().currsize, work[0]
    return None, minimum.cache_info().currsize, work[0]


def image_length(groups, p, t):
    """Smith length of a selected group of columns over Z/p^t."""
    d = len(groups[0][0])
    modulus = p**t
    identity = [[modulus*int(i == j) for j in range(d)] for i in range(d)]

    @lru_cache(maxsize=None)
    def result(mask):
        rows = [col for i, group in enumerate(groups) if mask >> i & 1 for col in group]
        snf = fmpz_mat(rows + identity).snf()
        length = t*d
        for i in range(d):
            factor = abs(int(snf[i, i]))
            while factor % p == 0:
                length -= 1
                factor //= p
            assert factor == 1
        return length
    return result


def seed_check():
    rng = Random(712)
    splits = calls = iterations = 0
    learned = []
    for trial in range(4):
        n = 5 + trial % 2
        # The final coordinates are multiples of 3 and 11, respectively.
        # Full column spans include genuine nonfree elementary factors.
        groups = [[(rng.randrange(9), 3*rng.randrange(3))
                   for _ in range(1+int(i == 0))] for i in range(n)]
        others = [[(rng.randrange(121), 11*rng.randrange(11))
                   for _ in range(1+int(i == n-1))] for i in range(n)]
        masks = (1 << n)-1
        sizes = (image_length(groups, 3, 2), image_length(others, 11, 2))
        assert all(r(masks) == 3 for r in sizes)
        # One genuine crossing-link count on groups 0 and n-1.
        @lru_cache(maxsize=None)
        def objective(mask):
            return (sum(r(mask)+r(masks ^ mask)-r(masks) for r in sizes) +
                    int(bool(mask & 1) != bool(mask >> (n-1) & 1)))
        bound = 9
        for threshold in range(bound+1):
            cut, cost, num_iter = seed_separator(n, objective, bound, threshold)
            calls += cost
            iterations += num_iter
            if cut is not None:
                break
        assert cut is not None
        # First and only complete cut scan, independently after discovery.
        exact = min(objective(m) for m in range(1 << n) if balanced(m.bit_count(), n))
        assert threshold == objective(cut) == exact
        splits += 1
        learned.append(threshold)
    print(f"nonfree grouped mixed separators={splits}, optimal lengths={learned}, "
          f"pinned SFM cache misses={calls}, projected iterations={iterations}")


if __name__ == "__main__":
    print("balanced cut searches checked against all partitions:", small_cut_check())
    mixed_check()
    prime_power_check()
    seed_check()
