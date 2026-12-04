"""Exact Boolean convolution with a single progression of targets at the root."""
from math import gcd, isqrt
from random import Random

from native_coarse_interval import brute_words
from native_exterior_tree import Grid, Hull, Tree, ceildiv, grid


class IntervalCap(Exception):
    pass


def parameters(a, b, target):
    """Nonnegative base indices and periods for the two reduced congruences."""
    h, g = a.stride, b.stride
    m = target - a.base - b.base
    divisor = gcd(h, g)
    if m % divisor:
        return None
    h0, g0 = h // divisor, g // divisor
    i = (m // divisor * pow(h0, -1, g0)) % g0
    j = (m // divisor * pow(g0, -1, h0)) % h0
    if i >= a.size or j >= b.size:
        return None
    return i, j, g0, h0


def split_at(a, b, target):
    m = target - a.base - b.base
    if m < 0 or target > a.high + b.high:
        return None
    h, g = a.stride, b.stride
    if not h:
        return (a.base, target - a.base) if not g or m % g == 0 else None
    if not g:
        return (target - b.base, b.base) if m % h == 0 else None
    params = parameters(a, b, target)
    if params is None:
        return None
    i, j, di, dj = params
    jumps = (m - h*i - g*j) // (h*di)
    left = max(0, jumps - (b.size-1-j)//dj)
    if jumps < 0 or i + di*left >= a.size:
        return None
    raw = a.base + h*(i+di*left)
    return raw, target-raw


def projected_interval(domain, a, b):
    """Index interval of bounded AP sums on the parent progression."""
    if domain.size == 1:
        return (0, 0) if split_at(a, b, domain.base) is not None else None
    h, g = a.stride, b.stride
    assert (not h or domain.stride % h == 0) and (not g or domain.stride % g == 0)
    low, high = a.base + b.base, a.high + b.high
    if h and g:
        params = parameters(a, b, domain.base)
        if params is None:
            return None
        i, j, di, dj = params
        low += h*i + g*j
        high = low + h*di*((a.size-1-i)//di + (b.size-1-j)//dj)
    elif (h or g) and (domain.base-low) % (h or g):
        return None
    first = max(0, ceildiv(low-domain.base, domain.stride))
    last = min(domain.size-1, (high-domain.base)//domain.stride)
    return (first,last) if first <= last else None


def merged(domain, intervals):
    runs = []
    for a, b in sorted(intervals):
        if runs and runs[-1][1]+1 >= a:
            runs[-1] = runs[-1][0], max(runs[-1][1], b)
        else:
            runs.append((a,b))
    return [Grid(domain.base+a*domain.stride, domain.stride if b>a else 0, b-a+1)
            for a,b in runs]


class SupportTree(Tree):
    def __init__(self, weights, budget, target, *, modulus=0, cap=None, leaf_options=None):
        if modulus < 0:
            raise ValueError("negative modulus")
        self.modulus = modulus
        self.largest_table = self.covered_indices = 0
        super().__init__(weights, budget, target, cap=cap, leaf_options=leaf_options)

    def _outside(self, node, exterior):
        if node is self.root and self.modulus and self.budget in node.inside:
            hull = node.inside[self.budget]
            radius = max(abs(self.target-hull.lo), abs(self.target-hull.hi))
            extent = self.modulus * ceildiv(radius, self.modulus)
            exterior = {0: Hull(-extent, extent, self.modulus if extent else 0)}
        super()._outside(node, exterior)

    def menu(self, index, energy):
        if self.leaf_options is not None:
            return [(score, digit) for digit, (score, e) in self.leaf_options[index].items()
                    if e == energy]
        x = isqrt(energy)
        return [(self.weights[index]*d, d) for d in sorted({-x,x})] if x*x == energy else []

    def pairs(self, node, energy):
        for e, runs in node.left.tables.items():
            for left in runs:
                for right in node.right.tables.get(energy-e, ()):
                    yield e, left, right

    def _price(self, node):
        if node.left:
            self._price(node.left)
            self._price(node.right)
        for energy, internal in node.inside.items():
            exterior = node.outside.get(self.budget-energy)
            if exterior is None:
                continue
            domain = grid(internal, exterior, self.target, True)
            if domain is None:
                continue
            intervals = []
            if node.left:
                for _, left, right in self.pairs(node, energy):
                    interval = projected_interval(domain, left, right)
                    if interval is not None:
                        intervals.append(interval)
            else:
                for score, _ in self.menu(node.indices[0], energy):
                    if domain.base <= score <= domain.high:
                        i, rem = divmod(score-domain.base, domain.stride or 1)
                        if rem == 0:
                            intervals.append((i,i))
            runs = merged(domain, intervals)
            if self.cap is not None and len(runs) > self.cap:
                raise IntervalCap(len(runs))
            if runs:
                node.tables[energy] = runs
                self.largest_table = max(self.largest_table, len(runs))
                self.covered_indices = max(self.covered_indices, sum(r.size for r in runs))

    def count(self):
        raise NotImplementedError("Boolean tables give occupied scores, not word multiplicities")

    def word(self, rank=0):
        if rank != 0:
            raise ValueError("support tables recover one word without rank multiplicities")
        return self.witness()

    def witness(self):
        runs = self.root.tables.get(self.budget)
        if not runs:
            return None
        raw = runs[0].base
        result = [None]*len(self.weights)

        def descend(node, energy, target):
            if not node.left:
                i = node.indices[0]
                result[i] = next(d for score,d in self.menu(i, energy) if score == target)
                return
            for e, left, right in self.pairs(node, energy):
                pair = split_at(left, right, target)
                if pair is not None:
                    descend(node.left, e, pair[0])
                    descend(node.right, energy-e, pair[1])
                    return
            raise AssertionError("missing occupied split")

        descend(self.root, self.budget, raw)
        if self.leaf_options is None:
            assert sum(x*x for x in result) == self.budget
            assert sum(w*x for w,x in zip(self.weights,result)) == raw
        else:
            chosen = [menu[digit] for menu,digit in zip(self.leaf_options,result)]
            assert sum(score for score,_ in chosen) == raw
            assert sum(e for _,e in chosen) == self.budget
        assert (raw-self.target) % self.modulus == 0 if self.modulus else raw == self.target
        return tuple(result)


def audit():
    rng = Random(3781)
    for _ in range(600):
        def random_run():
            size = rng.randint(1,15)
            return Grid(rng.randrange(-30,20), rng.randint(1,11) if size>1 else 0, size)
        a, b = random_run(), random_run()
        size = rng.randint(1,12)
        step = (a.stride or 1)*(b.stride or 1)*rng.randint(1,3)
        domain = Grid(rng.randrange(-40,40), step if size>1 else 0, size)
        pairs = {(a.base+i*a.stride, b.base+j*b.stride) for i in range(a.size) for j in range(b.size)}
        sums = {x+y for x,y in pairs}
        valid = []
        for i in range(domain.size):
            y = domain.base+domain.stride*i
            pair = split_at(a,b,y)
            assert (pair is not None) == (y in sums)
            if pair is not None:
                assert pair in pairs and sum(pair) == y
                valid.append(i)
        interval = projected_interval(domain,a,b)
        assert valid == ([] if interval is None else list(range(interval[0],interval[1]+1)))
    for _ in range(100):
        n = rng.randint(1,8)
        weights = [rng.randrange(-20,21) for _ in range(n)]
        B, target = rng.randrange(7), rng.randrange(-12,13)
        modulus = rng.choice((0,2,5,13,26))
        observed = SupportTree(weights,B,target,modulus=modulus).witness()
        valid = []
        for word in brute_words(n,B,True):
            difference = sum(w*x for w,x in zip(weights,word))-target
            if (difference % modulus == 0 if modulus else difference == 0):
                valid.append(word)
        assert (observed in valid) if valid else observed is None
    for n,p,omega,B in [(8,337,191,6),(16,641,4,4)]:
        weights = [(pow(omega,j,p)+p//2)%p-p//2 for j in range(n)]
        for budget in range(1,B+1):
            tree = SupportTree(weights,budget,0,modulus=p,cap=1000)
            witness = tree.witness()
            assert (witness is not None) == (budget == B)
        print(n,p,"minimum",B,"maximum runs",tree.largest_table,"word",witness)
    huge = 2**130+1
    menus = [[(0,0,0),(huge,0,1),(huge,0,2)] for _ in range(32)]
    tree = SupportTree.from_leaves(menus,0,0,modulus=huge,cap=1)
    assert tree.largest_table == 1 and tree.covered_indices == len(menus)+1
    assert tree.witness() is not None
    print("600 pair grids, 100 exhaustive targets and a 131-bit modulus passed")


if __name__ == "__main__":
    audit()
