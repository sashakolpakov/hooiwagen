"""Verify automatically inferred antichain moduli and complete-slot prefixes."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, gcd, prod

from ghost_filtered_tower import GhostTree, padded_tables
from tower_exterior_mass import Tower


def inferred_moduli(tree, cap):
    result = {}
    ops = Counter()
    for v in range(2 * tree.n - 1, 0, -1):
        present = {grade for grade, _ in tree.h[v]}
        local_gcd = Counter()
        for (e, r) in tree.h[v]:
            local_gcd[e] = gcd(local_gcd[e], tree.deficit.get((v, (e, r)), 0))
            ops["local gcd scans"] += 1
        limit = tree.n // (1 << (v.bit_length() - 1))
        for e in range(cap + 1):
            values = [int(e in present)] + [0] * limit
            values[1] = local_gcd[e]
            if v < tree.n:
                for a in range(e + 1):
                    l = result[2*v, a]
                    r = result[2*v+1, e-a]
                    for i, ci in enumerate(l):
                        if not ci:
                            continue
                        for j, cj in enumerate(r):
                            if (i or j) and cj:
                                values[i+j] = gcd(values[i+j], ci*cj)
                                ops["nonzero split products"] += 1
            result[v, e] = tuple(values)
    return result, ops


def native_tree():
    n, p, root, B = 8, 17, 3, 8
    ext = Tower(n, p, root, B, width=2)
    compressed = ext.inside()
    upper = {}
    leaves = [None] * n

    def visit(i, v):
        item = ext.nodes[i]
        upper[v] = {(e, r): row[item.labels[r]] for e, row in enumerate(compressed[i])
                    for r in range(p) if row[item.labels[r]]}
        if item.left is None:
            pos, = item.coords
            leaves[v-n] = [(x, (x*x, x*pow(root, pos, p) % p)) for x in ext.digits]
        else:
            visit(item.left, 2*v)
            visit(item.right, 2*v+1)
    visit(ext.root, 1)
    return GhostTree(leaves, p, B, upper)


def constructed_tree(power):
    n, p, cap = 4, 5, 2
    w = (1, 2, 4, 3)
    leaves = [[(0, (0, 0)), (1, (1, a))] for a in w]
    deficits = {
        1: {(2, r): 1 for r in range(p)},
        2: {(1, r): 2**power * (1 + r % 2) for r in range(p)},
        3: {(1, r): 3**power * (1 + r % 3) for r in range(p)},
    }
    upper, _ = padded_tables(leaves, p, cap, deficits)
    return GhostTree(leaves, p, cap, upper)


def concrete_placements(tree):
    # Each result is a skeleton, with all stop slot multiplicities separate.
    # The first symbol records the actual grade split and left residue or digit.
    @cache
    def enumerate_at(v, key):
        result = []
        d = tree.deficit.get((v, key), 0)
        if d:
            result.append((((v, "stop"),), (d,)))
        if v >= tree.n:
            for x in tree.leaf_values.get((v, key), ()):
                result.append((((v, "leaf", x),), ()))
        else:
            for kl, kr in tree.splits.get((v, key), ()):
                for lt, ld in enumerate_at(2*v, kl):
                    for rt, rd in enumerate_at(2*v+1, kr):
                        result.append((((v, "split", kl[0], kl[1]),) + lt + rt, ld + rd))
        return result
    return enumerate_at


def all_ordinary_prefixes(trace):
    yield ()
    for i, token in enumerate(trace):
        if token[1] == "stop":
            return
        yield trace[:i+1]


def direct_audit(tree, tables, cap, target):
    enum = concrete_placements(tree)
    root_prefixes = defaultdict(Counter)
    skeletons = 0
    for v in range(2*tree.n-1, 0, -1):
        for e in range(cap+1):
            g = [0] * len(tables[v, e])
            for r in range(tree.p):
                for trace, factors in enum(v, (e, r)):
                    skeletons += 1
                    for j in range(len(factors)+1):
                        for subset in combinations(factors, j):
                            g[j] = gcd(g[j], prod(subset))
                    if v == 1 and r == target:
                        weight = prod(factors)
                        for prefix in all_ordinary_prefixes(trace):
                            root_prefixes[e, prefix][len(factors)] += weight
            assert tuple(g) == tables[v, e], (v, e, g, tables[v, e])
    # For each ordinary decomposition prefix, higher marked terms retain
    # all slots at every remaining mark. Check the congruence for ALL k.
    checks = 0
    for (e, prefix), hist in root_prefixes.items():
        marks = [sum(comb(g, j)*size for g, size in hist.items()) for j in range(tree.n+1)]
        physical = hist[0]
        truncated = 0
        for k, term in enumerate(marks):
            truncated += (-1)**k * term
            mod = tables[1, e][k+1] if k < tree.n else 0
            if mod:
                assert all(m % mod == 0 for m in marks[k+1:])
                assert (physical-truncated) % mod == 0
            else:
                assert physical == truncated and not any(marks[k+1:])
            checks += 1
    return root_prefixes, checks, skeletons


class PrefixPrice:
    def __init__(self, tree, grade, residue, modulus, ambient_bound):
        self.tree, self.grade, self.residue = tree, grade, residue
        self.modulus, self.bound = modulus, ambient_bound
        self.stats = Counter()
        self.tokens = set()
        assert modulus > ambient_bound

    @cache
    def moments(self, v, key, forced):
        # Degree zero and one in binomial moments, using full local stop
        # multiplicities. A forced split or leaf makes its own stop impossible.
        self.stats["first-order conditional subtree calls"] += 1
        t = self.tree
        if not forced:
            return (t.h[v][key], sum(t.full(v, key, 1 << m)
                                      for m in t.active if t.below[v] & (1 << m)))
        assert forced[0][0] == v
        kind = forced[0][1]
        if kind == "leaf":
            return int(forced[0][2] in t.leaf_values.get((v, key), ())), 0
        assert kind == "split"
        kl = forced[0][2:]
        kr = key[0] - kl[0], (key[1] - kl[1]) % t.p
        if (kl, kr) not in t.splits.get((v, key), ()):
            return 0, 0
        desc = defaultdict(list)
        for token in forced[1:]:
            cur = token[0]
            while cur // 2 != v:
                cur //= 2
            desc[cur].append(token)
        a, b = self.moments(2*v, kl, tuple(desc[2*v]))
        c, d = self.moments(2*v+1, kr, tuple(desc[2*v+1]))
        return a*c, a*d+b*c

    def price(self, forced):
        self.tokens.add(forced)
        total, first = self.moments(1, (self.grade, self.residue), forced)
        count = (total - first) % self.modulus
        assert count <= self.bound
        return count

    def unrank(self, rank):
        prefix = ()
        todo = [(1, (self.grade, self.residue))]
        digits = []
        while todo:
            v, key = todo.pop()
            if v >= self.tree.n:
                choices = [((v, "leaf", d), None) for d in self.tree.leaf_values.get((v, key), ())]
            else:
                choices = [((v, "split", kl[0], kl[1]), (kl, kr))
                           for kl, kr in self.tree.splits.get((v, key), ())]
            for token, children in choices:
                count = self.price(prefix + (token,))
                if rank < count:
                    prefix += (token,)
                    if children:
                        kl, kr = children
                        todo.extend(((2*v+1, kr), (2*v, kl)))
                    else:
                        digits.append(token[2])
                    break
                rank -= count
            else:
                raise ValueError("physical rank outside condition")
        assert rank == 0
        return tuple(digits), prefix


def experiment(tree, cap, label, constructed=False):
    tables, operations = inferred_moduli(tree, cap)
    inferred = [tables[1, e] for e in range(cap+1)]
    for e, values in enumerate(inferred):
        print("  grade", e, "C(j>=1)", values[1:])
    print("  acquisition:", dict(operations))
    prefix_state = None
    if constructed:
        B = comb(tree.n, cap)  # Number of ordinary fixed-weight Boolean words.
        prefix_state = PrefixPrice(tree, cap, label, inferred[cap][2], B)
        actual = prefix_state.price(())
        words = [prefix_state.unrank(k) for k in range(actual)]
        assert len(set(w for w, _ in words)) == actual
    prefix_hist, checks, skeletons = direct_audit(tree, tables, cap, label)
    for e in range(cap+1):
        h = prefix_hist.get((e, ()), Counter())
        print("  root grade", e, "physical", h[0], "root upper", sum(h.values()))
    if prefix_state is not None:
        for prefix in prefix_state.tokens:
            assert prefix_state.price(prefix) == prefix_hist.get((cap, prefix), Counter())[0]
        assert all(prefix_hist[cap, prefix][0] == 1 for _, prefix in words)
        # Binary search the first arbitrary padded prefix containing a
        # two-stop record. Its first such record exposes only one slot pair.
        marks = (1 << 2) | (1 << 3)
        key = cap, label
        hi, lo = tree.h[1][key], 0
        assert tree.prefix(1, key, marks, hi) > 0
        while hi-lo > 1:
            mid = (lo+hi)//2
            if tree.prefix(1, key, marks, mid):
                hi = mid
            else:
                lo = mid
        assert tree.prefix(1, key, marks, hi) == 1
        print("  structurally ranked physical words:", [w for w, _ in words],
              "distinct prefix prices:", len(prefix_state.tokens))
        print("  arbitrary padded-rank countercheck: the first prefix with both marks has count 1")
    print("  direct skeletons:", skeletons, "ordinary-prefix / order checks:", checks)


if __name__ == "__main__":
    print("Original native exterior partition, n=8 p=17 omega=3, grades through three")
    experiment(native_tree(), 3, 0)
    for exponent in (2, 31):
        print("Constructed independent deficit multiplicities, exponent", exponent)
        experiment(constructed_tree(exponent), 2, 0, constructed=True)
