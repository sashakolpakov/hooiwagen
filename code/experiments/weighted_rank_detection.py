"""Native first-order rank-moment detection from complete marked slot sums."""

from collections import Counter, defaultdict
from functools import cache
from math import gcd

from antichain_modulus import inferred_moduli, native_tree
from ghost_filtered_tower import GhostTree, padded_tables


def with_path_multiplicities(original, lane, scale, cap):
    spine = set()
    node = original.n + lane
    while node:
        spine.add(node)
        node //= 2
    d = defaultdict(dict)
    for (v, key), value in original.deficit.items():
        if key[0] <= cap:
            d[v][key] = value * (1 if v in spine else scale)
    h, pairs = padded_tables(original.leaves, original.p, cap, d)
    return GhostTree(original.leaves, original.p, cap, h), pairs


class MomentQuery:
    def __init__(self, tree, key, modulus):
        self.tree, self.key = tree, key
        self.modulus = modulus
        self.reduced = modulus // gcd(modulus, 2)
        self.stats = Counter()

    @cache
    def moments(self, v, key, prefix):
        # Return sum of 1, G, J, JG on this structural prefix, with the
        # original unrestricted local order used for the padded rank J.
        self.stats["conditional subtree prices"] += 1
        t = self.tree
        if key not in t.h[v]:
            return (0, 0, 0, 0)
        force = prefix[0] if prefix else None
        if force:
            assert force[0] == v
        ordinary = t.ordinary[v, key]
        hi = t.h[v][key]
        d = 0 if force else hi-ordinary
        rank_sum = d*(2*ordinary+d-1)//2
        out = [d, d, rank_sum, rank_sum]
        if v >= t.n:
            digits = t.leaf_values.get((v, key), ())
            if force:
                assert force[1] == "leaf"
                if force[2] in digits:
                    out[0] += 1
                    out[2] += digits.index(force[2])
            else:
                out[0] += ordinary
                out[2] += ordinary*(ordinary-1)//2
            return tuple(out)
        child_prefixes = defaultdict(list)
        for token in prefix[1:]:
            u = token[0]
            while u // 2 != v:
                u //= 2
            child_prefixes[u].append(token)
        left, right = 2*v, 2*v+1
        offset = 0
        for kl, kr in t.splits.get((v, key), ()):
            hl, hr = t.h[left][kl], t.h[right][kr]
            if force is None or force == (v, "split", *kl):
                self.stats["weighted split products"] += 1
                nl, gl, vl, wl = self.moments(left, kl, tuple(child_prefixes[left]))
                nr, gr, vr, wr = self.moments(right, kr, tuple(child_prefixes[right]))
                n = nl*nr
                g = gl*nr+nl*gr
                out[0] += n
                out[1] += g
                out[2] += offset*n+hr*vl*nr+nl*vr
                out[3] += offset*g+hr*(wl*nr+vl*gr)+gl*vr+nl*wr
            offset += hl*hr
        assert offset == ordinary
        return tuple(out)

    def reading(self, prefix):
        n, g, v, w = self.moments(1, self.key, prefix)
        return (n-g) % self.modulus, (v-w) % self.reduced

    def descend(self):
        assert self.reading(())[1]
        todo = [(1, self.key)]
        prefix = ()
        word = []
        while todo:
            v, key = todo.pop()
            if v >= self.tree.n:
                choices = [((v, "leaf", digit), None) for digit in self.tree.leaf_values.get((v,key), ())]
            else:
                choices = [((v, "split", *kl), (kl, kr)) for kl,kr in self.tree.splits.get((v,key), ())]
            for token, kids in choices:
                if self.reading(prefix+(token,))[1]:
                    prefix += (token,)
                    if kids:
                        kl, kr = kids
                        todo.extend(((2*v+1,kr), (2*v,kl)))
                    else:
                        word.append(token[2])
                    break
            else:
                raise AssertionError("nonzero reading failed to split")
        return tuple(word), prefix


def main():
    original = native_tree()
    root, p, n = 3, original.p, original.n
    bits = n.bit_length()-1
    positions = [int(f"{i:0{bits}b}"[::-1], 2) for i in range(n)]
    weights = [pow(root,i,p) for i in range(n)]
    assert pow(root,n,p) == p-1 and len(set(weights + [(-w)%p for w in weights])) == 2*n
    # The order condition certifies zero physical words of energy one and
    # two, which have at most two signed unit digits on distinct sites.
    cap = n
    scale = n//2
    built = [with_path_multiplicities(original, lane, scale, cap) for lane in range(n)]
    moduli = [inferred_moduli(tree, cap)[0] for tree,_ in built]
    search_cost = Counter()
    audit = []
    selected = None
    for e in range(1,cap+1):
        results = []
        for lane, ((tree,_), table) in enumerate(zip(built,moduli)):
            c = table[1,e][2]
            if c <= 1:
                continue
            q = MomentQuery(tree, (e,0), c)
            readings = q.reading(())
            results.append((lane,c,*readings))
            if readings[1] and selected is None:
                word, prefix = q.descend()
                selected = tuple(word[positions.index(i)] for i in range(n))
                assert sum(x*x for x in selected) == e
                assert sum(x*w for x,w in zip(selected,weights)) % p == 0
                assert tree.encode(1,word)[1] % q.reduced == q.reading(prefix)[1]
            search_cost.update(q.stats)
            audit.append(q)
        print("grade",e,"(path, C2, count remainder, rank-sum remainder)",results)
        if selected is not None:
            break
    assert selected is not None
    print("Selected genuine word:", selected, "energy:", e)
    print("Padded table builder pair checks:", sum(cost for _,cost in built))
    print("Weighted query charges incl extraction:", dict(search_cost))
    # Independent original physical ball, consulted only after the first hit.
    true = defaultdict(list)

    def enumerate_at(i, word, energy, residue):
        if i == n:
            if residue % p == 0:
                true[energy].append(tuple(word))
            return
        for digit in range(-2,3):
            if energy+digit*digit <= e:
                enumerate_at(i+1,word+[digit],energy+digit*digit,residue+digit*weights[i])
    enumerate_at(0,[],0,0)
    for query in audit:
        energy, _ = query.key
        nums = [query.tree.encode(1,tuple(w[j] for j in positions))[1] for w in true[energy]]
        assert query.reading(()) == (len(nums)%query.modulus,sum(nums)%query.reduced)
    assert selected in true[e] and not any(true[smaller] for smaller in range(1,e))
    print("Independently verified complete shell:",len(true[e]),"words")


if __name__ == "__main__":
    main()
