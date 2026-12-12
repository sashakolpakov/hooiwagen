"""Recover a native first shell using exact translated suffix comparisons."""

from argparse import ArgumentParser
from collections import Counter, deque
from dataclasses import dataclass, field
from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt

from flint import fmpq_mat

from folded_anchor_windows import energy, evaluate, native_basis
from native_failed_response import ball, dot, matrix
from native_full_lane_join import lll_basis, matmul, transpose


def interval(center, radius_squared):
    """Integer endpoints of |x - center|^2 <= radius_squared."""
    center = F(center)
    assert radius_squared >= 0
    den = center.denominator
    scaled = F(radius_squared * den**2)
    length = isqrt(scaled.numerator // scaled.denominator)
    return -((length - center.numerator) // den), (center.numerator + length) // den


def progression_bounds(center, radius_squared, residue, step):
    low, high = interval(center, radius_squared)
    if step == 0:
        return (residue, residue) if low <= residue <= high else None
    first = low + (residue-low) % step
    last = high - (high-residue) % step
    return (first, last) if first <= last else None


def physical(coeffs, rows):
    return tuple(dot(coeffs, column) for column in zip(*rows))


@dataclass
class Edge:
    source: tuple
    shift: tuple
    rank_start: int
    size: int
    requires_cycle: bool = False


@dataclass
class Record:
    prefix: tuple
    projected: tuple
    ell: F
    size: int = 0
    edges: list = field(default_factory=list)


class Projection:
    def __init__(self, gram, depth):
        self.gram = gram
        self.depth = depth
        self.width = len(gram)-depth
        self.suffix = [row[depth:] for row in gram[depth:]]
        if self.width:
            inverse = fmpq_mat(self.suffix).inv()
            self.diagonal = 1 / F(str(inverse[0, 0]))
            if depth:
                cross = fmpq_mat([row[depth:] for row in gram[:depth]])
                self.to_suffix = matrix(cross*inverse)
            else:
                self.to_suffix = []
        else:
            self.to_suffix = []

    def projection(self, prefix):
        return tuple(dot(prefix, col) for col in zip(*self.to_suffix)) if prefix else (0,)*self.width

    def quadratic(self, coeffs):
        return dot(coeffs, (dot(row, coeffs) for row in self.gram))

    @cache
    def difference(self, shift):
        # shift = z + w - x in the original integral basis.
        projections = tuple(dot(row, shift) for row in self.gram[self.depth:])
        projected = tuple(a+b for a,b in zip(self.projection(shift[:self.depth]),
                                             shift[self.depth:]))
        return (dot(projected, projections), 2*gcd(*projections),
                self.quadratic(shift))

    def outcome(self, x, z, cap, shift, allow_weak=False):
        squared, step, qshift = self.difference(shift)
        delta = qshift + 2*sum(v*dot(row, shift) for v,row in zip(x.prefix, self.gram))
        gap = z.ell - x.ell
        forward = progression_bounds(gap+squared, 4*(cap-x.ell)*squared, delta, step)
        if forward is None:
            return 'empty'
        if forward[1] < 0:
            return 'dominated'
        if forward == (0,0):
            backward = progression_bounds(gap-squared, 4*(cap-z.ell)*squared, delta, step)
            if backward == (0,0):
                return 'merged'
        if allow_weak and forward[1] == 0:
            return 'weak'
        return None

    def proposals(self, x, z, perturb):
        fixed = tuple(a-b for a,b in zip(z.prefix, x.prefix))
        nearest = tuple(round(a-b) for a,b in zip(x.projected, z.projected))
        suffixes = [nearest, (0,)*self.width]
        if perturb:
            for i in range(self.width):
                for sign in (-1,1):
                    suffixes.append(tuple(a+sign*(i==j) for j,a in enumerate(nearest)))
        for suffix in dict.fromkeys(suffixes):
            yield fixed + suffix


def strong_components(outgoing, incoming):
    """Kosaraju order and components for the explicitly acquired directed graph."""
    order = []
    seen = set()
    for start in range(len(outgoing)):
        if start in seen:
            continue
        seen.add(start)
        stack = [(start, iter(outgoing[start]))]
        while stack:
            u, successors = stack[-1]
            v = next(successors, None)
            if v is None:
                order.append(u)
                stack.pop()
            elif v not in seen:
                seen.add(v)
                stack.append((v, iter(outgoing[v])))
    labels = [-1]*len(outgoing)
    components = []
    for start in reversed(order):
        if labels[start] >= 0:
            continue
        label = len(components)
        members = []
        todo = [start]
        labels[start] = label
        while todo:
            u = todo.pop()
            members.append(u)
            for v in incoming[u]:
                if labels[v] == -1:
                    labels[v] = label
                    todo.append(v)
        components.append(members)
    return labels, components


def path_in_component(start, end, outgoing, labels):
    parent = {start:None}
    todo = deque([start])
    while end not in parent:
        u = todo.popleft()
        for v in outgoing[u]:
            if v not in parent and labels[start] == labels[v]:
                parent[v] = u
                todo.append(v)
    path = [end]
    while path[-1] != start:
        path.append(parent[path[-1]])
    return path[::-1]


def cycle_layer(candidates, projection, cap, perturb, stats, witnesses):
    vertices = sorted(candidates, key=lambda x:(x.ell,x.prefix))
    outgoing = [{} for _ in vertices]
    incoming = [{} for _ in vertices]
    bilateral = [set() for _ in vertices]
    impossible = set()
    strict = set()
    for i,x in enumerate(vertices):
        for j,z in enumerate(vertices):
            if i == j or not any(x.prefix) or not any(z.prefix):
                continue
            stats['pairs'] += 1
            for shift in projection.proposals(x,z,perturb):
                stats['comparators'] += 1
                result = projection.outcome(x,z,cap,shift,allow_weak=True)
                if result == 'empty':
                    impossible.add(i)
                elif result is not None:
                    outgoing[i].setdefault(j, shift)
                    incoming[j].setdefault(i, shift)
                    if result == 'dominated':
                        strict.add((i,j))
                    elif result == 'merged':
                        bilateral[i].add(j)
                        bilateral[j].add(i)
    labels, components = strong_components(outgoing,incoming)
    plain_labels, _ = strong_components(bilateral,bilateral)
    # A strictly improving edge inside a cycle forces the finite fiber empty.
    impossible.update(i for i,j in strict if labels[i] == labels[j])
    todo = list(impossible)
    while todo:
        for pred in incoming[todo.pop()]:
            if pred not in impossible:
                impossible.add(pred)
                todo.append(pred)
    bad_components = {labels[i] for i,_ in strict}
    retained, transitions = {}, {}
    stats['components'] = len(components)
    stats['arcs'] = sum(map(len,outgoing))
    dimension = len(projection.gram)
    for members in components:
        root = min(members)
        if root in impossible:
            stats['empty'] += len(members)
            continue
        if labels[root] in bad_components:
            stats['dominated'] += len(members)
            continue
        # Walk incoming arcs from the representative to find an outward
        # translation from every member to it. Absolute shifts telescope.
        shifts = {root:(0,)*dimension}
        todo = deque([root])
        while todo:
            target = todo.popleft()
            for source,step in incoming[target].items():
                if labels[source] == labels[root] and source not in shifts:
                    shifts[source] = tuple(a+b for a,b in zip(step,shifts[target]))
                    todo.append(source)
        assert len(shifts) == len(members)
        state = vertices[root]
        z = Record(state.prefix,state.projected,state.ell)
        retained[z.prefix] = z
        for i in sorted(members):
            x = vertices[i]
            shift = shifts[i]
            requires_cycle = plain_labels[i] != plain_labels[root]
            if requires_cycle and not witnesses:
                loop = (path_in_component(i,root,outgoing,labels) +
                        path_in_component(root,i,outgoing,labels)[1:])
                witnesses.append([
                    (vertices[u].prefix, vertices[v].prefix, outgoing[u][v][projection.depth:],
                     projection.outcome(vertices[u],vertices[v],cap,outgoing[u][v],allow_weak=True))
                    for u,v in zip(loop,loop[1:])
                ])
            edge = Edge(x.prefix,shift,z.size,x.size,requires_cycle)
            z.edges.append(edge)
            z.size += x.size
            transitions[x.prefix] = (z.prefix,edge)
            if i != root:
                stats['merged'] += 1
                stats['with_suffix_shift'] += any(shift[projection.depth:])
                stats['beyond_bilateral'] += requires_cycle
    return retained,transitions


class Shell:
    def __init__(self, basis, cap, perturb, cycles=False):
        n = len(basis)
        self.basis = basis
        self.n = n
        self.cap = cap
        self.basis_inverse_columns = transpose(matrix(fmpq_mat(basis).inv()))
        gram = matmul(basis, transpose(basis))
        project = [Projection(gram, i) for i in range(n+1)]
        self.layers = [{(): Record((), (0,)*n, F(0), 1)}]
        self.forward = [{}]
        self.work = []
        self.cycle_witnesses = []
        for depth in range(1, n+1):
            prev = project[depth-1]
            current = project[depth]
            stats = Counter()
            candidates = []
            for parent in self.layers[-1].values():
                center = -parent.projected[0]
                low, high = interval(center, (cap-parent.ell)/prev.diagonal)
                for digit in range(low, high+1):
                    prefix = parent.prefix+(digit,)
                    ell = parent.ell + prev.diagonal*(digit-center)**2
                    candidates.append(Record(prefix, current.projection(prefix), ell, parent.size))
            if cycles:
                retained, transitions = cycle_layer(candidates,current,cap,perturb,stats,
                                                    self.cycle_witnesses)
                stats.update(candidates=len(candidates), retained=len(retained))
                assert len(candidates) == sum(stats[k] for k in ('retained','empty','dominated','merged'))
                self.layers.append(retained)
                self.forward.append(transitions)
                self.work.append(stats)
                continue
            retained = {}
            transitions = {}
            for x in sorted(candidates, key=lambda item: (item.ell, item.prefix)):
                result = None
                for z in retained.values():
                    if any(x.prefix) != any(z.prefix):
                        continue
                    stats['pairs'] += 1
                    for shift in current.proposals(x,z,perturb):
                        stats['comparators'] += 1
                        result = current.outcome(x, z, cap, shift)
                        if result:
                            break
                    if result:
                        break
                if result in ('empty', 'dominated'):
                    stats[result] += 1
                    continue
                if result == 'merged':
                    stats['merged'] += 1
                    stats['with_suffix_shift'] += any(shift[depth:])
                else:
                    z = Record(x.prefix, x.projected, x.ell)
                    retained[z.prefix] = z
                    shift = (0,)*n
                edge = Edge(x.prefix, shift, z.size, x.size)
                z.edges.append(edge)
                transitions[x.prefix] = (z.prefix, edge)
                z.size += x.size
            stats.update(candidates=len(candidates), retained=len(retained))
            assert len(candidates) == sum(stats[k] for k in ('retained','empty','dominated','merged'))
            self.layers.append(retained)
            self.forward.append(transitions)
            self.work.append(stats)
        final = self.layers[-1]
        self.minimum = min(v.ell for key,v in final.items() if any(key))
        self.terminals = [v for key,v in final.items() if any(key) and v.ell == self.minimum]
        self.count = sum(v.size for v in self.terminals)

    def unrank(self, index):
        assert 0 <= index < self.count
        for state in self.terminals:
            if index < state.size:
                break
            index -= state.size
        coeffs = state.prefix
        for depth in range(self.n, 0, -1):
            edge = next(e for e in state.edges if e.rank_start <= index < e.rank_start+e.size)
            index -= edge.rank_start
            coeffs = tuple(a-b for a,b in zip(coeffs, edge.shift))
            assert coeffs[:depth] == edge.source
            state = self.layers[depth-1][edge.source[:-1]]
        assert index == 0
        return coeffs

    def rank(self, coeffs, path=None):
        index = 0
        for depth in range(1,self.n+1):
            rep, edge = self.forward[depth][coeffs[:depth]]
            if path is not None:
                path.append((rep, edge))
            assert index < edge.size
            index += edge.rank_start
            coeffs = tuple(a+b for a,b in zip(coeffs, edge.shift))
            assert coeffs[:depth] == rep
        for state in self.terminals:
            if state.prefix == coeffs:
                return index
            index += state.size
        raise ValueError('unrecognized terminal')

    def rank_word(self, word):
        coordinates = [dot(word, col) for col in self.basis_inverse_columns]
        if any(z.denominator != 1 for z in coordinates):
            raise ValueError('word outside lattice')
        return self.rank(tuple(map(int, coordinates)))


def audit(n, p, omega, perturb, cycles=False):
    seed = native_basis(n,p,omega)
    reduced = matmul(transpose(lll_basis(matmul(seed,transpose(seed)))),seed)
    cap = min(energy(row) for row in reduced)
    shell = Shell(reduced, cap, perturb, cycles)
    recovered = set()
    translated_winners = 0
    cycle_winners = 0
    earliest = None
    for index in range(shell.count):
        coeffs = shell.unrank(index)
        path = []
        assert shell.rank(coeffs, path) == index
        cycle_winners += any(edge.requires_cycle for _,edge in path)
        translated = [(i, rep, edge) for i,(rep,edge) in enumerate(path,1)
                      if any(edge.shift[i:])]
        if translated:
            translated_winners += 1
            depth, rep, edge = translated[0]
            if earliest is None or depth < earliest[0]:
                earliest = depth, edge.source, rep, edge.shift[depth:]
        word = physical(coeffs, reduced)
        assert shell.rank_word(word) == index
        assert energy(word) == shell.minimum and evaluate(word,omega,p) == 0
        recovered.add(word)
    assert len(recovered) == shell.count
    # Independent full lattice enumeration happens after all table decisions.
    full, nodes = ball(matmul(reduced,transpose(reduced)), (0,)*n, F(cap))
    words = [physical(coeffs, reduced) for coeffs in full if any(coeffs)]
    true = min(map(energy,words))
    assert true == shell.minimum and recovered == {w for w in words if energy(w)==true}
    print('native', (n,p,omega), 'cap', cap, 'minimum', true, 'count', shell.count)
    keys = ('candidates','retained','pairs','comparators','empty','dominated','merged','with_suffix_shift')
    if cycles:
        keys += ('arcs','components','beyond_bilateral')
    print('depth', *keys)
    for i,work in enumerate(shell.work,1):
        print(i, *(work[k] for k in keys))
    print('total', *(sum(work[k] for work in shell.work) for k in keys))
    print('winners using a nonzero suffix shift', translated_winners,
          'first used depth/source/representative/suffix shift', earliest)
    if cycles:
        print('winners using merges across complete bilateral components',cycle_winners)
        if shell.cycle_witnesses:
            witness = shell.cycle_witnesses[0]
            print('first cross-component closed walk, source/target/suffix shift/certificate',witness,
                  'extra comparator checks to display',len(witness))
    # The reference sphere fixes coordinates last-to-first. Reverse its basis
    # for the uncompressed node count in precisely the acquisition order.
    reversed_rows = reduced[::-1]
    reverse, same_order_nodes = ball(matmul(reversed_rows,transpose(reversed_rows)),
                                     (0,)*n, F(cap))
    assert set(full) == {coeffs[::-1] for coeffs in reverse}
    print('audit complete nodes', nodes, 'affordable nonzero words', len(words),
          'same-order uncompressed candidates', same_order_nodes-1)
    return shell


if __name__ == '__main__':
    opts = ArgumentParser(description=__doc__)
    opts.add_argument('--dimension', type=int, default=8)
    opts.add_argument('--prime', type=int, default=3217)
    opts.add_argument('--root', type=int, default=279)
    opts.add_argument('--neighbors', action='store_true', help='also try every +/-1 suffix edit')
    opts.add_argument('--cycles', action='store_true', help='price directed comparisons and merge strongly connected prefixes')
    args = opts.parse_args()
    audit(args.dimension,args.prime,args.root,args.neighbors,args.cycles)
