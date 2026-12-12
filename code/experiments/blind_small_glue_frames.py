"""Scrambled dyadic module. Discover and price orthogonal Gaussian lines at index at most two.

Finite control for BLIND_SMALL_GLUE_FRAMES.md. The dimension-four short-vector
decomposer here replaces the published general quantum decomposition algorithm.
"""
from collections import Counter
from itertools import product
from math import floor, isqrt, lcm

from sympy import Matrix, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form


def sphere(gram, shift, cap, work):
    """Enumerate integer z with q(z+shift)<=cap via exact reverse Gram--Schmidt."""
    d = len(shift)
    lower, diag = gram.LDLdecomposition(hermitian=False)
    z = [0]*d

    def visit(i, remaining):
        if i < 0:
            work['points'] += 1
            yield cap - remaining, tuple(z)
            return
        center = -shift[i] - sum(lower[j, i]*(z[j]+shift[j]) for j in range(i+1, d))
        radius = isqrt(floor(remaining / diag[i, i])) + 1
        for a in range(floor(center)-radius, floor(center)+radius+2):
            new = remaining - diag[i, i]*(a-center)**2
            if new >= 0:
                z[i] = a
                yield from visit(i-1, new)

    yield from visit(d-1, cap)


def components(gram, work):
    # Decomposing bounded generators into shorter orthogonal integer summands
    # keeps all intermediate vectors in this same finite ball.
    points = dict((v, q) for q, v in sphere(gram, [0]*4, max(gram.diagonal()), work) if q)
    atoms = []
    for v, q in sorted(points.items(), key=lambda item: item[1]):
        if any(cost < q and points.get(tuple(a-b for a,b in zip(v,u))) == q-cost
               for u, cost in points.items()):
            continue
        if next(x for x in v if x) > 0:
            atoms.append(Matrix(v))
    groups = []
    for v in atoms:
        connected = [g for g in groups if any((v.T*gram*w)[0] for w in g)]
        groups = [g for g in groups if not any(g is h for h in connected)]
        groups.append([v] + [w for g in connected for w in g])
    bases = [hermite_normal_form(Matrix.hstack(*g)) for g in groups]
    assert abs(Matrix.hstack(*bases).det()) == 1
    return bases


def view(a):
    return tuple(tuple(row) for row in a.T.rref()[0].tolist())


def candidate_neighbors(action):
    yield eye(4), [zeros(4,1)]
    for digits in product(range(2), repeat=4):
        if not any(digits):
            continue
        if any(x % 2 for x in Matrix([digits])*(action-eye(4))):
            continue
        j = digits.index(1)
        b = eye(4)
        for i in range(4):
            b[j,i] = 2 if i == j else -digits[i]
        yield b, [zeros(4, 1), eye(4)[:, j]]


def solve(gram, rotation):
    y = rotation**2
    work = Counter()
    cap = min(gram.diagonal())
    captures = {}
    for kernel, offsets in candidate_neighbors(y):
        work['modules'] += 1
        groups = components(kernel.T*gram*kernel, work)
        g = [kernel*c for c in groups]
        action = [next(j for j,b in enumerate(g) if view(y*a) == view(b)) for a in g]
        for bits in product(range(2), repeat=len(g)):
            if not bits[0] or all(bits) or any(bits[i] != bits[j] for i,j in enumerate(action)):
                continue
            u,v = [Matrix.hstack(*(a for a,flag in zip(g,bits) if flag == color)) for color in [1,0]]
            signature = tuple(sorted((view(u), view(v))))
            if signature in captures:
                continue
            w = u.row_join(v)
            assert u.T*gram*v == zeros(u.cols,v.cols)
            # Exact glue of the saturated original axes by projection modulo the input lattice.
            projector = w * Matrix.diag(*([1]*u.cols + [0]*v.cols)) * w.inv()
            denom = lcm(*(int(x.q) for x in projector))
            image = {(0,)*4}
            for j in range(4):
                col = list(denom*projector[:,j])
                image = {tuple((a+k*b)%denom for a,b in zip(z,col))
                         for z in image for k in range(denom)}
            assert len(image) <= 2
            cost = Counter()
            hits = set()
            best = cap+1
            for offset in offsets:
                c = list(w.inv()*offset)
                children = []
                for frame, shifts in [(u,c[:u.cols]),(v,c[u.cols:])]:
                    states = {}
                    for energy, z in sphere(frame.T*gram*frame, shifts, cap, cost):
                        physical = frame * Matrix([a+b for a,b in zip(z,shifts)])
                        key = any(physical)
                        if key not in states or energy < states[key][0]:
                            states[key] = energy,[physical]
                        elif energy == states[key][0]:
                            states[key][1].append(physical)
                    children.append(states)
                for a, left in children[0].items():
                    for b, right in children[1].items():
                        total = left[0]+right[0]
                        if not (a or b) or total > cap or total > best:
                            continue
                        if total < best:
                            hits.clear()
                            best = total
                        hits.update(tuple(x+y) for x in left[1] for y in right[1])
            assert all(all(v.is_Integer for v in p) for p in hits)
            work['child points'] += cost['points']
            captures[signature] = (best,hits,len(image))
    audit = Counter()
    original = [(q,v) for q,v in sphere(gram,[0]*4,cap,audit) if q]
    minimum = min(q for q,_ in original)
    shell = {v for q,v in original if q==minimum}
    assert captures and all(q==minimum and hits==shell and width==2 for q,hits,width in captures.values())
    print({'supplied cap from basis':int(cap), 'modules inspected':work['modules'],
           'points in exact decomposition controls':work['points'], 'different Gaussian splits':len(captures),
           'affine child points across all splits':work['child points'], 'original points audited':audit['points'],
           'minimum':int(minimum),'minimizers':len(shell)})


if __name__=='__main__':
    # Input generator only. The solver receives a rational Gram and an order-eight action.
    physical=Matrix([[2,1,1,1],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
    scramble=Matrix([[1,1,0,0],[0,1,-1,0],[0,0,1,1],[0,0,0,1]])
    b = physical*scramble
    j = Matrix([[0,0,0,-1],[0,0,1,0],[1,0,0,0],[0,1,0,0]])
    rotation = b.inv()*j*b
    assert all(v.is_Integer for v in rotation) and rotation**4 == -eye(4)
    solve(b.T*b,rotation)
