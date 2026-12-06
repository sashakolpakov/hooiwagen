"""Frobenius-minor readout for half-weight lines of a ternary subspace.

The selector returns at most two explicit points or one compact semilinear
fixed-point equation for a projective subline. Only the independent checks
expand that subline or enumerate all directions of F_81.
"""

from dataclasses import dataclass
from itertools import combinations
from random import Random

from flint import fmpz_mod_poly_ctx, fq_default_poly_ctx


F = 4
POLYS = fq_default_poly_ctx(modulus=fmpz_mod_poly_ctx(3)([1,1,1,1,1]),var="w")
K = POLYS.base_field()
Z, O, W = K(0), K(1), K([0,1])
ID = (O,Z,Z,O)
INF = None


def frob(a, exponent):
    return a**(3**(exponent % F))


def project(x,y):
    return INF if y.is_zero() else x/y


def apply(mat, point):
    a,b,c,d = mat
    return project(a,c) if point is INF else project(a*point+b,c*point+d)


def normalized(mat):
    pivot = next(v for v in mat if not v.is_zero())
    return tuple(v/pivot for v in mat)


def multiply(left,right):
    a,b,c,d = left
    e,f,g,h = right
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h


def inverse(mat):
    a,b,c,d = mat
    return normalized((d,-b,-c,a))


def fixes(h,point):
    mat,step = h
    return apply(mat,INF if point is INF else frob(point,step)) == point


def compose(left,right):
    mat,s = left
    other,t = right
    twist = tuple(frob(c,s) for c in other)
    return normalized(multiply(mat,twist)),(s+t)%F


def fixed_points(mat):
    a,b,c,d = mat
    equation = POLYS([-b,d-a,c])
    assert not equation.is_zero()
    points = [x for x,_ in equation.roots()]
    if c.is_zero():
        points.append(INF)
    return points


def nullspace(matrix, width):
    rows = [list(r) for r in matrix]
    pivots = []
    for i in range(width):
        j = len(pivots)
        k = next((k for k in range(j,len(rows)) if not rows[k][i].is_zero()),None)
        if k is None:
            continue
        rows[j],rows[k] = rows[k],rows[j]
        scale = rows[j][i]
        rows[j] = [c/scale for c in rows[j]]
        for k,r in enumerate(rows):
            if k != j and not r[i].is_zero():
                rows[k] = [a-r[i]*b for a,b in zip(r,rows[j],strict=True)]
        pivots.append(i)
    for i in range(width):
        if i not in pivots:
            out = [Z]*width
            out[i] = O
            for j,p in enumerate(pivots):
                out[p] = -rows[j][i]
            yield out


@dataclass
class Constraints:
    automorphisms: list
    finite: list
    nonzero_minors: int

    def matches(self, point):
        return (all(point in pair for pair in self.finite) and
                all(fixes(g,point) for g in self.automorphisms))

    def combine(self, other):
        return Constraints(self.automorphisms+other.automorphisms,
                           self.finite+other.finite,
                           self.nonzero_minors+other.nonzero_minors)


def derive(basis):
    w = len(basis)//2
    assert len(basis) == 2*w
    rows = [[frob(coord,i) for i in range(w+1) for coord in pair] for pair in basis]
    laws = list(nullspace(rows,2*(w+1)))
    constraints = Constraints([],[],0)
    for p,q in combinations(laws,2):
        for i,j in combinations(range(w+1),2):
            # Bihomogeneous 2x2 determinant at positions i and j.
            a,b,c,d = (frob(p[2*i+k]*q[2*j+l]-q[2*i+k]*p[2*j+l],-i)
                       for k in range(2) for l in range(2))
            if all(v.is_zero() for v in (a,b,c,d)):
                continue
            constraints.nonzero_minors += 1
            mat = (-b,-d,a,c)
            step = j-i
            if a*d != b*c:
                constraints.automorphisms.append((inverse(mat),step%F))
                continue
            # sigma^step(x)=M x or x in the kernel of rank-one M.
            row = (mat[0],mat[1]) if (mat[0],mat[1])!=(Z,Z) else (mat[2],mat[3])
            kernel = project(-row[1],row[0])
            image = project(mat[0],mat[2]) if (mat[0],mat[2])!=(Z,Z) else project(mat[1],mat[3])
            other = INF if image is INF else frob(image,-step)
            constraints.finite.append([kernel] if kernel==other else [kernel,other])
    return constraints,len(laws)


def solve(checks):
    if checks.finite:
        return "points",[x for x in checks.finite[0] if checks.matches(x)]
    # One representative per automorphism exponent. Distinct representatives
    # at the same exponent give an ordinary PGL2 discrepancy.
    seen = {0:(ID,0)}
    queue = [0]
    for step in queue:
        for g in checks.automorphisms:
            candidate,s = compose(g,seen[step])
            if s not in seen:
                seen[s] = candidate,s
                queue.append(s)
            elif candidate != seen[s][0]:
                diff = normalized(multiply(candidate,inverse(seen[s][0])))
                return "points",[x for x in fixed_points(diff) if checks.matches(x)]
    if len(seen) == 1:
        return "all",(ID,0)
    # This single semilinear equation represents a conjugate of the subline
    # over the field fixed by its field automorphism.
    return "subline",seen[min(s for s in seen if s)]


def scalar_rank(rows):
    rows = [list(map(int,r)) for r in rows]
    rank = 0
    for j in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(rank,len(rows)) if rows[i][j]%3),None)
        if pivot is None:
            continue
        rows[rank],rows[pivot] = rows[pivot],rows[rank]
        p = pow(rows[rank][j],-1,3)
        rows[rank] = [(p*a)%3 for a in rows[rank]]
        for i in range(rank+1,len(rows)):
            b = rows[i][j]
            rows[i] = [(v-b*x)%3 for v,x in zip(rows[i],rows[rank],strict=True)]
        rank += 1
    return rank


def coordinates(point):
    return [int(z) for x in point for z in x.to_list()]


def element(i):
    return K([(i//(3**j))%3 for j in range(F)])


def verify(basis, directions):
    assert scalar_rank(map(coordinates,basis)) == len(basis)
    checks,r = derive(basis)
    kind,data = solve(checks)
    if kind == "points":
        found = [s for s in directions if s in data]
    else:
        found = [s for s in directions if fixes(data,s)]
    direct = []
    for s in directions:
        images = [(v if s is INF else u-s*v).to_list() for u,v in basis]
        if len(basis)-scalar_rank(images) >= len(basis)//2:
            direct.append(s)
    assert found == direct
    return checks,kind,r,len(direct)


def transform(mat, points):
    a,b,c,d = mat
    return [(a*u+b*v,c*u+d*v) for u,v in points]


def random_space(dimension, rng):
    basis = []
    while len(basis)<dimension:
        new = basis+[(element(rng.randrange(81)),element(rng.randrange(81)))]
        if scalar_rank(map(coordinates,new)) == len(new):
            basis = new
    return basis


def main():
    directions = [INF]+[element(i) for i in range(81)]
    s = W+frob(W,2)
    assert frob(s,2)==s and frob(s,1)!=s
    square = [(O,Z),(s,Z),(Z,O),(Z,s)]
    transform1 = (O,W,W+O,O)
    assert transform1[0]*transform1[3] != transform1[1]*transform1[2]
    transform2 = multiply(transform1,(W,Z,Z,O))
    first,kind1,r1,size1 = verify(transform(transform1,square),directions)
    second,kind2,r2,size2 = verify(transform(transform2,square),directions)
    assert (kind1,kind2,size1,size2)==("subline","subline",10,10)
    kind,points = solve(first.combine(second))
    assert kind=="points" and len(points)==2
    assert all(x in points for x in (apply(transform1,INF),apply(transform1,Z)))
    print(f"Two transformed F9 sublines: {r1}/{r2} laws, "
          f"{first.nonzero_minors}/{second.nonzero_minors} nonzero minors, "
          f"{size1}/{size2} directions; joint ordinary discrepancy gives both transformed axes.")

    axis = [(W**j,Z) for j in range(F)]
    checks,kind,r,count = verify(axis,directions)
    assert r==3 and count==1
    entire = axis+[(Z,W**j) for j in range(F)]
    assert verify(entire,directions)[1:] == ("all",2,82)
    rng = Random(30317)
    counts = {}
    for dim in (2,4,6):
        for _ in range(25):
            _,_,_,n = verify(random_space(dim,rng),directions)
            counts[n] = counts.get(n,0)+1
    print(f"Three-law axis and whole field verified; 75 random spaces x 82 slopes "
          f"agreed with direct F3 ranks. Heavy-count frequencies {dict(sorted(counts.items()))}.")


if __name__ == "__main__":
    main()
