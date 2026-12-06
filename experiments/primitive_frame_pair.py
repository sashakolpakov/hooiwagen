"""Primitive paired reading frames and exact rank-two negacyclic compatibility.

Matrices act on columns. The public rank-two lattice is given by x+y in the
split ideal over 3217 and x+2y in the split ideal over 113, in ordinary metric.
"""

from fractions import Fraction
from itertools import combinations
from random import Random, SystemRandom

from flint import fmpq_mat, fmpz_mat

from folded_anchor_windows import evaluate, native_basis


def identity(d):
    return fmpz_mat([[int(i==j) for j in range(d)] for i in range(d)])


def blocks(rows):
    out=[]
    for row in rows:
        assert len({a.nrows() for a in row})==1
        out.extend([entry for a in row for entry in a.tolist()[i]]
                   for i in range(row[0].nrows()))
    return fmpz_mat(out)


def vstack(*matrices):
    return fmpz_mat([row for a in matrices for row in a.tolist()])


def integral(mat):
    assert all(x.denominator==1 for x in mat.entries())
    return fmpz_mat([[int(x) for x in row] for row in mat.tolist()])


def rotate(v):
    return (-v[-1],)+tuple(v[:-1])


def multiplication(poly):
    columns = [tuple(poly)]
    for _ in range(1,len(poly)):
        columns.append(rotate(columns[-1]))
    return fmpz_mat(columns).transpose()


def convolve(a,b):
    n=len(a)
    assert len(b)==n
    out=[0]*n
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            site=i+j
            out[site%n]+=(1 if site<n else -1)*x*y
    return tuple(out)


def add(a,b,sign=1):
    return tuple(x+sign*y for x,y in zip(a,b))


def neg(a):
    return tuple(-x for x in a)


def determinant2(matrix):
    (a,b),(c,d)=matrix
    return add(convolve(a,d),convolve(b,c),-1)


def times2(left,right):
    return [[add(convolve(row[0],right[0][j]),convolve(row[1],right[1][j]))
             for j in range(2)] for row in left]


def orbital_rows(seeds,dual_step,n):
    result=[]
    for seed in seeds:
        cur=fmpz_mat([seed])
        for _ in range(n):
            result.append(cur.tolist()[0])
            cur=cur*dual_step
        assert cur == -fmpz_mat([seed])
    return fmpz_mat(result)


def full_hnf_hull(*mats):
    return fmpz_mat([row for row in vstack(*mats).hnf().tolist() if any(row)])


def primitive_pair(A, dual_step, degree, rng=None, max_trials=None):
    """Complete any equivariant full-rank orbit frame in lattice coordinates.

    At fixed module rank r sample exactly r independent uniform row cosets per
    trial. The RNG supplies randrange. The optional trial cap is for replays.
    """
    rng=SystemRandom() if rng is None else rng
    d=A.nrows()
    if d!=A.ncols() or degree<1 or d%degree:
        raise ValueError("expected complete orbit blocks in a square matrix")
    r=d//degree
    first=[A.tolist()[i*degree] for i in range(r)]
    if orbital_rows(first,dual_step,degree)!=A:
        raise ValueError("input rows do not use the supplied signed-action convention")
    h=A.hnf()
    diag=[int(h[i,i]) for i in range(d)]
    if not all(v>0 for v in diag):
        raise ValueError("input frame must be nonsingular")
    inv=fmpq_mat(A).inv()
    trials=0
    indices=[]
    while max_trials is None or trials<max_trials:
        trials+=1
        # In upper row HNF, independent diagonal ranges are a full transversal.
        seeds=[[rng.randrange(v) for v in diag] for _ in range(r)]
        orbit=orbital_rows(seeds,dual_step,degree)
        generators=full_hnf_hull(A,orbit)
        index=abs(int(generators.det()))
        indices.append(index)
        if generators!=identity(d):
            continue
        centered=[]
        for seed in seeds:
            coordinates=fmpq_mat([seed])*inv
            shifts=[]
            for value in coordinates.entries():
                t=Fraction(str(value))+Fraction(1,2)
                shifts.append(t.numerator//t.denominator)
            row=fmpz_mat([seed])-fmpz_mat([shifts])*A
            centered.append(row.tolist()[0])
        C=orbital_rows(centered,dual_step,degree)
        C0=fmpq_mat(C)*inv
        assert all(2*abs(v)<=1 for v in C0.entries())
        B=(4*d)*A+C
        assert full_hnf_hull(A,B)==identity(d) and B.det()!=0
        return B,C0,indices,seeds
    raise RuntimeError("the replay trial budget was exhausted")


def rank_mod_two(mat):
    pivots={}
    for row in mat.tolist():
        bits=sum((int(x)%2)<<j for j,x in enumerate(row))
        while bits:
            j=bits.bit_length()-1
            if j not in pivots:
                pivots[j]=bits
                break
            bits^=pivots[j]
    return len(pivots)


def row_kernel(mat):
    h,transform=mat.hnf(transform=True)
    return fmpz_mat([r for r,test in zip(transform.tolist(),h.tolist()) if not any(test)])


def field_blocks(col,n):
    values=tuple(int(v) for v in col.entries())
    assert len(values)==2*n
    return values[:n],values[n:]


def field_columns(c1,c2):
    return ((c1[0],c2[0]),(c1[1],c2[1]))


def check_stride_family(n):
    """Read local equations from projections of the frame graph over Q."""
    stride = n // 2 - 1
    shift = multiplication([0, 1] + [0] * (n - 2))
    unit = identity(n)
    first = (n + 1) * unit - n * shift**stride
    second = first + unit
    assert abs(first.det()) == (n + 1)**n + n**n
    assert abs(second.det()) == (n + 2)**n + n**n
    graph_rows = vstack(first, second).tolist()

    def projection(slots):
        indices = list(slots) + [n + j for j in slots]
        return fmpz_mat([graph_rows[i] for i in indices]), indices

    # In the original order, even this long window has no rational equation.
    wide, _ = projection(range(stride))
    assert wide.rank() == 2 * stride

    # Try every odd stride. The graph alone supplies each local equation.
    found = []
    for step in range(1, n, 2):
        equations = []
        for j in range(n):
            local, indices = projection([j, (j + step) % n])
            for row in row_kernel(local).tolist():
                equation = [0] * (2 * n)
                for column, value in zip(indices, row):
                    equation[column] = value
                equations.append(equation)
        if equations and fmpz_mat(equations).rank() == n:
            found.append(step)
    assert stride in found
    print("degree", n, "ordinary full projection sites", stride,
          "complete two-site equation strides", found)


def run():
    n=8
    d=2*n
    I=identity(n)
    Z=0*I
    X=multiplication([0,1]+[0]*(n-2))
    J=blocks([[X,Z],[Z,X]])
    p1,w1,p2,w2=3217,279,113,35
    assert pow(w1,n,p1)==p1-1 and pow(w2,n,p2)==p2-1
    P1=fmpz_mat(native_basis(n,p1,w1)).transpose()
    P2=fmpz_mat(native_basis(n,p2,w2)).transpose()
    V=blocks([[2*I,-I],[-I,I]])*blocks([[P1,Z],[Z,P2]])
    assert abs(int(V.det()))==p1*p2
    for column in V.transpose().tolist():
        x,y=column[:n],column[n:]
        assert evaluate(add(x,y),w1,p1)==0 and evaluate(add(x,[2*q for q in y]),w2,p2)==0
    JL=integral(fmpq_mat(V).inv()*fmpq_mat(J*V))
    dual_step=integral(fmpq_mat(JL).inv())

    Aphys=2*blocks([[32*I+X,X**2],[I-X,32*I-X**3]])
    A=Aphys*V
    assert A*JL==J*A
    B,C0,indices,seeds=primitive_pair(A,dual_step,n,rng=Random(0),max_trials=256)
    assert B*JL==J*B
    determinant_A,determinant_B=abs(int(A.det())),abs(int(B.det()))
    assert min(determinant_A,determinant_B)>1
    physical_perturb=Aphys-64*identity(d)
    max_row=max(sum(map(abs,row)) for row in physical_perturb.tolist())
    max_col=max(sum(map(abs,row)) for row in physical_perturb.transpose().tolist())
    assert max_row*max_col<=6**2
    assert 2*max(abs(v) for v in C0.entries())<=1
    # A disappears modulo the dyadic prime; the augmentation quotient is two-
    # dimensional. One seed and all its rotations add at most one dimension.
    augment=vstack(A,dual_step-identity(d))
    assert rank_mod_two(augment)==d-2
    one=orbital_rows([seeds[0]],dual_step,n)
    single_index=abs(int(full_hnf_hull(A,one).det()))
    after=rank_mod_two(vstack(augment,one))
    assert after<=d-1 and single_index>1
    print("native checks",((p1,w1),(p2,w2)),"lattice index",abs(int(V.det())),
          "frame indices",determinant_A,determinant_B)
    print("randomized helper seed",0,"HNF trial indices",indices,
          "joint row index",abs(int(full_hnf_hull(A,B).det())),
          "largest centered coordinate",max(abs(v) for v in C0.entries()))
    print("dyadic generator quotient dimension",d-rank_mod_two(augment),
          "after one chosen row orbit",d-after,"one-row hull index",single_index)

    # Short rows of the physical lattice, including their chart coefficients.
    reduced,transform=V.transpose().lll(transform=True,delta=.99)
    order=sorted(range(d),key=lambda j:sum(v*v for v in reduced.tolist()[j]))
    pairs_tested=0
    for i,j in combinations(order,2):
        pairs_tested+=1
        coord=[fmpz_mat([transform.tolist()[k]]).transpose() for k in (i,j)]
        phys=[field_blocks(V*t,n) for t in coord]
        if any(determinant2(field_columns(*phys))):
            break
    else:
        raise AssertionError("LLL basis did not span the two field coordinates")
    As=field_columns(*(field_blocks(A*t,n) for t in coord))
    Bs=field_columns(*(field_blocks(B*t,n) for t in coord))
    delta=determinant2(As)
    assert any(delta) and any(determinant2(Bs))
    (aa,ab),(ac,ad)=As
    P=times2(Bs,((ad,neg(ab)),(neg(ac),aa)))
    g=multiplication(delta)
    residual=blocks([[-multiplication(P[0][0]),-multiplication(P[0][1]),g,Z],
                     [-multiplication(P[1][0]),-multiplication(P[1][1]),Z,g]])
    graph=vstack(A,B)
    assert not any((residual*graph).entries()) and residual.rank()==d
    ker=row_kernel(residual.transpose())
    assert ker.nrows()==d and ker.hnf()==graph.transpose().hnf()
    H=max(abs(v) for T in (As,Bs) for row in T for polynomial in row for v in polynomial)
    actual=max(abs(v) for polynomial in (delta,*P[0],*P[1]) for v in polynomial)
    assert actual<=2*n*H**2
    print("field-independent LLL columns",i,j,"pairs examined",pairs_tested,
          "physical squared energies",[sum(z*z for lane in c for z in lane) for c in phys])
    print("Delta",delta,"largest anchor coefficient",H,"largest syzygy coefficient",actual,
          "certified bound",2*n*H**2)
    print("literal residual shape",residual.nrows(),residual.ncols(),"rank",residual.rank(),
          "verified integer kernel rank",ker.nrows(),"equal to the full stacked frame columns")
    for degree in (8, 16, 32):
        check_stride_family(degree)


if __name__=="__main__":
    run()
