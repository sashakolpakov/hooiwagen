"""Recover the bounded native graph of a tight frame and the coefficient frame at one 3-adic place."""

from collections import Counter
from fractions import Fraction
from math import isqrt, lcm

from flint import fmpq_mat, fmpz_mat, nmod_poly

from bounded_overlap_diamonds import frame_bounds
from exact_svp import ldl
from folded_anchor_windows import energy, evaluate, integer_rows
from native_failed_response import ball
from native_full_lane_join import kernel_incumbent, matmul, transpose
from rational_tight_orbit_frame import construct_frame


def ident(n, scalar=1):
    return [[scalar*int(i==j) for j in range(n)] for i in range(n)]


def orbit(row):
    rows=[tuple(row)]
    for _ in row[1:]:
        v=rows[-1]
        rows.append((-v[-1],)+v[:-1])
    return rows


def integer(mat):
    assert all(z.denominator==1 for z in mat.entries())
    return fmpz_mat([[int(z) for z in row] for row in mat.tolist()])


def row_kernel(mat):
    h,u=mat.hnf(transform=True)
    return [row for row, val in zip(u.tolist(),h.tolist()) if not any(val)]


def local_place(bound):
    # X^8+1=(X^4+c X²-1)(X^4-c X²-1) modulo 3^t when c²=-2.
    f = nmod_poly([2,0,1,0,1],3)
    assert f.factor()[1] == [(f,1)]
    mod,c,t=3,1,1
    while mod<=bound:
        c=next(k for k in (c,c+mod,c+2*mod) if (k*k+2)%(3*mod)==0)
        mod*=3
        t+=1
    residues=[[1,0,0,0]]
    for _ in range(8):
        a,b,e,d=residues[-1]
        residues.append([d%mod,a%mod,(b-c*d)%mod,e%mod])
    assert residues[-1]==[mod-1,0,0,0] and (c*c+2)%mod==0
    return mod,t,c,fmpz_mat(residues[:-1])


def image_basis(rows,mod):
    h=fmpz_mat(rows+ident(4,mod)).hnf()
    return fmpz_mat([v for v in h.tolist() if any(v)])


def image_size(rows,mod):
    return mod**4//int(image_basis(rows,mod).det())


def local_label(part,columns,mod):
    return tuple(sum(a*b for a,b in zip(part,col))%mod for col in zip(*columns))


def small_local_sets(columns,k,cap_y,cap_z,mod,other):
    # Exact bounded prefix labels through two sites. The suffix HNF membership
    # leaves the entire suffix unrestricted except for its local module.
    book=set()
    count=0
    qa,qb=isqrt(cap_y),isqrt(cap_z)
    def visit(payload,gy,gz):
        nonlocal count
        if len(payload)==2*k:
            count+=1
            book.add(local_label(payload,columns,mod))
            return
        if len(payload)%2==0:
            r=isqrt(cap_y-gy)
            for v in range(-r,r+1):
                visit(payload+(v,),gy+v*v,gz)
        else:
            r=isqrt(cap_z-gz)
            for v in range(-r,r+1):
                visit(payload+(v,),gy,gz+v*v)
    # No high-width DP is opened.
    assert (2*qa+1)**k*(2*qb+1)**k<=30000
    visit((),0,0)
    inv=fmpq_mat(image_basis(other,mod)).inv()
    den=lcm(*(int(q.denominator) for q in inv.entries()))
    checks=integer(den*inv).tolist()
    passing={v for v in book if all(sum(x*y for x,y in zip(v,col))%den==0
                                    for col in zip(*checks))}
    return count,len(book),len(passing)


def run():
    n,p,omega=8,3217,279
    cap,input_basis,values,cert=construct_frame(n,p,omega)
    print(cert)
    image=integer(values)
    basis=integer_rows(input_basis)
    _,upper,tests=frame_bounds(basis,integer_rows(image))
    cap_y=int(upper*cap)
    cov=abs(int(image.det()))
    # Rows are variables throughout. Thus y=zR and z both transform by J.
    frame=fmpq_mat(input_basis).inv()*fmpq_mat(image)
    shift=fmpq_mat(orbit([0,1,0,0,0,0,0,0]))
    assert frame*shift==shift*frame
    anchor=tuple(kernel_incumbent(p,[pow(omega,j,p) for j in range(n)]))
    a=tuple(integer(fmpq_mat([anchor])*frame).tolist()[0])
    b=anchor
    assert any(a) and any(b)
    # az-by, with y before z in the 16 integer variables.
    check=fmpz_mat([[-v for v in row] for row in orbit(b)]+orbit(a))
    graph=fmpz_mat([i+r for i,r in zip(image.tolist(),input_basis.tolist())])
    assert not any((graph*check).entries()) and check.rank()==n
    h=graph.transpose().hnf()
    assert [v for v in h.tolist() if any(v)]==ident(n)
    assert fmpz_mat(row_kernel(check)).hnf()==graph.hnf()
    print("HNF saturation verified; tight image index",cov,"SPD tests",tests,
          "anchor",b,"its tight readings",a,"physical and tight squared caps",cap,cap_y)

    # For d=az-by, |Norm(d)| <= ||d||_2^8 by Parseval and AM-GM.
    # ||d||_2 <= ||a||_1 sqrt(cap)+||b||_1 sqrt(cap_y) by convolution.
    # This integer bound also admits every prefix of either independent ball.
    bound=2*(sum(map(abs,a))**2*cap+sum(map(abs,b))**2*cap_y)
    mod,t,c,reduce=local_place(bound)
    cols=(check*reduce).tolist()
    print("squared residual bound",bound,"one place residue degree",4,
          "precision",t,"base modulus",mod,"c",c,"local ring size",mod**4)
    interleaved=[cols[j+lane*n] for j in range(n) for lane in (0,1)]
    all_size=image_size(interleaved,mod)
    raw_widths=[]
    for k in range(n+1):
        lo,hi=interleaved[:2*k],interleaved[2*k:]
        raw_widths.append(image_size(lo,mod)*image_size(hi,mod)//all_size)
    print("unbounded subgroup intersection widths by site",raw_widths)
    for k in (1,2):
        print("actual affordable prefix",k,"tuples, local keys, suffix-coset-compatible keys",
              small_local_sets(interleaved[:2*k],k,cap_y,cap,mod,interleaved[2*k:]))

    # Pull back the LOCAL equality on sixteen independent integral variables.
    # No prime check or original basis is used in the kernel, LLL or search.
    aug=fmpz_mat(cols+ident(4,-mod))
    lattice=fmpz_mat([r[:2*n] for r in row_kernel(aug)])
    assert lattice.nrows()==2*n and abs(int(lattice.det()))==all_size
    scale=2
    gram_scale=fmpz_mat(ident(2*n))
    for j in range(n,2*n):
        gram_scale[j,j]=scale
    weighted=(lattice*gram_scale).lll(delta=.99)
    rows=integer_rows(weighted)
    gram=matmul(rows,transpose(rows))
    _,diagonal=ldl(gram)
    combined=cap_y+scale**2*cap
    rank=2*n
    while rank and diagonal[rank-1]>combined:
        rank-=1
    prefix_rows=rows[:rank]
    # This fixture recovers the full saturated rational equality on the kept
    # prefix. Check that fact independently of the subsequent bounded search.
    prefix_original=fmpz_mat([r[:n]+[z//scale for z in r[n:]] for r in prefix_rows])
    assert all(v%scale==0 for r in prefix_rows for v in r[n:])
    assert prefix_original.hnf()==graph.hnf()
    real_gram=matmul(prefix_rows,transpose(prefix_rows))
    # A deterministic upper bound on sphere nodes before the solve.
    total_bound=product_bound=1
    for d in reversed(diagonal[:rank]):
        q=Fraction(4*combined,d)
        product_bound*=1+isqrt(q.numerator//q.denominator)
        total_bound+=product_bound
    assert total_bound<=1000000
    coefs,nodes=ball(real_gram,(0,)*rank,Fraction(combined))
    assert nodes<=total_bound
    source={}
    grade=Counter()
    residual_false=0
    for coord in coefs:
        w=tuple(sum(v*r[i] for v,r in zip(coord,prefix_rows)) for i in range(2*n))
        y=w[:n]
        assert all(v%scale==0 for v in w[n:])
        z=tuple(v//scale for v in w[n:])
        eq=fmpz_mat([y+z])*check
        if any(eq.entries()):
            residual_false+=1
        if energy(y)>cap_y or energy(z)>cap or not any(z):
            continue
        assert not any(eq.entries())
        assert z not in source
        source[z]=y
        grade[energy(z)]+=1
    assert source
    print("local kernel index",all_size,"weighted squared cap",combined,
          "active GS prefix generates full native graph at rank",rank,"discarded GS squares floor",
          [int(q) for q in diagonal[rank:]],"preflight node bound",total_bound,
          "sphere nodes",nodes,"joint weighted points",len(coefs),
          "outside-true-relation before separate caps",residual_false)
    # Distinct attained middle keys, measured after the paid joint local solve.
    joint=[tuple(v for j in range(n) for v in (y[j],z[j])) for z,y in source.items()]
    attained=[len({local_label(w[:2*k],interleaved[:2*k],mod) if k else (0,)*4 for w in joint})
              for k in range(n+1)]
    physical=tuple(sorted(source))
    inverse={z:j for j,z in enumerate(physical)}
    assert all(inverse[z]==j for j,z in enumerate(physical))
    print("distinct nonzero-path supported local cut widths by site",attained,
          "original uniform cap-state energy counts",dict(sorted(grade.items())))
    # The original prime appears only in preprocessing above and the following
    # independent check, never inside the 3-adic predicate or its price.
    ambient,audit=ball(ident(n),(0,)*n,Fraction(cap))
    native={v for v in ambient if any(v) and evaluate(v,omega,p)==0}
    assert native==set(source)
    for z,y in source.items():
        assert tuple(integer(fmpq_mat([z])*frame).tolist()[0])==y
    print("independent native sphere nodes",audit,"matching nonzero outputs",len(native),
          "ground mass",Fraction(grade[min(grade)],len(source)))


if __name__=="__main__":
    run()
