"""Read just one ordinary Gram and mark on stdin. All decomposition tests are exact."""
import ast
from fractions import Fraction
from itertools import product
import json
from math import lcm
import subprocess
import sys

from sympy import Matrix, ZZ, eye
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp


class Decline(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Decline(reason)


def gp_array(expr):
    rows = [" ,".join(str(x) for x in row) for row in expr.tolist()]
    return "["+";".join(rows)+"]"


def gp(script):
    cmd = subprocess.run(["gp","-fq"],input=script+"\nquit\n",capture_output=True,text=True,check=True)
    if cmd.stderr.strip():
        raise RuntimeError(cmd.stderr)
    return ast.literal_eval(cmd.stdout.strip())


def integral_gram(G):
    den=lcm(*(int(Fraction(x).denominator) for x in G))
    return G*den,den


def lll(G):
    H,_=integral_gram(G)
    return Matrix(gp(f'U=qflllgram({gp_array(H)});print(vector(matsize(U)[1],i,vector(matsize(U)[2],j,U[i,j])))'))


def shortest(G):
    H,den=integral_gram(G)
    val,vs=gp(f'R=qfminim({gp_array(H)});U=R[3];print([R[2],vector(matsize(U)[2],j,vector(matsize(U)[1],i,U[i,j]))])')
    return Fraction(val,den),[Matrix(v) for v in vs]


def as_vector(M):
    return M.reshape(M.rows*M.cols,1)


def coord_solver(C):
    # Invert only independent source rows. Verify all remaining rows per use.
    pivot=list(C.T.rref()[1])
    inverse=C[pivot,:].inv()
    def solve(v):
        x=inverse*v[pivot,:]
        return x if C*x==v else None
    return solve


def gram(basis, form):
    return Matrix(len(basis),len(basis),lambda i,j:form(basis[i],basis[j]))


def components(H):
    unseen=set(range(H.rows))
    blocks=[]
    while unseen:
        first=min(unseen)
        unseen.remove(first)
        block={first}
        queue=[first]
        while queue:
            i=queue.pop()
            adjacent={j for j in unseen if H[i,j]!=0}
            unseen-=adjacent
            block.update(adjacent)
            queue.extend(sorted(adjacent))
        blocks.append(sorted(block))
    return blocks


def solve(G,J,log):
    dim=G.rows
    n=2
    require(dim==4 and J**2==-eye(dim) and J.T*G*J==G,"not the declared marked dimension")
    Hinv=G.inv()
    def hs(A,B):
        return (Hinv*A.T*G*B).trace()/n
    units=[Matrix(dim,dim,lambda i,j:int(i==a and j==b)) for a in range(dim) for b in range(dim)]
    equations=Matrix.hstack(*(as_vector(U*J-J*U) for U in units))
    diagonal,left,right=smith_normal_decomp(equations,domain=ZZ)
    assert left*equations*right==diagonal and abs(right.det())==abs(left.det())==1
    central=right[:,diagonal.rank():]
    assert central.cols==8 and equations*central==Matrix.zeros(dim*dim,8)
    basis=[central[:,j].reshape(dim,dim) for j in range(central.cols)]
    H=gram(basis,hs)
    T=lll(H)
    assert abs(T.det())==1
    C=central*T
    mats=[C[:,j].reshape(dim,dim) for j in range(C.cols)]
    blocks=components(T.T*H*T)
    log["commutant_rank"]=C.cols
    log["ordinary_component_ranks"]=list(map(len,blocks))
    locate=coord_solver(C)
    permutations=[]
    for block in blocks:
        transformed=[locate(as_vector(J*mats[i])) for i in block]
        require(all(x is not None for x in transformed),"mark does not preserve commutant")
        used={i for x in transformed for i in range(C.cols) if x[i]}
        require(any(used==set(b) for b in blocks),"mark mixes discovered components")
        target=next(i for i,b in enumerate(blocks) if used==set(b))
        coords=Matrix.hstack(*transformed)[blocks[target],:]
        require(coords.rows==coords.cols and abs(coords.det())==1,"non-unimodular components")
        permutations.append(target)
    require(sorted(permutations)==list(range(len(blocks))),"components not permuted")
    log["mark_permutation"]=permutations
    orbits=[(j,k) for j,k in enumerate(permutations) if j<k and permutations[k]==j]
    require(2*len(orbits)==len(blocks),"not a union of two-component mark orbits")
    log["alignments_total"]=2**len(orbits)
    log["alignments_examined"]=0
    log["accepted_charts"]=0
    accepted=None
    for selection in product(*orbits):
        log["alignments_examined"]+=1
        chosen=[i for b in selection for i in blocks[b]]
        if len(chosen)!=4:
            continue
        order=[mats[i] for i in chosen]
        coordinates=coord_solver(C[:,chosen])
        if coordinates(as_vector(eye(dim))) is None:
            continue
        if any(coordinates(as_vector(a*b)) is None for a in order for b in order):
            continue
        if any(coordinates(as_vector(Hinv*a.T*G)) is None for a in order):
            continue
        # Kitaoka's E-type criterion applies to a true rank-two track order.
        # All trials must still produce the complete integral chart below.
        m,mini=shortest(gram(order,hs))
        operators=[sum((v[i]*order[i] for i in range(4)),Matrix.zeros(dim)) for v in mini]
        good=next((a for a in operators if a.rank()==2),None)
        if good is None:
            continue
        d,l,r=smith_normal_decomp(good,domain=ZZ)
        assert d==l*good*r and abs(l.det())==1
        U=l.inv()[:,:2]
        _,generators=shortest(U.T*G*U)
        u=U*generators[0]
        uc=coord_solver(U)
        ju=uc(J*u)
        if ju is None or abs(Matrix.hstack(uc(u),ju).det())!=1:
            continue
        F=hermite_normal_form(Matrix.hstack(*(a*u for a in order)))
        if F.cols!=2:
            continue
        P=Matrix.hstack(F[:,0],J*F[:,0],F[:,1],J*F[:,1])
        if abs(P.det())!=1:
            continue
        track=(P.T*G*P)[[0,2],[0,2]]
        if P.T*G*P!=Matrix([[track[i//2,j//2] if i%2==j%2 else 0
                               for j in range(dim)] for i in range(dim)]):
            continue
        assert P.inv()*J*P==Matrix.diag(Matrix([[0,-1],[1,0]]),Matrix([[0,-1],[1,0]]))
        grade,shorts=shortest(track)
        shell=set()
        for s in shorts:
            w=F*s
            for z in (w,-w,J*w,-J*w):
                assert (z.T*G*z)[0]==grade
                shell.add(tuple(map(int,z)))
        log["accepted_charts"]+=1
        answer={"track":[[str(t) for t in row] for row in track.tolist()],
                "chart_determinant":int(P.det()),"shortest_order_hs_squared":str(m),
                "minimum":str(grade),"shell":sorted(shell)}
        if accepted is None:
            accepted=answer
        else:
            assert accepted["shell"]==answer["shell"]
    require(accepted is not None,"no exact integral tensor chart for this decomposition")
    return accepted


if __name__=="__main__":
    data=json.load(sys.stdin)
    progress={}
    try:
        result=solve(Matrix(data["G"]),Matrix(data["J"]),progress)
        print(json.dumps({"status":"recovered","progress":progress,"result":result}))
    except Decline as exc:
        print(json.dumps({"status":"declined","reason":str(exc),"progress":progress}))
