"""Synthesize and freeze four public Gram/action matrices before any decoding."""
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

from sympy import Matrix, diag, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form

HERE = Path(__file__).resolve().parent
PARAMS = (
    ("graph-odd", [(1,7)], (58,61,1,-1,2,1,0)),
    ("graph-even", [(1,10)], (62,59,-2,1,1,-2,1)),
    ("split-chain", [(3,0),(0,5)], (60,60,2,-2,2,0,1)),
    ("mixed-chain", [(5,10),(0,15)], (56,64,1,-1,0,2,1)),
)


def store(path, doc):
    path.write_text(json.dumps(doc, indent=2) + "\n")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def aslist(matrix):
    assert all(x.is_Integer for x in matrix)
    return [[int(x) for x in row] for row in matrix.tolist()]


def scramble(k):
    seed=f"gram-only-graph-acquisition-2026-12-06/v1/{k}"
    T=eye(8)
    for j in range(24):
        d=hashlib.sha256(f"{seed}/{j}".encode()).digest()
        i=d[0]%8
        l=(i+1+d[1]%7)%8
        if j%6==0:
            T.col_swap(i,l)
        else:
            T[:,i]+=(-1 if d[2]&1 else 1)*T[:,l]
    assert abs(T.det())==1
    return seed,T


def build(k):
    kind,gens,coefs=PARAMS[k]
    n=4
    S=zeros(n)
    for i in range(n-1):
        S[i+1,i]=1
    S[0,n-1]=-1
    J0=diag(S,S)
    extra=[]
    for x,y in gens:
        v=Matrix([((mask>>j)&1) for mask in (x,y) for j in range(n)])
        extra += [(J0**j)*v for j in range(n)]
    B0=hermite_normal_form(Matrix.hstack(2*eye(8),*extra))
    seed,T=scramble(k)
    B=B0*T
    D0,D1,a,b,d,e,f=coefs
    C=d*eye(n)+e*S+f*S**2
    H=Matrix.vstack(Matrix.hstack(D0*eye(n)+a*(S+S.T),C),
                    Matrix.hstack(C.T,D1*eye(n)+b*(S+S.T)))
    radii=[sum(abs(H[i,j]) for j in range(8) if j!=i) for i in range(8)]
    lower=min(H[i,i]-radii[i] for i in range(8))
    upper=max(H[i,i]+radii[i] for i in range(8))
    assert lower>=50 and upper<=70 and H==H.T and J0.T*H*J0==H and H!=60*eye(8)
    assert all(v.is_Integer for v in 2*B.inv())
    G=B.T*H*B
    J=B.inv()*J0*B
    assert J**4==-eye(8) and J.T*G*J==G
    ident=f"case-{k+1}"
    pub={"id":ident,"gram":aslist(G),"action":aslist(J)}
    private={"id":ident,"code_type":kind,"generators_binary_masks":gens,"scramble_seed":seed,
        "native_H":aslist(H),"B":aslist(B),"G0":aslist(B.T*B),"index_Z8_over_I":int(abs(B.det())),
        "spectral_enclosure_from_Gershgorin":[int(lower),int(upper)]}
    return pub,private


def freeze():
    names=("public.json","verification-only.json","protocol.json","manifest.json")
    if any((HERE/s).exists() for s in names):
        raise FileExistsError("Refusing to alter prior freeze")
    pubs,private=zip(*(build(k) for k in range(4)))
    store(HERE/names[0],pubs)
    store(HERE/names[1],private)
    store(HERE/names[2],{
        "purpose":"Finite classical surrogate for input-only graph acquisition. Fixed n=4, module rank=2 and both rails 2Z^8 <= I <= Z^8. Four synthetic cases; no ensemble coverage or quantum acquisition claim.",
        "case_menu":"Graphs over F2[X]/((X+1)^4) with slopes 1+X+X^2 and X+X^3; direct (pi,0),(0,pi^2) and coupled (pi^2,X*pi^2),(0,pi^3) cases. The two latter residue codes have binary dimensions 5 and 3, hence are nonfree over this residue ring; no nonfree O_K assertion. Each basis receives 24 SHA-defined column operations.",
        "selector_input":"Only the two integer matrices G,J in each public record enter GP. No basis B, held-out G0, native H or code generators enter selector. Parameters p=2, s=60, rho=49/50, pair cap=9/50 constant for all inputs.",
        "algorithm":"Exact centered ellipsoid list on [[G/(ps),-rho I],[-rho I,ps G^-1]], including signs and zero. qflllgram and exact rational LDL; visit all leaves, no cap changes. Lexicographic ordering of all pair points then greedily take first 8 independent first-block columns U (1-based); use matching columns Z for G0=2 Z U^-1. Verify full pair span rank 8, integrality, symmetry, positive definiteness, J-isometry and graph relation for every point. Unknown or unsuccessful trials retained.",
        "work":"One cold GP invocation serially per case; 256 MiB PARI stack (GP 256M), 30 wall seconds hard timeout per case including GP start and output. Retain status, wall time, search nodes incl root/leaves, dead ends, all exact points and prices, number of attempted columns, selected indices, both ranks and every induced relation. No retries. Open held-out verifier only after all four public GP calls.",
        "references":"Verify against frozen B^t B; independently check every recorded pair and every native doubled coordinate axis. Classical exact ball list substitutes for a canonical-filtration acquisition call; it does not measure its complexity.",
    })
    gp=Path(shutil.which("gp")).resolve()
    sources=[HERE/x for x in ("fixture.py","selector.gp","run.py",*names[:3])]
    store(HERE/names[3],{"sha256":{x.name:sha(x) for x in sources},"gp_executable":str(gp),"gp_sha256":sha(gp),
        "gp_version":subprocess.run([gp,"--version"],text=True,capture_output=True,check=True).stderr.strip()})


if __name__=="__main__":
    freeze()
