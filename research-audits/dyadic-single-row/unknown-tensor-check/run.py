"""Single-run fixture and independent scoring harness; no chart passes to solver.py."""
import json
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess
import sys

from sympy import Matrix, eye, kronecker_product


def main():
    path=Path(__file__).resolve().parent
    basis=eye(4)
    for target,source,k in [(0,3,2),(2,0,-1),(1,2,3),(3,1,1),(0,1,-2),(2,3,2),(3,0,-1)]:
        basis[:,target]=basis[:,target]+k*basis[:,source]
    assert basis.det()==1
    native_gram=kronecker_product(Matrix([[4,1],[1,6]]),eye(2))
    native_mark=kronecker_product(eye(2),Matrix([[0,-1],[1,0]]))
    G=basis.T*native_gram*basis
    J=basis.inv()*native_mark*basis
    def as_json(M):
        return [[int(x) for x in row] for row in M.tolist()]
    payload=json.dumps({"G":as_json(G),"J":as_json(J)},sort_keys=True)
    print("public Gram and mark SHA256",sha256(payload.encode()).hexdigest(),flush=True)
    try:
        out=subprocess.run([sys.executable,str(path/"solver.py")],input=payload,
                           capture_output=True,text=True,timeout=45,check=True)
    except subprocess.TimeoutExpired:
        print("TIMEOUT at fixed 45-second limit; no retry")
        return
    print(out.stdout.rstrip())
    outcome=json.loads(out.stdout)
    if outcome["status"]!="recovered":
        print("No recovered chart to score; no retry.")
        return
    # Native coefficients outside this box cost >=12 since G_0 >=3 I,
    # while the first native axis costs 4.
    assert (native_gram-3*eye(4)).is_positive_definite
    scored={}
    for native in product(range(-1,2),repeat=4):
        v=Matrix(native)
        q=int((v.T*native_gram*v)[0])
        if q:
            scored[tuple(map(int,basis.inv()*v))]=q
    mu=min(scored.values())
    expected={w for w,q in scored.items() if q==mu}
    found={tuple(w) for w in outcome["result"]["shell"]}
    assert found==expected and int(outcome["result"]["minimum"])==mu
    print(f"PASS: independent native scoring agrees on squared minimum {mu} and all {len(found)} signed words.")
    print("Quantum orthogonal decomposition and a general component-recovery guarantee were outside this run.")


if __name__=="__main__":
    main()
