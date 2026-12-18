"""Prepare the readback-pinned stock-free original 54/81/65 cursor proof."""

from hashlib import sha256
import json
from pathlib import Path
from sys import path
from time import monotonic, process_time

from flint import fmpz_mat


DEST = Path(__file__).resolve().parent
ROOT = DEST.parents[4]
PUB = ROOT/"hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt"
OLD = DEST.parents[1]
SRC = OLD/"fresh-rank54-seeds-64-67/results/54-81-65"
FRAME = "ceb770175156d48805bb0e2a5ebe9d7645f82ee1c45ecbb82bd8a4422a926397"
FIXTURE = "9f4d04d70daf7eb765088c96410a4c9b105692ef7ce1b09d4482da7d10a3e24c"
ACQUISITION = "7e098b0e7c3b3996c4aa72b259373a7192147372b6c417e680adad0e9a5c4a8c"
QUOTA = 1_000_000_000
CAP = 3380784
ORDER = b"closed-ball-nearest-plus-minus-v1\n"
path[:0] = [str(PUB),str(PUB/"submissions")]
from public_forms import lower_form, verify_small_search_range
from verification import Basis, wire_bytes, parse_vector


def digest(wire):
    return sha256(wire).hexdigest()


def write_lines(rows):
    return ("".join(" ".join(map(str,r))+"\n" for r in rows)).encode()


def main():
    start,wall=process_time(),monotonic()
    receipt=(SRC/"result.json").read_bytes()
    assert digest(receipt)==ACQUISITION
    details=json.loads(receipt)
    assert details["basis_source"]=="cold HNF" and details["support"]==54
    assert details["input_sha256"]==FIXTURE and (details["rank"],details["index"],details["seed"])==(54,81,65)
    stage=next(s for s in details["halls"]["svp"]["stages"] if s["width"]==42)
    assert stage["status"]==0 and stage["terminal_basis_sha256"]==FRAME
    witness=details["halls"]["svp"]["qualifier"]
    assert witness["q"]==CAP and witness["t0"]==-445
    basis=(SRC/"svp/width-42/terminal.basis").read_bytes()
    assert digest(basis)==FRAME
    literal=wire_bytes(PUB/"submissions/inputs"/(FIXTURE+".hnf.gz"))
    assert digest(literal)==FIXTURE
    original=Basis.read(literal)
    saved=path_vector=PUB/"submissions/vectors/81-65/3380784-64a0fe82a6e512c1.txt"
    assert parse_vector(saved.read_text())==witness["word"]
    assert original.verify(witness["word"],CAP)==(CAP,witness["t0"])
    rows=[list(map(int,r.split())) for r in basis.splitlines()]
    assert len(rows)==54 and all(len(row)==54 for row in rows)
    B=fmpz_mat(rows)
    assert abs(B.det())==original.column[0]
    for row in rows:
        original.verify(row)
    G=B*B.transpose()
    scale,w,A=lower_form(G)
    verify_small_search_range(CAP,scale,w,A)
    L=fmpz_mat(A)
    D=fmpz_mat([[v*wi for v in row] for row,wi in zip(A,w)])
    residual=scale**2*G-L.transpose()*D
    p,lower,diagonal,upper=residual.fflu()
    assert p.is_one() and lower.transpose()==upper
    assert all(lower[i,i]>0 and diagonal[i,i]==lower[i,i]*(lower[i-1,i-1] if i else 1)
               for i in range(54))
    rest=[w,*[row[i:] for i,row in enumerate(A)]]
    definition=ORDER+write_lines([[54,scale,CAP,0],*rest])
    descriptor=write_lines([[54,scale,CAP,QUOTA],*rest])
    cursor=b"0\n-1\n"
    (DEST/"literal.hnf").write_bytes(literal)
    (DEST/"basis.txt").write_bytes(basis)
    (DEST/"worker-input.txt").write_bytes(descriptor)
    (DEST/"cursor.txt").write_bytes(cursor)
    code=(OLD/"closed-ball-resume-design/closed_ball_resumable.cpp").read_bytes()
    assert digest(code)=="ea033bfbaa587cacfd8be1d2b11f242c5196699af4ffd9de5446beb2d00336e9"
    (DEST/"closed_ball_resumable.cpp").write_bytes(code)
    report=dict(fixture=[54,81,65],hnf_sha256=FIXTURE,source_receipt_sha256=ACQUISITION,
                basis_sha256=FRAME,original_row_memberships=54,determinant_equals_original=True,
                determinant=str(original.column[0]),lower_form_positive_by_independent_fflu=True,
                range_safe=True,verified_known_signed_witness_q=CAP,witness_t0=witness["t0"],
                known_witness_file_sha256=digest(path_vector.read_bytes()),
                cap=CAP,visit_limit=QUOTA,geometry_sha256=digest(definition),
                descriptor_sha256=digest(descriptor),cursor_sha256=digest(cursor),
                native_source_sha256=digest(code),
                acquisition_cpu=details["total_cpu"],acquisition_wall=details["total_wall"],
                arithmetic_cpu=process_time()-start,arithmetic_wall=monotonic()-wall)
    (DEST/"preflight.json").write_text(json.dumps(report,indent=2)+"\n")
    print("pinned",report["descriptor_sha256"],report["geometry_sha256"],flush=True)


if __name__=="__main__":
    main()
