"""Freeze one full-ball cursor using the ranking's checked Hooiwagen frame."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DARMSTADT = ROOT / "hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt"
DESIGN = HERE.parent / "closed-ball-resume-design"
SUB = DARMSTADT / "submissions"
sys.path[:0] = [str(DARMSTADT),str(SUB),str(DESIGN)]
from public_forms import lower_form, verify_small_search_range
from reference import Geometry
from verification import Basis, parse_vector, wire_bytes

QUOTA = 2_000_000_000
WALL_ALLOWANCE = 175
FORECAST_LIMIT = 1_300_000_000
FIXTURE = json.loads((HERE / "priced.json").read_bytes())["records"][0]["fixture"]
SOURCE_SHA = "ea033bfbaa587cacfd8be1d2b11f242c5196699af4ffd9de5446beb2d00336e9"


def digest(raw):
    return sha256(raw).hexdigest()


def main():
    priced = json.loads((HERE / "priced.json").read_bytes())
    record = priced["records"][0]
    assert record["fixture"] == FIXTURE
    case = HERE / ("-".join(map(str,FIXTURE)))
    case.mkdir(exist_ok=True)
    selected = record["frames"][0]
    assert selected["suffix_volume_proxy"] <= FORECAST_LIMIT
    hnf = wire_bytes(SUB / record["organizer_file"])
    original = Basis.read(hnf)
    assert original.sha == record["hnf_sha256"]
    assert [original.rank,original.index,original.seed] == FIXTURE
    word_raw = (SUB / record["witness_file"]).read_bytes()
    word = parse_vector(word_raw.decode())
    q,t0 = original.verify(word)
    assert (q,t0) == (record["q"],record["witness_t0"])
    paid_source = (ROOT / record["acquisition"]).read_bytes()
    assert digest(paid_source) == record["signed_acquisition_sha256"]
    receipt=json.loads(paid_source)
    assert receipt["organizer_svp_q_max"]==record["organizer_svp_q_max"] < q
    acquired = [item for hall in receipt["halls"].values() for item in hall.values()
                if isinstance(item,dict) and item.get("word") in (word,[-x for x in word])]
    assert acquired and all(item["q"]==q for item in acquired)
    assert (receipt["basis_source"],receipt["support"]) == ("cold HNF",original.rank)
    raw = (ROOT / selected["frame"]).read_bytes()
    assert digest(raw) == selected["frame_sha256"]
    rows = [list(map(int,line.split())) for line in raw.splitlines()]
    n = original.rank
    assert len(rows) == n and all(len(row) == n for row in rows)
    basis = fmpz_mat(rows)
    assert abs(basis.det()) == original.column[0]
    for row in rows:
        original.verify(row)
    scale,weights,triangle = lower_form(basis*basis.transpose())
    assert weights == selected["weights"] and scale == selected["scale"]
    verify_small_search_range(q,scale,weights,triangle)
    geometry = Geometry(scale,q,tuple(weights),tuple(tuple(row[i:]) for i,row in enumerate(triangle)))
    (case/"literal.hnf").write_bytes(hnf)
    (case/"basis.txt").write_bytes(raw)
    (case/"witness.txt").write_bytes(word_raw)
    (case/"paid-result.json").write_bytes(paid_source)
    (case/"worker-input.txt").write_bytes(geometry.wire(QUOTA))
    (case/"cursor.txt").write_bytes(b"0\n-1\n")
    code = (DESIGN/"closed_ball_resumable.cpp").read_bytes()
    assert digest(code)==SOURCE_SHA
    (case/"closed_ball_resumable.cpp").write_bytes(code)
    launcher = HERE.parent/"certified-opportunity-analysis/pilot-54-81-65/run_one.sh"
    text=launcher.read_text()
    assert text.count("145s ./worker")==1
    (case/"run_one.sh").write_text(text.replace("145s ./worker",f"{WALL_ALLOWANCE}s ./worker"))
    proof = dict(fixture=FIXTURE,hnf_sha256=original.sha,cap=q,visit_limit=QUOTA,
                 wall_allowance=WALL_ALLOWANCE,organizer_svp_q_max=record["organizer_svp_q_max"],witness_t0=t0,witness_sha256=digest(word_raw),
                 basis_sha256=digest(raw),original_row_memberships=n,verified_determinant_equals_hnf=True,
                 source_receipt_sha256=digest(paid_source),geometry_sha256=geometry.digest(),
                 native_source_sha256=SOURCE_SHA,descriptor_sha256=digest(geometry.wire(QUOTA)),
                 cursor_sha256=digest(b"0\n-1\n"),prices_sha256=digest((HERE/"priced.json").read_bytes()),
                 volume_proxy=selected["suffix_volume_proxy"],
                 rigorous_antipodal_visit_upper=selected["rigorous_antipodal_visit_upper"],
                 separately_paid_acquisition_cpu=receipt["total_cpu"],
                 separately_paid_acquisition_wall=receipt["total_wall"])
    (case/"preflight.json").write_text(json.dumps(proof,indent=2)+"\n")
    files=sorted(p for p in case.iterdir() if p.name != "INPUT-SHA256SUMS" and p.is_file())
    (case/"INPUT-SHA256SUMS").write_text("".join(f"{digest(p.read_bytes())}  {p.name}\n" for p in files))
    print(json.dumps(proof,indent=2))


if __name__ == "__main__":
    main()
