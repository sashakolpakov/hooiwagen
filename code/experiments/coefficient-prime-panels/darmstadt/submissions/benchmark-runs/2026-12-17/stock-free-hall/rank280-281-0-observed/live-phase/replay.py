"""Recompile and check the first exact phase on the archived rank-280 frame."""
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz_mat

home = Path(__file__).resolve().parent
campaign = home.parents[1]
sys.path.insert(0, str(campaign.parents[2]))
from verification import Basis, cyclotomic


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    plan = json.loads((home/"plan.json").read_bytes())
    expected = json.loads((home/"result.json").read_bytes())
    provenance = json.loads((home.parent/"provenance.json").read_bytes())
    old_plan = (home.parent/"native-plan.json").read_bytes()
    assert sha(old_plan) == plan["frozen_observer_plan"]
    previous = provenance["ancestry"][-1]
    assert previous["key"] == Path(previous["key"]).name
    frame = gzip.decompress((campaign/(previous["key"]+".basis.gz")).read_bytes())
    assert sha(frame) == previous["basis_sha"]
    fixture = plan["hnf_sha"]
    original = Basis.read(gzip.decompress((campaign.parents[2]/"inputs"/(fixture+".hnf.gz")).read_bytes()))
    assert original.sha == fixture
    assert cyclotomic(original.index) == (1,)*original.index
    params = plan["parameters"]
    assert params[:-1] == json.loads(old_plan)["parameters"] and params[-1] == original.index
    header = " ".join(map(str, params)).encode()
    payload = header+b"\n"+frame
    assert sha(payload) == plan["native_input_sha"]
    assert sha(header.rsplit(b" ",1)[0]+b"\n"+frame) == plan["repeated_wire_sha"]
    source = home/"observer.cpp"
    assert sha(source.read_bytes()) == plan["worker_code_sha"]
    assert sha((campaign/"gram_fast.cpp").read_bytes()) == plan["projector_sha"]
    archived = gzip.decompress((home/"trace.log.gz").read_bytes())
    assert sha(archived) == expected["trace_sha"]
    with TemporaryDirectory(prefix="hooiwagen-phase-") as tmp:
        output = Path(tmp)
        binary = output/"observer"
        subprocess.run(["c++","-O3","-std=c++17","-I",str(campaign),str(source),"-o",str(binary)],
                       check=True,timeout=60)
        completed = subprocess.run([str(binary),str(output)],input=payload,capture_output=True,
                                   check=True,timeout=plan["allowed_wall"])
        snapshot = (output/"best-phase-approx.basis").read_bytes()
        assert sha(snapshot) == expected["basis_sha"]
    events = [row.split() for row in completed.stderr.splitlines() if row.startswith(b"phase ")]
    assert len(events) == 1
    _,tour,window,event,q,cpu,wall,row_id,turn,checked,priced,*coefficients = events[0]
    expected_metadata = (expected["tour"],expected["window"],expected["q"],expected["row"],
                         expected["turn"],expected["screened"],expected["priced"])
    assert tuple(map(int,(tour,window,q,row_id,turn,checked,priced))) == expected_metadata
    assert event.decode() == expected["event"]
    word = list(map(int, coefficients))
    assert word == expected["word"]
    assert original.verify(word) == (expected["q"],expected["t0"])
    assert params[-3] < expected["q"] <= params[-2] <= original.cutoff
    rows = [list(map(int,row.split())) for row in snapshot.splitlines()]
    assert len(rows) == original.rank and all(len(row) == original.rank for row in rows)
    assert abs(fmpz_mat(rows).det()) == original.column[0]
    for row in rows:
        original.verify(row)
    donor = rows[expected["row"]]
    assert original.verify(donor) == (expected["raw_q"],expected["raw_t0"])
    phase = donor
    for _ in range(expected["turn"]):
        top = phase[-1]
        phase = [-top,*(value-top for value in phase[:-1])]
    assert phase == word
    print(json.dumps(dict(q=expected["q"],raw_q=expected["raw_q"],tour=int(tour),window=int(window),
                          native_cpu=float(cpu),native_elapsed=float(wall),t0=expected["t0"])))


if __name__ == "__main__":
    main()
