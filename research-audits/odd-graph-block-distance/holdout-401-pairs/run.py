"""Frozen 401-only post hoc pair experiment. Run 'freeze', then 'run' once."""
import gzip
import hashlib
import io
import json
import signal
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from flint import fmpz_mat
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
DATA = BASE.parent / "cm-packet-audit/rounded-gs-scramble-holdout/data"
GFILE = DATA / "20261206512401.public.npy.gz"
JFILE = DATA / "20261206512401.public-J.npy.gz"
sys.path.insert(0, str(BASE))
from solve_public import axis_from_word, complete_axis, rounded_columns
from verify_frame import verify

D = 1024
CAP = 36
TIE_CAP = 32
SECONDS = 180


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def sources():
    dependencies = ["solve_public.py", "complete_frames.py", "phase_division.py",
                    "verify_frame.py", "certify.py"]
    return {p.name: digest(p) for p in [HERE/"PROTOCOL.md", Path(__file__), GFILE, JFILE,
                                       *(BASE/name for name in dependencies)]}


def load(path):
    return np.load(io.BytesIO(gzip.decompress(path.read_bytes())), allow_pickle=False)


def matrix_array(a):
    rows = a.tolist()
    assert all(abs(v)<2**60 for row in rows for v in row)
    return np.asarray(rows, dtype=np.int64)


def new_json(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, indent=2)
        f.write("\n")


def run(record):
    g, j = load(GFILE), load(JFILE)
    assert g.shape == j.shape == (D, D) and np.array_equal(g, g.T)
    exact = fmpz_mat(g.tolist())
    v = rounded_columns(g)
    vexact = fmpz_mat(v.tolist())
    gv = exact*vexact
    products = {"raw/raw":g, "raw/rounded":matrix_array(gv),
                "rounded/rounded":matrix_array(vexact.transpose()*gv)}
    diagonals = {"raw":g.diagonal(), "rounded":products["rounded/rounded"].diagonal()}
    assert int(abs(g).max()) < 2**60
    current_min = None
    winners = []
    groups = []
    for pair, block in products.items():
        left, right = pair.split("/")
        if left == right:
            ii,jj = np.triu_indices(D)
        else:
            ii = np.repeat(np.arange(D), D)
            jj = np.tile(np.arange(D), D)
        diagonal = diagonals[left][ii] + diagonals[right][jj]
        coupling = 2*block[ii,jj]
        for sg in (-1, 1):
            energies = diagonal + sg*coupling
            assert int(energies.min()) >= 0
            positive = energies[energies>0]
            low = int(positive.min())
            indices = np.flatnonzero(energies==low)
            groups.append(dict(family=pair, sign=sg, representations=len(energies),
                               zero=int(len(energies)-len(positive)), minimum_positive=low,
                               minimum_ties=len(indices), bounded=int((positive<=CAP).sum()),
                               first_minimum_pair_one_based=[int(ii[indices[0]])+1,
                                                            int(jj[indices[0]])+1]))
            if current_min is None or low<current_min:
                current_min, winners = low, []
            if low==current_min and low<=CAP:
                winners.extend((left,right,sg,int(ii[k]),int(jj[k])) for k in indices)
    record.update(groups=groups, representations=sum(x["representations"] for x in groups),
                  global_minimum=current_min,
                  global_minimum_ties=sum(x["minimum_ties"] for x in groups
                                          if x["minimum_positive"]==current_min),
                  all_positive_through_36=sum(x["bounded"] for x in groups),
                  unique_signed_ties_attempted=0, attempts=[])
    assert record["representations"]==2*D*(2*D+1)
    if current_min>CAP:
        record["status"]="declined: every positive pair above cap"
        return
    mark=csr_matrix(j)
    col_bound=max(sum(abs(int(t)) for t in row) for row in j.T)
    assert int(abs(g).max())*col_bound**2<2**62
    assert np.array_equal(mark.T@(g@mark),g)
    bound=max(sum(abs(int(t)) for t in row) for row in j)
    columns={"raw":np.eye(D,dtype=np.int64), "rounded":v}
    seen=set()
    for left,right,sg,i,k in winners:
        word=columns[left][:,i] + sg*columns[right][:,k]
        first_nonzero=word[np.flatnonzero(word)[0]]
        canonical=(word if first_nonzero>0 else -word).tobytes()
        if canonical in seen:
            continue
        if len(seen)==TIE_CAP:
            record["status"]="declined: distinct cheapest word limit"
            return
        seen.add(canonical)
        record["unique_signed_ties_attempted"]=len(seen)
        item=dict(left=left,right=right,indices_one_based=[i+1,k+1],sign=sg)
        record["attempts"].append(item)
        z, item["axis"]=axis_from_word(g,j,word,current_min)
        if z is None:
            continue
        frame,item["completion"]=complete_axis(g,j,exact,z,mark,bound)
        if frame is None:
            continue
        item["certificate"]=verify(g,frame)
        buf=io.BytesIO()
        np.save(buf,frame,allow_pickle=False)
        with (HERE/"full-frame.npy.gz").open("xb") as f:
            f.write(gzip.compress(buf.getvalue(),mtime=0))
        record.update(status="full certified frame",
                      frame_sha256=hashlib.sha256(buf.getvalue()).hexdigest())
        return
    record["status"]="declined: all cheapest words exhausted"


def timeout(_sig,_frame):
    raise TimeoutError("180-second wall budget")


def main():
    hashes=sources()
    manifest=HERE/"manifest.json"
    if sys.argv[1]=="freeze":
        new_json(manifest,dict(sha256=hashes,cap=CAP,distinct_tie_cap=TIE_CAP,seconds=SECONDS))
        print("frozen",digest(manifest))
        return
    assert sys.argv[1]=="run" and not (HERE/"result.json").exists()
    assert json.loads(manifest.read_text())["sha256"]==hashes
    record=dict(manifest_sha256=digest(manifest))
    start=monotonic()
    signal.signal(signal.SIGALRM,timeout)
    signal.alarm(SECONDS)
    try:
        run(record)
    except Exception as exc:
        record.update(status="timeout" if isinstance(exc,TimeoutError) else "error",reason=repr(exc))
    finally:
        signal.alarm(0)
    record["seconds"]=monotonic()-start
    new_json(HERE/"result.json",record)
    print(json.dumps(record,indent=2))
    if record["status"] in ("timeout","error"):
        sys.exit(1)


if __name__=="__main__":
    main()
