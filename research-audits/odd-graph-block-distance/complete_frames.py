"""Complete a first orbit on both holdouts using public (G,J,axis) only."""
import gzip, hashlib, io, json, sys, time
from pathlib import Path
import numpy as np
from flint import fmpz_mat
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "cm-packet-audit/rounded-gs-scramble-holdout/data"
FIRST = HERE / "fresh-phase-results"
OUT = HERE / "fresh-frame-results"
SEEDS = (20261206512402, 20261206512403)
D, N = 1024, 512

def load(path):
    raw = gzip.decompress(path.read_bytes())
    return np.load(io.BytesIO(raw), allow_pickle=False), hashlib.sha256(raw).hexdigest()

def write_npy(path, a):
    buf = io.BytesIO()
    np.save(buf, a, allow_pickle=False)
    raw = buf.getvalue()
    path.write_bytes(gzip.compress(raw, mtime=0))
    return hashlib.sha256(raw).hexdigest()

def exact_array(f):
    rows = f.tolist()
    assert all(abs(v)<2**60 for row in rows for v in row)
    return np.asarray(rows, dtype=np.int64)

def orbit(j, z, bound):
    cols = np.empty((D, N), dtype=np.int64)
    cur = z.copy()
    for i in range(N):
        cols[:, i] = cur
        assert int(abs(cur).max())*bound < 2**62
        cur = j @ cur
    assert np.array_equal(cur, -z)
    return cols

def costs(p):
    diag = p.diagonal()
    pairs = np.triu_indices(D, k=1)
    diffs = diag[pairs[0]] + diag[pairs[1]] - 2*p[pairs]
    assert int(diffs.min())>=0 and int(diag.min())>=0
    best = min(int(a[a>0].min()) for a in (diag,diffs) if (a>0).any())
    ties = [(int(i), None) for i in np.flatnonzero(diag==best)]
    ties += [(int(pairs[0][k]), int(pairs[1][k])) for k in np.flatnonzero(diffs==best)]
    def hist(a):
        values, counts = np.unique(a, return_counts=True)
        return {str(v):int(c) for v,c in zip(values,counts)}
    return best, ties, dict(columns=hist(diag), differences=hist(diffs))

def complete(seed):
    assert seed in SEEDS
    start=time.monotonic()
    g,ghash=load(DATA/f"{seed}.public.npy.gz")
    j,jhash=load(DATA/f"{seed}.public-J.npy.gz")
    raw=(FIRST/f"{seed}.axis.json").read_bytes()
    first=np.asarray(json.loads(raw)["axis"],dtype=np.int64)
    assert g.shape==j.shape==(D,D) and first.shape==(D,)
    answer=dict(seed=seed,gram_sha256=ghash,marking_sha256=jhash,
                first_axis_file_sha256=hashlib.sha256(raw).hexdigest())
    act=csr_matrix(j)
    bound=int(abs(j).sum(axis=1).max())
    assert int(abs(g).max())*int(abs(j).sum(axis=0).max())**2<2**62
    assert np.array_equal(act.T@(g@act),g)
    first_frame=orbit(act,first,bound)
    G=fmpz_mat(g.tolist())
    Z=fmpz_mat(first_frame.tolist())
    GZ=G*Z
    eye=fmpz_mat(np.eye(N,dtype=np.int64).tolist())
    assert Z.transpose()*GZ==6*eye
    P=exact_array(6*G-GZ*GZ.transpose())
    best,ties,counts=costs(P)
    answer.update(first_orbit_gram="6I_512",arms_tested=D+D*(D-1)//2,
                  least_positive_projected_cost=best,number_of_ties=len(ties),
                  menus=counts,attempts=[],projection_seconds=time.monotonic()-start)
    print(f"{seed}: {len(ties)} cheapest at cost {best} from {answer['arms_tested']} candidates",flush=True)
    directory=OUT/str(seed)
    directory.mkdir(exist_ok=True)
    for a,b in ties:
        item=dict(first_index_one_based=a+1,subtract_index_one_based=None if b is None else b+1)
        w=np.zeros(D,dtype=np.int64)
        w[a]=1
        if b is not None:
            w[b]=-1
        W=fmpz_mat(D,1,w.tolist())
        lifted=6*W-Z*(GZ.transpose()*W)
        assert not Z.transpose()*(G*lifted)
        assert int((lifted.transpose()*(G*lifted))[0,0])==6*best
        z=exact_array(lifted).ravel()
        if best!=1:
            from phase_division import recover_axis
            phase=recover_axis(g,j,z,axis_energy=6)
            item["phase"]={k:v for k,v in phase.items() if k!="axis"}
            if phase.get("axis") is None:
                answer["attempts"].append(item)
                continue
            z=np.asarray(phase["axis"],dtype=np.int64)
        Y=fmpz_mat(orbit(act,z,bound).tolist())
        GY=G*Y
        if Y.transpose()*GY!=6*eye or Z.transpose()*GY!=fmpz_mat(N,N):
            item["status"]="rejected orbit"
            answer["attempts"].append(item)
            continue
        F=np.column_stack((first_frame,exact_array(Y)))
        full=fmpz_mat(F.tolist())
        assert full.transpose()*(G*full)==6*fmpz_mat(np.eye(D,dtype=np.int64).tolist())
        item["status"]="full frame"
        answer["attempts"].append(item)
        answer.update(status="full frame",full_gram="6I_1024",signed_columns=2*D,
                      second_axis_sha256=write_npy(directory/"second-axis.npy.gz",z),
                      full_frame_sha256=write_npy(directory/"full-frame.npy.gz",F))
        break
    else:
        answer["status"]="all minimum-cost candidates rejected"
    answer["seconds"]=time.monotonic()-start
    (directory/"result.json").write_text(json.dumps(answer,indent=2,sort_keys=True))
    print(seed,answer["status"],answer["seconds"],flush=True)

if __name__=="__main__":
    complete(int(sys.argv[1]))
