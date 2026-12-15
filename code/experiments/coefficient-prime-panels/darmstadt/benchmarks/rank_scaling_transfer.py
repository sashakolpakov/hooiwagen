"""Transfer a checked parent-field class table and resolve its two exceptional orientations."""
import argparse
import gzip
import hashlib
import json
import math
import subprocess
from pathlib import Path

from flint import fmpz
from dyadic_tower import read_input
from rank_scaling_sweep import HERE, ORDER


LIMIT = 17_049_089
ROWS_DIGEST = "2fe04158a01f3ae7aab9941568aca81aa60396c28301a9b39545915f82594fc1"


def prime_norms(rank):
    conductor = 2*rank
    rows = [(p, p, 1) for p in range(1, LIMIT+1, conductor) if fmpz(p).is_prime()]
    for p in range(3, math.isqrt(LIMIT)+1, 2):
        if p % conductor == 1 or not fmpz(p).is_prime():
            continue
        degree = 2
        while pow(p,degree,conductor) != 1:
            degree *= 2
        norm = p**degree
        if norm <= LIMIT:
            rows.append((norm,p,degree))
    return sorted(rows)


def joint_rows(modulus, root, recompute):
    expected = ["ORDER 21121 5406977 3871224","ACTIONS 16884 14","TARGET 8046 6",
                "BASE 4816897 1024 2064780 19513 0 8046 0",
                "BASE 7745537 1024 5950823 2888 5 12975 4","DONE"]
    if recompute:
        from rank_scaling_sweep import build
        header = build([],[]).split('print("ACTION ",mult);')[0]
        extra = (HERE/"class-transfer.gp").read_text().replace("INPUT_MODULUS",str(modulus)).replace("INPUT_ROOT",str(root))
        run = subprocess.run(["gp","-fq"], input=header+extra, text=True, capture_output=True, check=True, timeout=1200)
        import re
        benign = r"\s*\*\*\*\s+(?:Warning: new (?:maximum )?stack size = \d+ \([^\n]*\)\.|bnfinit: Warning: increasing stack size to \d+\.)\s*"
        assert all(re.fullmatch(benign,line) for line in run.stderr.splitlines() if line.strip())
        assert run.stdout.splitlines() == expected
    return expected


def check(directory, recompute):
    archive = gzip.decompress((HERE/"class-rows-to-17049089.txt.gz").read_bytes())
    assert hashlib.sha256(archive).hexdigest() == ROWS_DIGEST
    parent = {}
    for line in archive.splitlines():
        if line.startswith(b"ROW "):
            norm,p,f,subdegree,label,_ = map(int,line.split()[1:])
            assert norm == p**f and p not in parent and f%subdegree == 0
            parent[p] = (f, subdegree, label)
    assert len(parent) == 4294
    assert [(p,f) for _,p,f in prime_norms(256)] == [(p,x[0]) for p,x in parent.items()]
    base = json.loads((HERE/"rank-scaling-sweep.json").read_text())["arithmetic"]
    labels = dict(tuple(map(int,row.split()[1:])) for row in base if row.startswith("LABEL "))
    targets = dict(tuple(map(int,row.split()[1:])) for row in base if row.startswith("TARGET "))
    multiplier = int(next(row.split()[1] for row in base if row.startswith("ACTION ")))
    assert multiplier==16884 and len(labels)==37 and targets=={512:8046,1024:20020}
    def orbit(label):
        return {label * pow(multiplier,e,ORDER) % ORDER for e in range(32)}
    anchor = 12289
    alignment = labels[anchor]*pow(parent[anchor][2],-1,ORDER)%ORDER
    assert all(label in orbit(alignment*parent[p][2]) for p,label in labels.items())
    records = []
    for n in (512,1024):
        _,modulus,root,digest = read_input(directory/f"ideallatticedim{n}index{2*n}seed0.txt")
        rows = prime_norms(n)
        assert rows[0][0]**2 > LIMIT
        desired = orbit(-targets[n])
        survivors = []
        for norm,p,f in rows:
            old_f,subdegree,label = parent[p]
            assert f%old_f == 0
            if alignment*label*(f//subdegree)%ORDER in desired:
                survivors.append(norm)
        joint = []
        if n == 512:
            transcript = joint_rows(modulus,root,recompute)
            for line in transcript[3:-1]:
                p,order,z,c32,c16,c5_32,c5_16 = map(int,line.split()[1:])
                assert order==2*n and pow(z,n,p)==p-1
                assert c5_32*multiplier%ORDER==c32 and c5_16*14%17==c16
                matches = []
                for sign in (1,-1):
                    for e in range(n//2):
                        matches.append(((sign*c32*pow(multiplier,-e,ORDER)+targets[n])%ORDER==0,
                                        (sign*c16*pow(14,-e,17)+6)%17==0))
                assert not any(a and b for a,b in matches)
                joint.append(dict(prime=p,matches32=sum(a for a,_ in matches),matches16=sum(b for _,b in matches),joint=0))
        assert survivors == [row["prime"] for row in joint]
        value = modulus*(LIMIT+1)
        floor = int(fmpz(value).root(n//2))
        lower = floor+int(floor**(n//2)<value)
        assert (lower-1)**(n//2)<value<=lower**(n//2)
        records.append(dict(rank=n,official_sha256=digest,prime_ideal_norms=len(rows),first_survivors=survivors,
                            joint_checks=joint,cofactor_lower=LIMIT+1,squared_norm_lower=lower))
    return records


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--recompute",action="store_true",help="rerun the final shared-orientation algebra in PARI/GP")
    args=parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    print(json.dumps(check(args.directory,args.recompute),indent=2))
