"""Transfer a checked class table to dyadic ideals and to a prime-index enlargement."""
import argparse
import gzip
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly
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


def verify_joint_table(expected, primes, conductor, target=None):
    from rank_scaling_sweep import build
    program = build([], []).split('print("ACTION ",mult);')[0]
    program += (HERE / "class-transfer.gp").read_text()
    if target is not None:
        modulus, root = target
        program += f"P={modulus};r=Mod({root},P);\n"
        program += 'print("TARGET ",verifiedclass(place(b,P,r^8))," ",c16cert(place(b16,P,r^16)));\n'
    for p in primes:
        program += f"printbase({p},{conductor});\n"
    run = subprocess.run(["gp", "-fq"], input=program+'print("DONE");\n',
                         text=True, capture_output=True, check=True, timeout=1200)
    benign = r"\s*\*\*\*\s+(?:Warning: new (?:maximum )?stack size = \d+ \([^\n]*\)\.|bnfinit: Warning: increasing stack size to \d+\.)\s*"
    assert all(re.fullmatch(benign, line) for line in run.stderr.splitlines() if line.strip())
    assert run.stdout.splitlines() == expected


def joint_rows(modulus, root, recompute):
    expected = ["ORDER 21121 5406977 3871224","ACTIONS 16884 14","TARGET 8046 6",
                "BASE 4816897 1024 2064780 19513 0 8046 0",
                "BASE 7745537 1024 5950823 2888 5 12975 4","DONE"]
    if recompute:
        verify_joint_table(expected, [4816897, 7745537], 1024, (modulus, root))
    return expected


def checked_archive():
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
    return parent


def check(directory, recompute):
    parent = checked_archive()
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


def check_neighbor(directory, word_path, recompute):
    from prime_neighbor import FACTOR
    from public_words import RECORDS

    rank, modulus, root, input_hash = read_input(directory / "ideallatticedim256index512seed0.txt")
    assert rank == 256
    word = json.loads(word_path.read_text())
    grade, word_hash = RECORDS[("Niharika Gauraha", "2026-12-15", 24519)]
    assert len(word) == rank and all(type(c) is int for c in word)
    assert hashlib.sha256(json.dumps(word, separators=(",", ":")).encode()).hexdigest() == word_hash
    assert sum(c*c for c in word) == grade and sum(c*pow(root, i, modulus) for i,c in enumerate(word)) % modulus == 0

    phi = [1] + [0]*(rank-1) + [1]
    norm = abs(int(fmpz_poly(phi).resultant(fmpz_poly(word))))
    neighbor_index, remainder = divmod(norm, FACTOR)
    assert fmpz(FACTOR).is_prime() and modulus % FACTOR and remainder == 0 and neighbor_index % FACTOR
    ring = fmpz_mod_poly_ctx(FACTOR)
    divisor = ring(phi).gcd(ring(word))
    assert divisor.degree() == 1 and int(divisor[1]) == 1
    root_at_factor = -int(divisor[0]) % FACTOR

    table = json.loads((HERE / "prime-neighbor-class.json").read_text())["joint_rows"]
    assert table[:2] == ["ORDER 21121 5406977 3871224", "ACTIONS 16884 14"] and table[-1] == "DONE"
    bases = {}
    for line in table[2:-1]:
        tag, *values = line.split()
        p, order, z, c32, c16, fifth32, fifth16 = map(int, values)
        assert tag == "BASE" and p not in bases and order == 2*rank and pow(z,rank,p) == p-1
        assert fifth32*16884 % ORDER == c32 and fifth16*14 % 17 == c16
        bases[p] = (z,c32,c16)

    z, q32, q16 = bases[FACTOR]
    # Comparing against one conjugate Q is sufficient when every orientation of
    # the candidate is tried. Verify the root of the actual Q lies in that orbit.
    actions = [(sign*pow(5,e,2*rank), sign*pow(16884,-e,ORDER), sign*pow(14,-e,17))
               for sign in (-1,1) for e in range(rank//2)]
    assert sum(pow(z, exponent % (2*rank), FACTOR) == root_at_factor for exponent,_,_ in actions) == 1
    assert q32 != 0
    orbit = {q32*a % ORDER for _,a,_ in actions}
    archive = checked_archive()
    assert min(p**f for p,(f,_,_) in archive.items())**2 > LIMIT
    survivors = [p for p,(f,d,label) in archive.items() if (f//d)*label % ORDER in orbit]
    assert survivors and list(bases) == [FACTOR, *survivors]
    if recompute:
        verify_joint_table(table, list(bases), 2*rank)

    cofactor_lower = LIMIT + 1
    cases = []
    for p in survivors:
        _,c32,c16 = bases[p]
        # For the archived split places, the two computations use the same
        # degree-128 root from znprimroot. Agreement on a nonzero label also
        # aligns the generators of the subgroup of prime order.
        assert archive[p] == (1,1,c32) and c32 != 0
        matches = sum(c32*a % ORDER == q32 and c16*b % 17 == q16 for _,a,b in actions)
        cases.append({"prime":p, "joint_orientations":matches})
        if matches:
            cofactor_lower = min(cofactor_lower, p)
    value = neighbor_index * cofactor_lower
    degree = rank//2
    floor = int(fmpz(value).root(degree))
    lower = floor + (floor**degree < value)
    assert (lower-1)**degree < value <= lower**degree
    return dict(official_sha256=input_hash, word_sha256=word_hash, prime_index=FACTOR,
                root_at_prime=root_at_factor, candidate_norms=len(archive), paired_cases=cases,
                cofactor_lower=cofactor_lower, neighbor_squared_lower=lower)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--recompute",action="store_true",help="rerun the final shared-orientation algebra in PARI/GP")
    parser.add_argument("--neighbor-word", type=Path, help="check the rank-256 prime enlargement using Gauraha’s shorter word")
    args=parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    if args.neighbor_word:
        result = check_neighbor(args.directory, args.neighbor_word, args.recompute)
        assert result == json.loads((HERE / "prime-neighbor-class.json").read_text())["result"]
    else:
        result = check(args.directory, args.recompute)
    print(json.dumps(result, indent=2))
