#!/usr/bin/env python3
"""Replay the four signed rank-1024 returns from their original 224-row sections."""
import argparse
import hashlib
import json
import lzma
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 1024
HEIGHT = 224
IDENTITIES = (
    "f9d90473ab874961eb5c6c9160c055373044f018f6365485892df66bca380440",
    "fa1ad152b522f044a9c20d772bfda7853cf2878fe7acf2548a6271dab7cbaf93",
)
# Replace neither the published fixture nor its two organizer identities.
CERTIFICATE_SHA = "7374bab54d19e9a241a4245560e7d059517d57c5fe6287138bdac66370ac396f"


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canonical(x):
    return json.dumps(x, separators=(",", ":")).encode()


def coordinates(case, seed):
    modulus, root = int(case["P"], 16), int(case["root"], 16)
    require(0 < root < modulus and pow(root, N, modulus) == modulus-1, "evaluation root")
    h = hashlib.sha256(b"[")
    col, powers = [], []
    power = 1
    for i in range(N):
        first = modulus if i == 0 else -power % modulus
        tail = bytearray(b" 0" * (N-1))
        if i:
            tail[2*i-1] = ord("1")
        h.update(b"[" + str(first).encode() + tail + b"]\n")
        col.append(first)
        powers.append(power)
        power = power*root % modulus
    h.update(f"]\n1024 2048 {seed}\n[1".encode() + b" 0"*1023 + b" 1]\n")
    require(h.hexdigest() == case["original"] == IDENTITIES[seed], "original HNF")
    return modulus, col, powers


def check_minor(rows, idx):
    """Nonzero determinant of a square minor over the prime field with 65537 elements."""
    prime = 65537
    require(len(idx) == HEIGHT and len(set(idx)) == HEIGHT, "minor column selection")
    mat = [[r[k] % prime for k in idx] for r in rows]
    det = 1
    for j in range(HEIGHT):
        k = next((i for i in range(j, HEIGHT) if mat[i][j]), None)
        require(k is not None, "dependent original source rows")
        if k != j:
            det = -det
            mat[k], mat[j] = mat[j], mat[k]
        d = mat[j][j]
        det = det*d % prime
        inv = pow(d, -1, prime)
        pivot = mat[j][j+1:]
        for i in range(j+1, HEIGHT):
            coeff = mat[i][j] * inv % prime
            if coeff:
                mat[i][j+1:] = [(v-coeff*u) % prime for v,u in zip(mat[i][j+1:],pivot)]
    return det


def product(coeff, columns):
    return [sum(v*w for v,w in zip(coeff,col)) for col in columns]


def check_seed(fixture, report, case, words, wider):
    start = time.process_time()
    s = fixture["seed"]
    require(report["seed"] == case["seed"] == s and report["hnf_sha256"] == IDENTITIES[s], "seed")
    p, col, powers = coordinates(case, s)
    board = report["board"]
    require(board**512 < N**N*p <= (board+1)**512, "strict organizer cutoff")
    sites, src = fixture["sites"], fixture["source_rows"]
    require(len(sites) == len(set(sites)) in (608,624) and min(sites)>=0 and max(sites)<N, "support embedding")
    require(len(src)==HEIGHT and all(len(r)==len(sites) for r in src), "section dimensions")
    columns = list(zip(*src))
    evals = [powers[k] for k in sites]
    physical = []
    for row in src:
        require(sum(x*y for x,y in zip(row,evals)) % p == 0, "source not in original ideal")
        v = [0]*N
        for j,x in zip(sites,row):
            v[j]=x
        physical.append(v)
    require(sha(canonical(physical)) == report["physical_rows_sha256"], "physical source fingerprint")
    minor = check_minor(src, fixture["certificate_columns"])
    incoming = min(sum(x*x for x in row) for row in src)
    arms = []
    for i,mode in enumerate(("projected","ordinary")):
        arm, payload = report["arms"][i], words[(s,mode)]
        require(arm["arm"] == mode and arm["initial"] == incoming, "incoming baseline")
        require(sha(canonical(payload)+b"\n") == arm["winner_sha256"], "original signed record bytes")
        head = fixture["terminal_head_maps"][i]
        require(len(head)==112 and all(len(r)==HEIGHT for r in head), "terminal head map")
        head_columns = list(zip(*head))
        log = arm["stock_transcript"]
        require(sha(("\n".join(log)+"\n").encode()) == arm["transcript_sha256"], "transcript")
        expected = {r["line"]:r["q"] for r in arm["signed_emissions"]}
        got, matching = {}, []
        for lineno,line in enumerate(log):
            tok=line.split()
            if tok[0] == "stage":
                continue
            require(tok[0] in ("lift","full") and len(tok)==113, "signed stock emission")
            c = product(list(map(int,tok[1:])),head_columns)
            v = product(c,columns)
            q = sum(a*a for a in v)
            require(q>0 and sum(x*y for x,y in zip(v,evals))%p==0,"original output membership")
            got[lineno] = q
            if c == payload["coeff"] and q == payload["q"]:
                x = [0]*N
                for j,a in zip(sites,v):
                    x[j]=a
                require(x==payload["word"], "signed source-coordinate lift")
                h0,rem=divmod(x[0]-sum(a*b for a,b in zip(x[1:],col[1:])),p)
                require(rem==0, "original signed integer coordinates")
                matching.append((lineno,h0))
        require(got == expected and min(got.values())==arm["best_stock"]==payload["q"]==arm["best"], "emission minimum")
        require(matching and any(line==payload["line"] for line,h0 in matching),"winner absent")
        require(sum(1 for line in log if line.startswith("stage "))==arm["stock_stages_printed"],"stage count")
        require(arm["stock_exit"]<0 and arm["stock_terminal_rows"]==0,"native cutoff")
        require(abs(arm["reducer_cpu"]-sum(row["native_cpu"] for row in arm["stages"]))<1e-8,"logged reducer CPU")
        nonzero=[j+1 for j,x in enumerate(payload["coeff"]) if x]
        require(len(nonzero)==arm["nonzero_source_coefficients"] and max(nonzero)==arm["last_source_row_1indexed"],"source support")
        arms.append(dict(arm=mode,squared=payload["q"],signed_emissions=len(got),first_hnf_coefficient=matching[0][1],
                         original_rows_used=len(nonzero),last_original_row=max(nonzero),signed_sha256=arm["winner_sha256"]))
    wide = wider["receipt"]
    require(wide["seed"] == s and wide["official"] == IDENTITIES[s], "wide input")
    require(sha(canonical(wide)+b"\n") == wider["receipt_sha256"], "wide source receipt")
    t = wider["transform"]
    require(len(t) == 112 and all(len(row) == HEIGHT for row in t), "wide head map")
    ticks = wider["pulse_lines"]
    require(ticks[0][0] < wide["pulse"] == ticks[1][0] < ticks[2][0], "wide pulse order")
    require(all(ticks[i][1].startswith("stage ") for i in (0,2)), "wide stage")
    require(wide["native_cpu_bracket"] == [float(ticks[i][1].split()[-1]) for i in (0,2)], "wide clock")
    c = list(map(int,ticks[1][1].split()[1:]))
    require(len(c) == 112 and c == wide["native112"], "wide emission")
    original_c = product(c,zip(*t))
    require(original_c == wide["input_rows"], "wide original coefficients")
    v = product(original_c,columns)
    z = [0]*N
    for j,value in zip(sites,v):
        z[j] = value
    require(z == wide["word"] and sum(value*value for value in z) == wide["q"] > board, "wide physical grade")
    full_head = list(zip(*t))
    grades = []
    for line in wider["log"]:
        tokens = line.split()
        if tokens[0] == "stage":
            continue
        require(tokens[0] in ("lift","full") and len(tokens)==113, "wide native return")
        c224 = product(list(map(int,tokens[1:])),full_head)
        values = product(c224,columns)
        require(sum(a*b for a,b in zip(values,evals))%p==0, "wide return membership")
        grades.append(sum(a*a for a in values))
    require(min(grades) == wide["q"], "wide minimum among logged lifts")
    first,rem=divmod(z[0]-sum(a*b for a,b in zip(z[1:],col[1:])),p)
    require(rem==0 and sum(a*b for a,b in zip(z,powers))%p==0, "wide HNF and evaluation")
    return dict(seed=s,organizer_sha256=IDENTITIES[s],source_rows=HEIGHT,minor_mod_65537=minor,
                incoming=incoming,arms=arms,wide_squared=wide["q"],wide_first_hnf_coefficient=first,verification_cpu=time.process_time()-start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate",type=Path,default=HERE.parent/"cumulative-packing/certificate-1024.json")
    args=parser.parse_args()
    tic,wall=time.process_time(),time.monotonic()
    data=args.certificate.read_bytes()
    require(sha(data)==CERTIFICATE_SHA,"published cumulative-packing fixture")
    cases = {case["seed"]:case for case in json.loads(data)["cases"]}
    left = json.loads(lzma.decompress((HERE/"frames.json.xz").read_bytes()))
    reports = json.loads((HERE/"runs.json").read_bytes())
    words = {(e["seed"],e["arm"]):e["archived_payload"] for e in json.loads((HERE/"signed.json").read_bytes())}
    require(len(left)==len(reports)==2 and len(words)==4,"fixture and word count")
    wide=json.loads(lzma.decompress((HERE/"wide-returns.json.xz").read_bytes()))
    out=[check_seed(left[s],reports[s],cases[s],words,wide[s]) for s in (0,1)]
    print(json.dumps(dict(cases=out,certificate_sha256=sha(data),total_cpu=time.process_time()-tic,
               total_wall=time.monotonic()-wall,python=sys.version.split()[0]),indent=2))

if __name__=="__main__":
    main()
