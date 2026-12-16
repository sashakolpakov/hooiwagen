"""Rebuild the rank-128 ideal window and certify every original vector through its squared cap."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from shutil import which
from resource import RUSAGE_CHILDREN, getrusage
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import struct
import subprocess

from flint import fmpz, fmpz_mat

HERE = Path(__file__).resolve().parent
N = 128


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_original(path, digest):
    wire = gzip.decompress(path.read_bytes())
    require(sha256(wire).hexdigest() == digest, "unexpected organizer HNF")
    lines = wire.strip().splitlines()
    rows = [list(map(int, line.strip(b"[] ").split())) for line in lines[:N]]
    modulus = rows[0][0]
    root = -rows[1][0] % modulus
    powers = [pow(root, j, modulus) for j in range(N)]
    require(len(lines) == N + 3 and lines[N].strip() == b"]", "incomplete organizer file")
    require(list(map(int, lines[N+1].split())) == [128, 256, 0], "wrong challenge")
    require(list(map(int, lines[N+2].strip(b"[] ").split())) == [1]+[0]*127+[1], "wrong polynomial")
    for i, row in enumerate(rows):
        expected = [modulus if i == 0 else -powers[i] % modulus]
        expected.extend(int(j == i) for j in range(1, N))
        require(row == expected, "incorrect organizer row")
    require(pow(root, N, modulus) == modulus-1, "incorrect root")
    return modulus, powers


def circulant(word):
    return fmpz_mat([[-v for v in word[N-j:]] + word[:N-j] for j in range(N)])


def cosine_intervals():
    """Integer bounds for 2^192 cos(pi i/128), built entirely with integer square roots."""
    den = 1 << 192
    lo = hi = 0
    for _ in range(6):
        lo = isqrt((den*den + den*lo)//2)
        hi = isqrt((den*den + den*hi + 1)//2) + 1
    table = [(den, den), (lo, hi)]
    for _ in range(2, 65):
        a, b = table[-1]
        c, d = table[-2]
        table.append((max(0, 2*lo*a//den - d), min(den, (2*hi*b+den-1)//den-c)))
    table[64] = (0, 0)
    all_cos = []
    for i in range(256):
        j = min(i, 256-i)
        if j <= 64:
            all_cos.append(table[j])
        else:
            a, b = table[128-j]
            all_cos.append((-b, -a))
    return den, all_cos


def lower_symbol(symbol, cosines):
    return min(sum(v*cosines[(h*i) % 256][int(v < 0)] for i, v in enumerate(symbol))
               for h in range(1, 256, 2))


def prepare(data):
    P, powers = read_original(HERE/"hnf-128.gz", data["hnf"])
    word = data["x"]
    sites, pos = data["sites"], data["pos"]
    C = fmpz_mat(data["columns"])
    k = len(pos)
    triangular = [line+[0]*(k-len(line)) for line in data["triangle"]]
    T = fmpz_mat(triangular)
    scale = data["scale"]
    D = lcm(*(p for p, _ in sites))
    M = prod(p for p, _ in sites)
    require(len(set(pos)) == k and min(pos) >= 0 and max(pos) < N, "window positions")
    require(len(word) == N and sum(v*v for v in word) == 8757825, "public squared norm")
    require(sum(v*a for v, a in zip(word, powers)) % P == 0, "public HNF membership")
    X = circulant(word)
    require(abs(X.det()) == P*M, "complete principal index")
    require(P*M > data["cap"]**64, "principal norm floor insufficient")
    require(abs(C.det()) == M, "incorrect reading lattice")
    columns = []
    for p, r in sites:
        require(fmpz(p).is_prime() and gcd(P,p) == 1 and pow(r,N,p) == p-1, "bad site")
        character = [pow(r,-j,p) for j in range(N)]
        lift = (fmpz_mat([character])*X).tolist()[0]
        require(all(v % p == 0 for v in lift), "nonintegral site lift")
        require(sum((int(v)//p)*a for v,a in zip(lift,powers)) % P == 0, "site lift outside original HNF")
        columns.append([character[j] for j in pos])
        y = fmpz_mat([[character[j] for j in pos]])*C
        require(all(v % p == 0 for v in y.entries()), "nonintegral projected reading")
    require(sites[0][0] == sites[1][0] == 257 and len(set(p for p,_ in sites)) == 4, "site types")
    u, v = columns[:2]
    j = next(i for i in range(1,k) if (u[0]*v[i]-u[i]*v[0]) % 257)
    inv, den = C.inv().numer_denom()
    require(D % int(den) == 0, "numerator denominator")
    numer = inv*(D//int(den))
    require(numer*C == fmpz_mat([[D*int(i==j) for j in range(k)]for i in range(k)]), "field readings")

    # Price all rotations at once. The two symbol inequalities use no floating point.
    site_readings = [[0]*N for _ in range(k)]
    for i,row in enumerate(C.tolist()):
        for l,v in enumerate(row):
            site_readings[l][pos[i]] = int(v)
    F = T.transpose()*fmpz_mat(site_readings)
    gram = (F.transpose()*F).tolist()
    angular = [0]*256
    filter_symbol = [0]*256
    for i, row in enumerate(gram):
        for l, entry in enumerate(row):
            exponent = (i-l) % 256
            product = word[i]*word[l]
            angular[exponent] += scale*scale*product - int(entry)
            filter_symbol[exponent] += product
    for weight, terms in data["torus_filters"]:
        require(weight >= 0, "negative physical filter weight")
        for i,a in terms:
            for l,b in terms:
                filter_symbol[(i-l)%256] -= weight*a*b
    den_cos, cs = cosine_intervals()
    price = lower_symbol(angular, cs)
    residual = lower_symbol(filter_symbol, cs)
    require(price >= 0 and residual >= 0, "invalid physical Fourier inequality")
    require(all(len(line)==i+1 and line[i]>0 for i,line in enumerate(data["triangle"])), "nonpositive pivot")
    return triangular, numer, pos, j, D, price//den_cos, residual//den_cos


def enumerate_labels(data, prepared, temp):
    t, numer, pos, second, D, _, _ = prepared
    k = len(pos)
    budget = data["scale"]**2 * data["cap"] // N
    inverse, d = fmpz_mat(t).inv().numer_denom()
    c = inverse.tolist()
    # This bounds each chosen coefficient even on an incomplete suffix: the inverse column is zero above its diagonal.
    bounds = [isqrt(budget*sum(int(row[j])**2 for row in c)//int(d)**2)for j in range(k)]
    big = data["sites"][-1][0]
    small = D//big
    require(big*sum(bounds) < (1 << 125), "address arithmetic exceeds 128 bits")
    compiler = which("c++")
    require(compiler is not None, "a C++17 compiler is required")
    exe = temp/"enumerate"
    subprocess.run([compiler, "-O3", "-std=c++17", HERE/"enumerate.cpp", "-o", exe], check=True)
    last = isqrt(budget)//t[-1][-1]
    lines = [f"{k} 1 {budget} 0 0 {small} {big}"]
    for bound,row in zip(bounds,numer.tolist()):
        lines.append(f"{bound} {row[0]%small} {row[0]%big} {row[second]%257}")
    lines.extend(" ".join(map(str,row[:i+1])) for i,row in enumerate(t))
    lines.extend(f"{i} {i}" for i in range(last+1))
    output = temp/"labels.bin"
    before = getrusage(RUSAGE_CHILDREN)
    proc = subprocess.run([exe, output], input="\n".join(lines)+"\n", text=True, capture_output=True, check=True)
    shards = [[int(v) for v in row.split()[:4]] for row in proc.stdout.splitlines()]
    require([s[0] for s in shards] == list(range(last+1)) and all(s[3] == 0 for s in shards), "incomplete search")
    hits = sum(s[2] for s in shards)
    require(output.stat().st_size == 32*hits, "incomplete label output")
    labels = set()
    with output.open("rb") as f:
        while block := f.read(32*8192):
            for a,lo,hi,b in struct.iter_unpack("=QQQQ", block):
                labels.add((a,lo+(hi<<64),b))
    after = getrusage(RUSAGE_CHILDREN)
    solver_cpu = (after.ru_utime-before.ru_utime) + (after.ru_stime-before.ru_stime)
    return labels, 1+sum(s[1] for s in shards), hits, solver_cpu


def price_classes(data, prepared, labels):
    _, _, pos, j2, D, _, _ = prepared
    sites = data["sites"]
    primes = [p for p,_ in sites[1:]]
    chars = [[pow(r,-i,p)for i in range(N)]for p,r in sites]
    crt = [(D//p)*pow(D//p,-1,p)for p in primes]
    p0,p1 = pos[0],pos[j2]
    a,b = chars[:2]
    inv = pow((a[p0]*b[p1]-a[p1]*b[p0])%257,-1,257)
    filters = sorted(data["torus_filters"], reverse=True)
    unit = 1 << 23
    unresolved = []
    minimum_proved = None
    for adr,big,extra in labels:
        if adr == big == extra == 0:
            continue
        alpha = [(adr*b[p1]-extra*b[p0])*inv%257,(extra*a[p0]-adr*a[p1])*inv%257]
        alpha.extend(v*pow(root,p0,p)%p for (p,root),v in zip(sites[2:],(adr,adr,big)))
        mul = [alpha[0]*crt[0],alpha[1]*crt[0]]+[u*v for u,v in zip(alpha[2:],crt[1:])]
        coeff = [sum(c*v for c,v in zip(mul,crow))%D for crow in zip(*chars)]
        require(coeff[p0]%(D//sites[-1][0]) == adr and coeff[p0]%sites[-1][0] == big and coeff[p1]%257 == extra, "CRT address")
        fixed = [v*unit//D for v in coeff]
        fixed = [-v for v in fixed]+fixed
        total = 0
        for weight,terms in filters:
            err = sum(abs(t) for _,t in terms)
            for i in range(N):
                read = sum(t*fixed[N+i-offset]for offset,t in terms)
                dist = abs((read+unit//2)%unit-unit//2)
                total += weight*max(0,dist-err)**2
            if total > data["cap"]*unit**2:
                break
        lower = (total+unit**2-1)//unit**2
        minimum_proved = lower if minimum_proved is None else min(minimum_proved,lower)
        if lower <= data["cap"]:
            unresolved.append((adr,big,extra))
    return unresolved,minimum_proved


def main():
    parser=ArgumentParser()
    parser.add_argument("--formation-only",action="store_true",help="verify the original HNF, complete flag and both Fourier inequalities")
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("use ordinary Python, without -O")
    data=json.loads(gzip.decompress((HERE/"window.json.gz").read_bytes()))
    prepared=prepare(data)
    print(f"Verified complete rank-{len(data['pos'])} window. Integer angular and filter slacks {prepared[-2:]}.",flush=True)
    if args.formation_only:
        return
    tic=monotonic()
    with TemporaryDirectory() as dirname:
        labels,nodes,hits,kernel_cpu=enumerate_labels(data,prepared,Path(dirname))
    unresolved,minimum=price_classes(data,prepared,labels)
    ordered = sorted(labels - {(0, 0, 0)})
    label_digest = sha256()
    for small, large, second in ordered:
        label_digest.update(small.to_bytes(8, "little") + large.to_bytes(16, "little") + second.to_bytes(8, "little"))
    print(json.dumps(dict(nodes=nodes,class_keys_sorted_sha=label_digest.hexdigest(),kernel_cpu=kernel_cpu,nonzero_half_leaves=hits,distinct_nonzero_classes=len(labels-{(0,0,0)}),unresolved=len(unresolved),minimum_emitted_integer_lower=minimum,elapsed=monotonic()-tic)),flush=True)
    require(not unresolved,"unresolved nonprincipal classes")
    print(f"Verified full original squared minimum at least {data['cap']+1}.")

if __name__=="__main__":
    main()
