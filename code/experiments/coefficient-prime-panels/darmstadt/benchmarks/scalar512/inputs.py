"""Reconstruct the two signed source pairs from the benchmark files and validate the organizer inputs."""
import gzip
import hashlib
import json
import math
from pathlib import Path

from flint import fmpz_poly

FIXTURE_SHA = "6e1019657b932aa57b4c59e32a2d98758d372f7a2a916c7851f53cfeddcdea19"
HERE = Path(__file__).resolve().parent
N = 512
K = 1 << 64


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def word_hash(word):
    return hashlib.sha256(json.dumps(word,separators=(",",":")).encode()).hexdigest()


def load_inputs(benchmarks):
    packing = read(benchmarks/"cumulative-packing/certificate-512.json")["cases"]
    periods = read(benchmarks/"attained-words-dec16/words.json")
    partners = read(benchmarks/"high-rank-shells/inputs.json")
    raw = (HERE/"fixture.json.gz").read_bytes()
    require(hashlib.sha256(raw).hexdigest()==FIXTURE_SHA, "supplement fixture checksum differs")
    local = json.loads(gzip.decompress(raw))
    phi = fmpz_poly([1]+[0]*(N-1)+[1])
    result = []
    for seed,case in enumerate(local):
        record = next(row for row in packing if row["seed"]==seed)
        P,r = int(record["P"],16),int(record["root"],16)
        powers = [pow(r,j,P) for j in range(N)]
        h = hashlib.sha256(b"[")
        for i in range(N):
            row = [P if i==0 else -powers[i]%P]+[int(i==j) for j in range(1,N)]
            h.update(("["+" ".join(map(str,row))+"]\n").encode())
        h.update(f"]\n512 1024 {seed}\n[1".encode()+b" 0"*(N-1)+b" 1]\n")
        require(pow(r,N,P)==P-1 and h.hexdigest()==case["hnf"]==record["original"],
                "organizer HNF differs")
        x = next(row["coefficients"] for row in periods if row["rank"]==N and row["seed"]==seed)
        y = case["y"] if seed else next(row["word"] for row in partners
                                        if row["seed"]==0 and row["q"]==505776281426)
        for w,checksum in ((x,case["x_sha"]), (y,case["y_sha"])):
            require(len(w)==N and word_hash(w)==checksum and
                    sum(t*v for t,v in zip(w,powers))%P==0,"signed generator differs")
        B,b = case["board"],case["b"]
        require(B**(N//2)<N**N*P<(B+1)**(N//2), "organizer coefficient threshold differs")
        norm = abs(int(phi.resultant(fmpz_poly(x))))*(b**N+1)
        d, rem = divmod(norm,P)
        require(rem==0, "nonintegral principal index")
        salt = ("board stride "+case["hnf"]).encode()
        data = hashlib.shake_256(salt).digest((d.bit_length()+7)//8+16)
        stride = 2+int.from_bytes(data,"big")%(d-2)
        while math.gcd(stride,d)!=1:
            stride+=1
        result.append(dict(seed=seed,n=N,P=P,r=r,hnf=case["hnf"],board=B,x=x,y=y,b=b,
                           stride=stride,K=K,queries=case["queries"],index=d))
    require(len(result)==2,"both official rank-512 inputs are required")
    return result
