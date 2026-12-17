"""Reprice the six physical 112-row heads from the archived rank-256 cold runs."""
import argparse
from fractions import Fraction as Q
import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import tarfile
import time

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
D = 112
ARCHIVE = "2eb2331efe0f4f8355eaa9bed072c57f2d9fb2241a008e291613ed5fed11ab88"
PUBLIC = "553582cfd9c37e0a57ee6dc70e5521df6edd9e0492cc45e8d612d08cc093c586"
EXPECTED = [(1098505176,582769799,4694),(1107536442,583431192,4732),
            (1110731190,570265077,4865)]


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def atan_bounds(x):
    t = Q(1,x)
    # An even number of alternating terms gives a lower bound.
    lo = sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(32))
    return lo, lo + t**65/65


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures", type=Path, default=HERE.parent/"rank256-cold"/"fixtures.tar.gz")
    parser.add_argument("--packing", type=Path, default=HERE.parent/"packing_bound.py")
    opts = parser.parse_args()
    start = time.process_time()
    assert sha(opts.fixtures.read_bytes()) == ARCHIVE and sha(opts.packing.read_bytes()) == PUBLIC
    spec = importlib.util.spec_from_file_location("public_spherical_bound",opts.packing)
    packing = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(packing)
    s, A = packing.code_bound(D,6,Q(321985671,10**9))
    assert A == 29879666350
    a,b = atan_bounds(5)
    c,e = atan_bounds(239)
    lo = 2*(1-s)/(16*b-4*c)
    hi = 2*(1-s)/(16*a-4*e)
    mass = (math.factorial(D//2)*A)**2
    output = []
    with tarfile.open(opts.fixtures,"r:gz") as archive:
        data = json.load(archive.extractfile("records.json"))
        for seed,(old,new,bp) in enumerate(EXPECTED):
            key = f"512-{seed}"
            hnf = data["inputs"][key]
            p,r = int(hnf["p"],16),int(hnf["r"],16)
            powers = [pow(r,i,p) for i in range(256)]
            assert pow(r,256,p) == p-1
            prices = []
            dets = []
            for arm,cap in (("direct-whole",old),("direct-slab",new)):
                case = next(c for c in data["cases"] if
                            (c["fixture"],c["arm"],c["mode"]) == (key,arm,"stock"))
                name = case["frame"]
                payload = archive.extractfile(f"frames/{name}.json.gz").read()
                assert sha(payload) == name
                head = json.loads(gzip.decompress(payload))[:D]
                assert len(head)==D and all(len(v)==256 and sum(x*y for x,y in zip(v,powers))%p==0 for v in head)
                B = fmpz_mat(head)
                det = int((B*B.transpose()).det())
                assert det>0
                assert cap**D * lo.denominator**D < det * mass * lo.numerator**D
                assert det * mass * hi.numerator**D < (cap+1)**D * hi.denominator**D
                dets.append(det)
                prices.append(dict(arm=arm,frame=name,gram_sha256=sha(hex(det).encode()),maximum_squared_minimum=cap))
            assert dets[0]*(9999-bp)**D < dets[1]*10000**D <= dets[0]*(10000-bp)**D
            output.append(dict(seed=seed,original_hnf=hnf["official"],arms=prices,improvement_basis_points_floor=bp))
    print(json.dumps(dict(sphere_code=A,dimension=D,cases=output,cpu=time.process_time()-start),indent=2))


if __name__ == "__main__":
    main()
