"""Compute the covolume and Blichfeldt bound of an attained diagonal packet section."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

from flint import arb, ctx, fmpz_mat
from dyadic_tower import read_input


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("basis", type=Path, help="JSON.gz with Gaussian rows in real and imag arrays")
    parser.add_argument("--diagonal", type=int, nargs=2, required=True, metavar=("A", "B"),
                        help="signed two-track tail X^A-X^B")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    n, P, root, sha = read_input(args.instance)
    stride = n//128
    a, b = args.diagonal
    assert 0 <= a < b < n and a%stride != b%stride
    raw = args.basis.read_bytes()
    checkpoint = json.loads(gzip.decompress(raw))
    base = [x+y for x,y in zip(checkpoint['real'], checkpoint['imag'], strict=True)]
    rows = base + [[-x for x in row[n//2:]] + row[:n//2] for row in base]
    powers = [1]
    for _ in range(1,n):
        powers.append(powers[-1]*root % P)
    assert all(v%P == 0 for v in fmpz_mat(rows)*fmpz_mat(n,1,powers))
    lanes = {j%stride for row in rows for j,x in enumerate(row) if x}
    assert {0,a%stride,b%stride}.issubset(lanes)
    shift = b//stride - a//stride
    for row in rows:
        packet = row[a%stride::stride]
        expected = [(-1 if (j-shift)//128 % 2 == 0 else 1)*packet[(j-shift)%128] for j in range(128)]
        assert row[b%stride::stride] == expected
    # Dropping the redundant signed rotation removes a 2I Gram block.
    # The remaining integral coordinates give the index inside the ambient
    # section; constants make the saturated evaluation kernel have index P.
    keep = [j for j in range(n) if j%stride in lanes-{b%stride}]
    d = len(keep)
    assert len(rows) == d and d%2 == 0
    det = abs(int(fmpz_mat([[row[j] for j in keep] for row in rows]).det()))
    index, rem = divmod(det, P)
    assert rem == 0 and index > 0
    ctx.prec = 256
    covolume = det*2**64
    bound = 2*(arb(math.factorial(1+d//2))*covolume).root(d//2)/arb.pi()
    print(json.dumps(dict(rank=n, dimension=d, checkpoint_sha256=hashlib.sha256(raw).hexdigest(),
                          input_sha256=sha, section_index=index,
                          squared_blichfeldt_upper=int(bound.floor().unique_fmpz())), indent=2))


if __name__ == "__main__":
    main()
