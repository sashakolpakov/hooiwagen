"""Verify finite packing caps on the official dyadic rank-512 and rank-1024 inputs."""
import argparse
import hashlib
import io
import json
import math
import re
import time
import zipfile
from fractions import Fraction
from pathlib import Path
from urllib.request import urlopen

from flint import arb, ctx, fmpq, fmpz_poly
from packing_bound import code_bound

SITE = "https://www.latticechallenge.org/ideallattice-challenge/download/"
# Parameters of the certified spherical polynomial, followed by the official HNF hash.
CASES = {
    512: (31, Fraction(8210281,20000000), "3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf"),
    1024: (63, Fraction(10708363,25000000), "f9d90473ab874961eb5c6c9160c055373044f018f6365485892df66bca380440"),
}
ARCHIVE_HASHES = {
    512: "14074c25eb5515dab561c848a3aca7d5ed699beb9aef88ede7932ae1861d119d",
    1024: "7ce5782da2435782eceb2d5aa25c926ad935dc3872ed3cbd81b48f5c22ea1875",
}


def load(n, cache):
    member = f"ideallatticedim{n}index{2*n}seed0.txt"
    url = SITE + f"ideallatticedim{n}.zip"
    path = cache / member if cache else None
    if path and path.is_file():
        return path.read_bytes(), url, member
    with urlopen(url, timeout=90) as response:
        archive = zipfile.ZipFile(io.BytesIO(response.read()))
        raw = archive.read(member)
    if path:
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(raw)
    return raw, url, member


def verify(n, raw, url, member):
    k, cosine, expected_hash = CASES[n]
    start = time.monotonic()
    if hashlib.sha256(raw).hexdigest()!=expected_hash:
        raise ValueError("HNF differs from the archived seed-zero challenge")
    numbers = lambda line: list(map(int,re.findall(rb"-?\d+",line)))
    lines = raw.splitlines()
    assert len(lines)==n+3 and numbers(lines[-2])==[n,2*n,0]
    assert numbers(lines[-1])==[1]+[0]*(n-1)+[1]
    p = numbers(lines[0])[0]
    root = -numbers(lines[1])[0] % p
    power = 1
    for i in range(n):
        row=numbers(lines[i])
        assert row == [p if i==0 else -power % p]+[int(i==j) for j in range(1,n)]
        power=power*root % p
    assert p%(2*n)==1 and power==p-1
    after_hnf = time.monotonic()

    half = n//2
    scale = arb(p).root(half)
    lower = int(scale.ceil().unique_fmpz())
    assert (lower-1)**half < p <= lower**half
    _, count = code_bound(n,k,cosine)
    s = arb(fmpq(cosine.numerator,cosine.denominator))
    blichfeldt = 2*arb(math.factorial(half+1)*p).root(half)/arb.pi()
    sphere = 2*(1-s)*arb(math.factorial(half)*count*p).root(half)/arb.pi()
    cap = int(sphere.floor().unique_fmpz())
    # Both organizer rules are strict length inequalities. Prove neither squared
    # threshold is an integer before using its floor for an integer coefficient grade.
    svp = arb(fmpq(441,400))*arb(math.factorial(half)*p).root(half)/arb.pi()
    approx = n*n*scale
    svp_limit = int(svp.floor().unique_fmpz())
    approx_limit = int(approx.floor().unique_fmpz())
    assert svp_limit < svp < svp_limit+1 and approx_limit < approx < approx_limit+1
    # Root and degree comparisons below use exact integer powers.
    C = 1
    while C**half*p < cap**half:
        C+=1
    m = math.isqrt(4*cap//lower)+1
    assert (C-1)**half*p < cap**half <= C**half*p
    assert (m-1)**2*lower <= 4*cap < m*m*lower
    proper = int(arb(p).root(n//4).ceil().unique_fmpz())
    assert (proper-1)**(n//4) < p <= proper**(n//4) and proper>cap
    return dict(rank=n, conductor=2*n, seed=0, source=url, member=member,
                hnf_sha256=expected_hash, input_bytes=len(raw), index_bits=p.bit_length(),
                original_squared_lower=lower, proper_subfield_squared_lower=proper,
                blichfeldt_existence_upper=int(blichfeldt.floor().unique_fmpz()),
                spherical_degree_parameter=k, spherical_cosine=str(cosine),
                spherical_code_bound=str(count), spherical_existence_upper=cap,
                svp_board_max_grade=svp_limit, approx_board_max_grade=approx_limit,
                minimum_integer_native_cap_multiple=C, scalar_fallback_cosets=f"{m}^{n}",
                voronoi_direction_cvp_calls=f"(2^{n}-2^{n//2})/{n}",
                hnf_checks_seconds=after_hnf-start, bound_checks_seconds=time.monotonic()-after_hnf)


def survey(n, cache):
    name = f"ideallatticedim{n}.zip"
    path = cache/name if cache else None
    if path and path.is_file():
        data = path.read_bytes()
    else:
        with urlopen(SITE+name,timeout=90) as response:
            data = response.read()
        if path:
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(data)
    assert hashlib.sha256(data).hexdigest()==ARCHIVE_HASHES[n]
    k,cosine,_ = CASES[n]
    _,size = code_bound(n,k,cosine)
    s = arb(fmpq(cosine.numerator,cosine.denominator))
    half = n//2
    rows = []
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for member in archive.namelist():
            raw = archive.read(member)
            lines = raw.splitlines()
            numbers = lambda line: list(map(int,re.findall(rb"-?\d+",line)))
            rank,m,seed = numbers(lines[-2])
            assert rank==n and seed==0 and len(lines)==n+3
            assert member==f"ideallatticedim{n}index{m}seed0.txt"
            polynomial = [int(a) for a in fmpz_poly.cyclotomic(m).coeffs()]
            assert len(polynomial)==n+1 and polynomial==numbers(lines[-1])
            p = numbers(lines[0])[0]
            root = -numbers(lines[1])[0] % p
            powers = [1]
            for _ in range(n):
                powers.append(powers[-1]*root%p)
            assert sum(a*b for a,b in zip(polynomial,powers))%p==0
            for j,line in enumerate(lines[:n]):
                assert numbers(line)==[p if j==0 else -powers[j]%p]+[int(i==j) for i in range(1,n)]
            lower = int((arb(n)*arb(p).root(n//4)/m).ceil().unique_fmpz())
            assert (m*(lower-1))**(n//4) < n**(n//4)*p <= (m*lower)**(n//4)
            upper = int((2*(1-s)*arb(math.factorial(half)*size*p).root(half)/arb.pi()).floor().unique_fmpz())
            rows.append(dict(rank=n,conductor=m,seed=seed,hnf_sha256=hashlib.sha256(raw).hexdigest(),
                             proper_subfield_fourier_lower=lower,packing_existence_upper=upper,
                             excludes_proper_subfields_at_packing_cap=lower>upper,
                             excludes_proper_subfields_at_approx_threshold=p*p>(n*m)**n))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir",type=Path,help="cache for the two organizer HNF files")
    parser.add_argument("--all-conductors",action="store_true",help="check the proper-subfield bound on every member of both official archives")
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec=240
    if args.all_conductors:
        print(json.dumps([row for n in CASES for row in survey(n,args.input_dir)],indent=2))
    else:
        print(json.dumps([verify(n,*load(n,args.input_dir)) for n in CASES],indent=2))


if __name__=="__main__":
    main()
