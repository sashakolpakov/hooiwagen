"""Certify a cofactor norm obstruction on the two larger official dyadic instances."""
import argparse
import json
import math
import re
import subprocess
import time
from pathlib import Path

from flint import fmpz
from dyadic_tower import read_input


CLASS_TEST = """b=bnfinit(minpoly(Mod('y-1/'y,polcyclo(64,'y)),'x),1);
if(b.index!=1 || b.cyc!=[17] || bnfcertify(b)!=1,error("degree-16 field certificate"));
J=idealhnf(b,P,Mod(x-t,b.pol));
if(idealnorm(b,J)!=P,error("evaluation kernel norm"));
z=bnfisprincipal(b,J,3);
if(#z[1]!=1,error("class dimension"));
c=lift(Mod(z[1][1],17));
E=idealmul(b,J,idealpow(b,b.gen[1],-c));
o=bnfisprincipal(b,E,3);
if(o[1]!=[0]~ || idealhnf(b,o[2])!=idealhnf(b,E),error("principal identity"));
print("TARGET ",c);
"""


def least_odd_ideal_norm(conductor):
    split_prime = 1 + conductor
    while not fmpz(split_prime).is_prime():
        split_prime += conductor
    best = split_prime
    for prime in range(3, math.isqrt(split_prime) + 1, 2):
        if not fmpz(prime).is_prime():
            continue
        degree = 1
        while pow(prime, degree, conductor) != 1:
            degree *= 2
        best = min(best, prime**degree)
    return best


def verify(path):
    rank, index, root, digest = read_input(path)
    if rank not in (512, 1024):
        raise ValueError("Expected the official rank-512 or rank-1024 dyadic input")
    exponent = 2 * rank // 64
    value = (pow(root, exponent, index) - pow(root, -exponent, index)) % index
    program = ("default(parisizemax,1500000000);\ndefault(parisize,250000000);\n"
               f"P={index};t={value};setrand(1);\n" + CLASS_TEST)
    start = time.monotonic()
    run = subprocess.run(["gp", "-fq"], input=program, text=True, capture_output=True,
                         check=True, timeout=1200)
    if any("Warning:" not in line for line in run.stderr.splitlines()):
        raise ValueError(run.stderr)
    result = re.fullmatch(r"TARGET (\d+)", run.stdout.strip())
    if result is None:
        raise ValueError(run.stdout)
    target = int(result.group(1))
    if not 0 < target < 17:
        raise ValueError("The evaluation ideal lacks the required class obstruction")
    cofactor = least_odd_ideal_norm(2 * rank)
    norm = index * cofactor
    floor = int(fmpz(norm).root(rank // 2))
    lower = floor + (floor**(rank // 2) < norm)
    assert (lower - 1)**(rank // 2) < norm <= lower**(rank // 2)
    return dict(rank=rank, hnf_sha256=digest, degree16_class=target,
                least_odd_prime_ideal_norm=cofactor, squared_lower=lower,
                class_and_bound_wall_seconds=time.monotonic()-start)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(verify(args.instance), indent=2))
