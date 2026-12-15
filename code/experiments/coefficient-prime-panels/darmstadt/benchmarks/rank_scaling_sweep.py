"""Check every possible odd cofactor norm through 200,000 at ranks 512 and 1024."""
import argparse
import json
import math
import re
import subprocess
from pathlib import Path

from flint import fmpz
from dyadic_tower import read_input


HERE = Path(__file__).resolve().parent
LIMIT = 200_000
ORDER = 21_121


def norms(n):
    small = []
    for p in range(3,LIMIT+1,2):
        if p % (2*n) != 1 and p > math.isqrt(LIMIT):
            continue
        if not fmpz(p).is_prime():
            continue
        degree = 1
        while pow(p,degree,2*n) != 1:
            degree *= 2
        if p**degree <= LIMIT:
            small.append((p**degree,degree))
    small.sort()
    assert small[0][0]**2 > LIMIT and all(degree==1 for _,degree in small)
    return [q for q,_ in small]


def build(inputs, primes):
    subgroup = (HERE.parent/"verify.gp").read_text().split("jj=idealhnf(b,pp,")[0]
    assert subgroup.endswith('if(znorder(Mod(mult,h))!=32,error("Galois action"));\n')
    parts = ["default(parisizemax,1500000000);", "default(parisize,250000000);", subgroup,
             'print("ACTION ",mult);']
    for n,modulus,root,_ in inputs:
        e = n//64
        t = (pow(root,e,modulus)-pow(root,-e,modulus)) % modulus
        parts.extend([f"P={modulus};tt={t};",
                      'if(subst(f,x,Mod(tt,P))!=0,error("evaluation root"));',
                      'jj=idealhnf(b,P,Mod(x-tt,b.pol));if(idealnorm(b,jj)!=P,error("target norm"));',
                      f'print("TARGET {n} ",verifiedclass(jj));'])
    parts.extend([f"qs={primes};", "{", """for(k=1,#qs,
 q=qs[k];if(!isprime(q)||q%128!=1,error("split prime"));
 z=znprimroot(q)^((q-1)/128);if(znorder(z)!=128,error("small root"));
 tt=lift(z-z^(-1));M=idealhnf(b,q,Mod(x-tt,b.pol));
 if(idealnorm(b,M)!=q,error("contracted norm"));print("LABEL ",q," ",verifiedclass(M)));
print("DONE");""", "}"])
    return "\n".join(parts)+"\n"


def verify(directory, rerun):
    receipt = json.loads((HERE/"rank-scaling-sweep.json").read_text())
    inputs = [read_input(directory/f"ideallatticedim{n}index{2*n}seed0.txt") for n in (512,1024)]
    menus = {n:norms(n) for n,_,_,_ in inputs}
    primes = sorted(set().union(*menus.values()))
    saved = receipt["arithmetic"]
    if rerun:
        gp = subprocess.run(["gp","-fq"],input=build(inputs,primes),text=True,
                            capture_output=True,check=True,timeout=1200)
        diagnostic = (r"\s*\*\*\*\s+(?:Warning: new (?:maximum )?stack size = "
                      r"\d+ \([^\n]*\)\.|bnfinit: Warning: increasing stack size to \d+\.)\s*")
        assert all(re.fullmatch(diagnostic,s) for s in gp.stderr.splitlines() if s.strip())
        assert gp.stdout.splitlines() == saved
    assert saved[0]=="ORDER 21121 5406977 3871224" and saved[-1]=="DONE"
    multiplier = int(saved[1].split()[1])
    assert pow(multiplier,32,ORDER)==1 and pow(multiplier,16,ORDER)!=1
    targets = {int(a):int(b) for a,b in re.findall(r"^TARGET (\d+) (\d+)$","\n".join(saved),re.M)}
    labels = {int(a):int(b) for a,b in re.findall(r"^LABEL (\d+) (\d+)$","\n".join(saved),re.M)}
    assert sorted(labels)==primes
    rows = []
    for n,modulus,_,digest in inputs:
        orbit = {(-targets[n]*pow(multiplier,j,ORDER))%ORDER for j in range(32)}
        assert targets[n] and all(labels[q] not in orbit for q in menus[n])
        norm = modulus*(LIMIT+1)
        low = int(fmpz(norm).root(n//2))
        low += low**(n//2) < norm
        assert (low-1)**(n//2) < norm <= low**(n//2)
        rows.append(dict(rank=n,hnf_sha256=digest,excluded_norms=len(menus[n]),lower_squared=low))
    assert rows==receipt["results"]
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path,help="official HNFs cached by rank_scaling.py")
    parser.add_argument("--recompute",action="store_true",help="rerun all ideal-class identities with PARI/GP")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(verify(args.directory,args.recompute),indent=2))
