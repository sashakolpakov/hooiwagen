"""Postprocess the best listed Approx-SVP words of rank at least 512 in a dated snapshot."""
import argparse
import hashlib
import json
import re
import subprocess
import zipfile
from html import unescape
from pathlib import Path
from urllib.parse import urljoin
from urllib.request import urlopen

from flint import fmpz_poly

SITE = "https://www.latticechallenge.org/ideallattice-challenge/"
TABLE = "alphasvphalloffame.php"


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def cached(path,url):
    if not path.exists():
        with urlopen(url, timeout=90) as response:
            data = response.read()
        path.write_bytes(data)
    return path.read_bytes()


def records(page,controls,composite_controls):
    selected = {}
    for match in re.finditer(r"<tr\b[^>]*>(.*?)</tr>",page.decode("latin1"),re.S):
        cells = re.findall(r"<td>(.*?)</td>",match[1],re.S)
        if len(cells)<9 or not cells[1].isdigit():
            continue
        key = tuple(map(int,cells[1:4]))
        if composite_controls:
            if key not in ((440,575,0),(416,795,0)):
                continue
        elif controls:
            if key not in ((500,1004,0),(452,908,0)):
                continue
        elif key[0]<512:
            continue
        link = re.search(r"window\.open\('(solution\.php\?[^']+)'",cells[6])
        if not link:
            raise ValueError("Missing official solution link")
        entry = (int(cells[4]),unescape(cells[5]),unescape(link[1]))
        if key not in selected or entry[0] < selected[key][0]:
            selected[key]=entry
    return selected


def check_ideal(raw,n,m,seed):
    lines = raw.splitlines()
    def ints(line):
        return list(map(int,re.findall(rb"-?\d+",line)))
    phi = list(map(int,fmpz_poly.cyclotomic(m).coeffs()))
    assert len(lines)==n+3 and ints(lines[-2])==[n,m,seed] and ints(lines[-1])==phi and len(phi)==n+1
    P=ints(lines[0])[0]; root=-ints(lines[1])[0]%P
    powers = [pow(root,j,P) for j in range(n)]
    assert (pow(root,n,P)+sum(a*b for a,b in zip(phi,powers))) % P == 0
    for i,line in enumerate(lines[:n]):
        assert ints(line)==[P if i==0 else -powers[i]%P]+[int(j==i) for j in range(1,n)]
    return P,powers,phi


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("kernel",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--record",type=Path,help="recover the dated panel from stored coordinates even if positions move")
    controls=parser.add_mutually_exclusive_group()
    controls.add_argument("--composite-controls",action="store_true",help="the two highest distinct inputs below rank 512 with composite odd conductor part")
    controls.add_argument("--controls",action="store_true",help="the two highest distinct 4p-conductor controls below rank 512, ranks 500 and 452")
    args=parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    out=args.output
    args.cache.mkdir(exist_ok=True,parents=True)
    if args.record:
        original=json.loads(args.record.read_text())
        snapshot=original["table_sha256"]
        menu={tuple(row["instance"]):(row["displayed"],row["credit"],row["solution_link"]) for row in original["rows"]}
        prescribed={tuple(row["instance"]):row for row in original["rows"]}
    else:
        page=cached(args.cache / TABLE,urljoin(SITE,TABLE));snapshot=sha(page)
        menu=records(page,args.controls,args.composite_controls);prescribed={}
    result={"table_sha256":snapshot,"table_url":urljoin(SITE,TABLE),"input_selection":"Shortest displayed row for each distinct (rank, conductor, seed) at rank >=512 in the December 15, 2026 Approx-SVP table.",
            "timing":"Six timed C++ calls per method after warmup. Balanced method order. Independent grade-sequence and HNF verification outside timed calls. Network, HNF verification, compilation and process startup excluded.","rows":[]}
    if args.controls:
        result["input_selection"]="Separate preselected controls of ranks 500 and 452 (conductors 1004 and 908), shortest displayed record on each input."
    if args.composite_controls:
        result["input_selection"]="Separate preselected controls at ranks 440 and 416, highest two remaining ranks below 512 with a composite odd conductor part; shortest displayed entry per input."
    for key,(displayed,credit,link) in menu.items():
        n,m,seed=key
        path=args.cache / f"ideallatticedim{n}.zip"
        cached(path,urljoin(SITE,"download/"+path.name))
        with zipfile.ZipFile(path) as archive:
            raw=archive.read(f"ideallatticedim{n}index{m}seed{seed}.txt")
        P,powers,phi=check_ideal(raw,*key)
        if prescribed:
            z=prescribed[key]["source_word"]
            assert sha(raw)==prescribed[key]["official_hnf_sha256"]
        else:
            file=args.cache/f"submission-{n}-{m}-{seed}-{displayed}.html"
            solution=cached(file,urljoin(SITE,link))
            matches=re.findall(rb"\[\s*(?:[-+]?\d+\s+){"+str(n-1).encode()+rb"}[-+]?\d+\s*\]",solution)
            if len(matches)!=1:
                raise ValueError(f"Missing unique vector on {file}")
            z=list(map(int,re.findall(rb"[-+]?\d+",matches[0])))
        q=sum(a*a for a in z)
        assert len(z)==n and (displayed-1)**2<=q<=(displayed+1)**2 and sum(a*b for a,b in zip(z,powers))%P==0
        payload=f"{n} {m} 6\n"+" ".join(map(str,phi[:-1]+z))+"\n"
        row=json.loads(subprocess.check_output([str(args.kernel.resolve())],input=payload,text=True))
        word=row.pop("word"); best=sum(a*a for a in word); shift=row["exponent"]
        assert 0<best==row["best_squared"]<=q and len(word)==n and sum(a*b for a,b in zip(word,powers))%P==0
        # An independent exact polynomial remainder also checks the selected physical word.
        rotated=(fmpz_poly(z)*fmpz_poly([0]*shift+[1]))%fmpz_poly(phi)
        assert [int(rotated[i]) for i in range(n)]==word
        assert best**(n//2)<n**n*P
        if best < q:
            row["improved_word"] = word
        if prescribed and "improved_word" in prescribed[key]:
            assert prescribed[key]["improved_word"] == word
        result["rows"].append(dict(instance=key,credit=credit,solution_link=link,displayed=displayed,
                                   official_hnf_sha256=sha(raw),source_squared=q,source_word=z,**row))
        out.write_text(json.dumps(result,separators=(",",":"))+"\n")
        print(n,m,q,best,shift,flush=True)
    if prescribed:
        for row in result["rows"]:
            saved=prescribed[tuple(row["instance"])]
            assert (row["source_squared"],row["best_squared"],row["exponent"])==(saved["source_squared"],saved["best_squared"],saved["exponent"])


if __name__=="__main__":
    main()
