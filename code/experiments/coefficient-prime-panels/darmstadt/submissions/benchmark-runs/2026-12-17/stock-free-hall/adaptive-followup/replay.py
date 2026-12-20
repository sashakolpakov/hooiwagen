"""Replay the exact cold-prep recurrence or the matched projected observation."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import time

from flint import fmpz_mat
from phase_measure import phase

HERE = Path(__file__).resolve().parent


def sha(wire):
    return hashlib.sha256(wire).hexdigest()


def clocks():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + children.ru_utime + children.ru_stime, time.monotonic()


def call(binary, spec, wire=b""):
    cmd = " ".join(map(str, spec)).encode() + b"\n" + wire
    started = clocks()
    out = subprocess.run([str(HERE / binary)], input=cmd, capture_output=True, check=True)
    stopped = clocks()
    print(binary, sha(out.stdout), "CPU / elapsed", *(b-a for a,b in zip(started, stopped)), flush=True)
    return out.stdout, out.stderr


def physical(hnf):
    raw = hnf.read_bytes()
    if raw.startswith(b"\x1f\x8b"):
        raw = gzip.decompress(raw)
    lines = raw.strip().splitlines()
    n, index, seed = map(int, lines[-2].split())
    box=[list(map(int,row.strip().strip(b"[]").split())) for row in lines[:-3]]
    poly=list(map(int,lines[-1].strip().strip(b"[]").split()))
    assert len(box)==n and lines[-3].strip()==b"]"
    assert all(len(row)==n and all(v==int(i==j) for j,v in enumerate(row[1:],1)) for i,row in enumerate(box))
    assert len(poly)==n+1 and poly[-1]==1
    modulus=box[0][0]
    root=(-box[1][0]) % modulus
    assert all(row[0]==(-pow(root,k,modulus)) % modulus for k,row in enumerate(box[1:],1))
    assert eval_mod(poly,root,modulus)==0 and pow(root,index,modulus)==1
    return raw,n,index,seed,box,poly,modulus,root


def eval_mod(polynomial, value, modulus):
    output=0
    for coefficient in reversed(polynomial):
        output=(output*value+coefficient) % modulus
    return output


def confirm_rows(wire,n,root,modulus):
    rows=[list(map(int,line.split())) for line in wire.splitlines()]
    assert len(rows)==n and all(len(w)==n and eval_mod(w,root,modulus)==0 for w in rows)
    assert abs(fmpz_mat(rows).det())==modulus
    return rows


def confirm_word(word, q, n, root, modulus):
    assert len(word)==n and q>0 and sum(x*x for x in word)==q
    assert eval_mod(word,root,modulus)==0


def eta_mode(a, facts):
    raw,n,index,seed,box,_,modulus,root=facts
    case=json.loads((HERE/f"{index}-0-3-4-p{n}-lazy-eta-check.json").read_bytes())
    assert sha(raw)==case["hnf_sha"] and seed==0
    spec=[n,3,4,*[w[0] for w in box]]
    old,old_log=call("gram_lazy",spec)
    new,new_log=call("heldout_eta",spec)
    assert old==new and old_log==new_log and sha(new)==case["basis_sha"]
    confirm_rows(new,n,root,modulus)
    print("Same complete native basis and diagnostic log.")


def trace_mode(a, facts):
    raw,n,index,seed,box,poly,modulus,root=facts
    case=json.loads((HERE/f"{index}-0-trace-d{n}-b58-t4-n900000.json").read_bytes())
    assert sha(raw)==case["hnf_sha"] and seed==0
    if a.frame:
        prepared=a.frame.read_bytes()
        if prepared.startswith(b"\x1f\x8b"):
            prepared=gzip.decompress(prepared)
    else:
        prepared,_=call("heldout_eta",[n,3,4,*[w[0] for w in box]])
        prepared,_=call("gram_fast",[n,999,1000,0,1,1000000],prepared)
        prepared,_=call("gram_tours",[n,99,100,0,30,5,140000],prepared)
        prepared,_=call("gram_wide",[n,99,100,0,42,5,400000],prepared)
        prepared,_=call("gram_wide",[n,99,100,0,52,4,600000],prepared)
    assert sha(prepared)==case["input_basis_sha"]
    confirm_rows(prepared,n,root,modulus)
    small,large=case["svp_q_max"],case["approx_q_max"]
    final,log=call("heldout_trace",[n,99,100,0,58,4,900000,small,large],prepared)
    assert sha(final)==case["basis_sha"]
    candidates=[]
    seen=None
    for line in log.decode().splitlines():
        bits=line.split()
        if bits[0]=="physical_observations":
            seen=int(bits[1])
        if bits[0]=="physical" and len(bits)==n+7:
            q=int(bits[5])
            word=list(map(int,bits[7:]))
            confirm_word(word,q,n,root,modulus)
            if small<q<=large:
                candidates.append((q,word,bits[1:4]))
    observed=min(candidates)
    expected=case["best_transient"]["Approx-SVP"]
    assert observed==(expected["q"],expected["word"],
                      [str(expected["tour"]),str(expected["window"]),expected["event"]])
    assert seen==case["observations"]
    terminal=[]
    for donor in confirm_rows(final,n,root,modulus):
        word,_=phase(donor,poly,index)
        q=sum(x*x for x in word)
        confirm_word(word,q,n,root,modulus)
        if small<q<=large:
            terminal.append(q)
    assert min(terminal)==case["best_terminal"]["Approx-SVP"]["q"]
    print("Observed",seen,"transient",observed[0],"terminal",min(terminal))


def read_frame(path):
    wire=path.read_bytes()
    if wire.startswith(b"\x1f\x8b"):
        wire=gzip.decompress(wire)
    return wire


def verify_mode(a, facts):
    raw,n,index,seed,box,poly,modulus,root=facts
    case=json.loads((HERE/f"{index}-0-trace-d{n}-b58-t4-n900000.json").read_bytes())
    assert sha(raw)==case["hnf_sha"] and seed==0
    if a.frame:
        incoming=read_frame(a.frame)
        assert sha(incoming)==case["input_basis_sha"]
        confirm_rows(incoming,n,root,modulus)
    if a.terminal:
        outgoing=read_frame(a.terminal)
        assert sha(outgoing)==case["basis_sha"]
        confirm_rows(outgoing,n,root,modulus)
    for record in case["transients"] + list(case["best_terminal"].values()):
        word=record["word"]
        confirm_word(word,record["q"],n,root,modulus)
        assert word[0]==record["t0"]*modulus+sum(x*r[0] for x,r in zip(word[1:],box[1:]))
    scope=[w for w in case["transients"] if w["hall"]=="Approx-SVP"]
    best=min(scope,key=lambda q:q["q"])
    assert best==case["best_transient"]["Approx-SVP"]
    print("Verified original HNF and stored signed words",index,best["q"],case["best_terminal"]["Approx-SVP"]["q"])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["eta","trace","verify"])
    p.add_argument("hnf",type=Path,help="literal organizer ZIP member, optionally gzipped")
    p.add_argument("--frame",type=Path,help="optional archived B52 frame, optionally gzipped")
    p.add_argument("--terminal",type=Path,help="optional archived B58 frame for verify mode")
    a=p.parse_args()
    {"eta":eta_mode,"trace":trace_mode,"verify":verify_mode}[a.mode](a,physical(a.hnf))


if __name__=="__main__":
    main()
