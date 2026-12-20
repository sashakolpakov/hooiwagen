"""Price authentic paid 66/67/75 charts without a tree traversal."""
import gzip
from hashlib import sha256
import json
from math import exp,lgamma,log,pi
from pathlib import Path
import sys
from flint import arb,ctx,fmpz_mat
import price
from public_forms import lower_form,verify_small_search_range
from tree_cost import theta_upper
from verification import Basis

HERE=Path(__file__).resolve().parent
N,ORDER,SEED,CAP=66,67,75,4_220_393
HNF='6a76d9efd9c3c69cfe674f5ba93a8d4988da57e4f4a8b48e2d9e2059b88d94f2'
COLD='161c958a1b3dc892d4ef78be7da56f25f0253b8ebaacfd59d8df89ec6cddf1a5'
FRAMES={
    'B42-terminal':('svp/width-42/terminal.basis','576acd0b3332597350efbd7928b29a4809cfa79d874c8a30aad75b7273aa7a38'),
    'B52-phase-save':('svp/width-52/best-phase-approx.basis','43d88e43b0c2cdf497685db84e02f2de04bca0e2b1549dcb1429c8cfce1397a5'),
    'B42-outside':('svp/width-42/best-outside.basis','b40c5f0be13a22b8abad5e79a76a2b345c991d0b607969a12fc8b13abfa782dc'),
    'B52-outside':('svp/width-52/best-outside.basis','4668bca4129d32c9c9c054ce27f9f6e2bf201d7a81f60af48f8ced88bc6d4b97'),
    'B30-terminal':('svp/width-30/terminal.basis','afde53615f5c2fa2742ed9fce8bc7be9dfbd2a4ce2cc1db443b8bab81bf54569'),
    'B30-outside':('svp/width-30/best-outside.basis','0646ed2a0e32fd160d490c7c2b3cde25bcd5adef476215229547d04586c054ce'),
    'initial':('initial.basis','770db757f6715f2817710ab2a5b188cd64a6b561b081c40d4e273ecc17bbd3da'),
}

def digest(raw):
    return sha256(raw).hexdigest()

def identity(frame):
    gram=frame*frame.transpose()
    try:
        scale,weights,tri=lower_form(gram)
        verify_small_search_range(CAP,scale,weights,tri)
    except (AssertionError,ValueError) as err:
        return dict(status='integer lower form rejected',reason=str(err) or type(err).__name__)
    stages=[None]*N
    for p,q in [(1,4),(1,2),(3,4),*((k,1) for k in range(1,N//2+12))]:
        temperature=arb(p)/q
        value=temperature.exp()
        for j,w in enumerate(reversed(weights)):
            value*=theta_upper(temperature*w/CAP)
            above=((value+1)/2).upper()
            if stages[j] is None or above<stages[j]:
                stages[j]=above
    ceiling=int((1+sum(stages,arb(0))).upper().ceil().unique_fmpz())
    total=1.
    cumulative=0.
    for k,w in enumerate(reversed(weights),1):
        cumulative+=log(w)
        total+=(1+exp(k*log(pi*CAP)/2-lgamma(k/2+1)-cumulative/2))/2
    return dict(status='verified identity lower minorant',continuous_suffix_proxy=total,certified_integer_node_upper=ceiling)

def main():
    ctx.prec=128
    source=Path(sys.argv[1]).resolve()
    raw=gzip.decompress((source/'inputs/66-67-75.hnf.gz').read_bytes())
    original=Basis.read(raw)
    assert (original.rank,original.index,original.seed)==(N,ORDER,SEED) and original.sha==HNF
    assert original.cutoff>=CAP
    cold_wire=(source/'results/66-67-75/result.json').read_bytes()
    cold=json.loads(cold_wire)
    assert digest(cold_wire)==COLD and cold['basis_source']=='cold HNF' and cold['input_sha256']==HNF
    incumbent=cold['halls']['svp']['qualifier']
    assert incumbent['q']==CAP and original.verify(incumbent['word'],CAP)==(CAP,850)
    assert cold['halls']['svp']['stages'][1]['terminal_basis_sha256']==FRAMES['B42-terminal'][1]
    p=original.column[0]
    r=(-original.column[1])%p
    assert r!=1 and pow(r,ORDER,p)==1
    price.N,price.ORDER,price.CAP,price.HNF=N,ORDER,CAP,HNF
    price.BASES={label:entry[1] for label,entry in FRAMES.items()}
    out=HERE/'priced'
    out.mkdir()
    (HERE/'original.hnf').write_bytes(raw)
    (HERE/'cold-result.json').write_bytes(cold_wire)
    records=[]
    for label,(relative,sha) in FRAMES.items():
        frame=(source/'results/66-67-75'/relative).read_bytes()
        assert digest(frame)==sha
        frame_path=HERE/(label+'.basis')
        frame_path.write_bytes(frame)
        B=fmpz_mat(price.words(frame_path))
        assert B.nrows()==B.ncols()==N and abs(B.det())==p
        assert all(original.verify(list(map(int,row))) for row in B.tolist())
        ordinary=identity(B)
        try:
            info=price.run_case(frame_path,p,r,out)
        except (ValueError,AssertionError) as error:
            info=dict(name=label,frame_sha256=sha,status='centered pricing rejected',
                      reason=str(error) or type(error).__name__)
        info.update(source_relative_path=relative,identity=ordinary)
        (out/(label+'-price.json')).write_text(json.dumps(info,indent=2)+'\n')
        records.append(info)
        print(json.dumps(dict(frame=label,plain=ordinary.get('continuous_suffix_proxy'),
                proxy=info.get('pricing',{}).get('continuum_two'),
                exact_upper_log2=info.get('pricing',{}).get('rigorous_node_upper_log2'),
                cpu=info.get('arithmetic_cpu'),guard=info.get('reason'))),flush=True)
    (HERE/'pricing.json').write_text(json.dumps(dict(fixture=[N,ORDER,SEED],cap=CAP,hnf_sha=HNF,
                cold_sha=COLD,observed_t0=850,frames=records),indent=2)+'\n')

if __name__=='__main__':
    main()
